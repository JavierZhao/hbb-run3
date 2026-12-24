"""Merge per-pT-bin QCD MuEnriched SF sub-job outputs into a single per-region SF.

Each sub-job produced by submit_sf_2d_qcd_ptbin.sh writes
    sf_2d_<YEAR>_Inclusive_<region>_qcd_muenriched_PT_<bin>_data.coffea
    sf_2d_<YEAR>_Inclusive_<region>_qcd_muenriched_PT_<bin>_mc.coffea
plus a per-bin CSV/figure tree under qcd_muenriched_PT_<bin>/.

This script:
  1. Picks one canonical 'data' coffea per region (data side is identical across
     pT-bin sub-jobs — they all run the same MuonData_<YEAR>_<era> keys). We use
     the lowest-pT bin's data file as the canonical 'data' so it survives.
  2. Scales each pT bin by xsec / sum-of-genWeights and adds the MC coffea
     histograms from all pT bins into a single merged MC.

     The bins are *separate datasets* with wildly different cross sections
     (699.1 pb at PT-300to470 vs 1.323 pb at PT-1000), so summing raw event
     counts — which is what this script used to do — mis-weights the MC pT
     spectrum and therefore the MC trigger efficiency. Cross sections come from
     qcd_muenriched_xsecs.py (XSDB, via the HH4b analysis); sums of genWeights
     come from qcd_muenriched_sumw_<year>.json (compute_qcd_sumw.py). The
     per-event weights are attached to the merged output as 'w' / 'pass_w'
     arrays; see mc_weights.py for how consumers read them back.

     Only the *relative* weighting between bins matters (the SF is a ratio of
     efficiencies from the same MC), so no integrated luminosity is applied and
     the weights are rescaled to preserve the total raw entry count — this keeps
     the numbers in the per-trigger CSVs at a familiar magnitude.
  3. Saves the merged outputs at the canonical (non-suffixed) location:
        sf_2d_<YEAR>_Inclusive_<region>_qcd_muenriched_{data,mc}.coffea
  4. Re-runs the plotting + per-trigger CSV from the merged coffea, by invoking
     scale_factor_2d.py with --skip-processing (TODO if not present) — or, if
     that's not wired up, simply prints the merged Combined-OR SF for hand-fill.

Usage:
    python3 merge_sf_2d_qcd_ptbin.py --year 2024 --region fail
    python3 merge_sf_2d_qcd_ptbin.py --year 2024 --region all
    python3 merge_sf_2d_qcd_ptbin.py --year 2024 --region all --no-weights  # old behaviour
"""
from __future__ import annotations
import argparse
import glob
import os
import sys

import numpy as np  # noqa: E402

from coffea import util  # noqa: E402
import hist  # noqa: F401  needed for histogram unpickling

import mc_weights  # noqa: E402
import qcd_muenriched_xsecs  # noqa: E402


# Cheap pre-filter only: a coffea no-entries skeleton is ~470-520 B depending on
# the writing coffea version, so size alone cannot decide whether a bin is empty
# (observed: 508 B files with 0 entries, 585 B files with 1). Kept low enough to
# never drop a real bin; the authoritative check is the baseline entry count in
# drop_empty_bins() after loading.
EMPTY_MC_BYTES = 400


def discover_subjob_files(out_dir, year, region, require_data=True):
    """Find all per-pT-bin coffea files under out_dir for the given region.

    Returns list of (mc_path, data_path_or_None, bin_label) tuples, sorted by
    bin label. Skips MC files smaller than EMPTY_MC_BYTES, which are skeleton
    outputs from pT bins whose events all fall below the SF probe baseline
    (pT > 450 GeV).

    With require_data=False a bin is kept even if it has no matching data
    coffea. That is the normal case for sub-jobs submitted with
    `--process-only mc`, which is how the pT-bin fan-out is run when a usable
    data side already exists: the data is identical across bins, so processing
    the full Muon dataset once per bin would be ~12x wasted work.
    """
    # Pattern produced by submit_sf_2d_qcd_ptbin.sh / --mc-output-suffix
    mc_glob = os.path.join(
        out_dir, f"sf_2d_{year}_Inclusive_{region}_qcd_muenriched_PT_*_mc.coffea"
    )
    pairs = []
    for mc_path in sorted(glob.glob(mc_glob)):
        data_path = mc_path.replace("_mc.coffea", "_data.coffea")
        if not os.path.exists(data_path):
            if require_data:
                print(f"  WARN: no data side for {mc_path}; skipping")
                continue
            data_path = None
        if os.path.getsize(mc_path) < EMPTY_MC_BYTES:
            print(f"  SKIP empty bin: {os.path.basename(mc_path)} "
                  f"({os.path.getsize(mc_path)} B < {EMPTY_MC_BYTES})")
            continue
        # Extract the bin tag (PT_<...>) from the filename
        base = os.path.basename(mc_path)
        # ...qcd_muenriched_PT_300to470_mc.coffea -> PT_300to470
        tag = base.split("_qcd_muenriched_")[1].rsplit("_mc.coffea", 1)[0]
        pairs.append((mc_path, data_path, tag))
    return pairs


def add_outputs(outputs):
    """Type-aware accumulator across coffea processor outputs.

    The output dict is a mix of:
      - boost-Hist histograms with fixed binning -> elementwise `+`
      - bare numpy arrays of per-event records (variable size per sub-job)
        -> np.concatenate
      - nested dicts -> recurse
      - scalars (ints, floats) -> `+`

    Coffea's official processor.accumulate fails here because the per-event
    arrays are bare numpy.ndarray, not column_accumulator-wrapped. My earlier
    naive `a + b` silently dropped shape-mismatched leaves, which biased
    per-region MC denominators (pass_bb showed MC baseline=2 vs ~thousands
    of truth, breaking the per-trigger CSV).
    """
    if not outputs:
        return None
    merged = outputs[0]
    for o in outputs[1:]:
        merged = _accumulate(merged, o)
    return merged


def _accumulate(a, b):
    """Recursive type-aware accumulator. See add_outputs for the leaf rules."""
    if isinstance(a, dict):
        out = dict(a)
        for k, v in b.items():
            if k in out:
                out[k] = _accumulate(out[k], v)
            else:
                out[k] = v
        return out
    if isinstance(a, np.ndarray) and isinstance(b, np.ndarray):
        # 1D per-event records: concatenate along axis 0.
        # 0-D / scalar arrays: fall back to elementwise + (just below).
        if a.ndim == 1 and b.ndim == 1:
            return np.concatenate([a, b])
    # Per-event leaves can come back as ndarray, plain list, or coffea
    # list_accumulator depending on which build of the processor wrote the file
    # (list_accumulator subclasses list, and an empty one round-trips as a bare
    # list). Mixing them makes `a + b` dispatch into list_accumulator.__radd__,
    # which calls .add() on a plain list and raises. Normalise to arrays so a
    # batch set written by mixed vintages still merges.
    if isinstance(a, list) or isinstance(b, list):
        if isinstance(a, (list, np.ndarray)) and isinstance(b, (list, np.ndarray)):
            aa, bb = np.asarray(a), np.asarray(b)
            if aa.ndim <= 1 and bb.ndim <= 1:
                return np.concatenate([np.atleast_1d(aa), np.atleast_1d(bb)])
    # boost-Hist objects, ints, floats, and equal-shape arrays all support +.
    return a + b


def inject_weights(node, weight):
    """Attach a constant per-event weight array beside every value array.

    Walks the processor accumulator and, wherever it finds a denominator leaf
    (has 'x') or a numerator leaf (has 'pass_x'), adds 'w' / 'pass_w' filled
    with `weight` and matching the leaf's length. Constant-per-bin is exact
    here: genWeight is identically 1.0 in these pythia8 samples (the Runs tree
    has genEventSumw == genEventCount), so every event of a bin carries the same
    xsec/sumw factor.

    Mutates in place and returns the node.
    """
    if not isinstance(node, dict):
        return node
    # Multiply into per-event weights the processor may already have stored
    # (genWeight, == 1 for these samples) instead of overwriting them.
    for xkey, wkey in (("x", mc_weights.DEN_WEIGHT_KEY), ("pass_x", mc_weights.NUM_WEIGHT_KEY)):
        if xkey in node:
            n = len(node[xkey])
            old = node.get(wkey)
            base = np.asarray(old, dtype=float) if old is not None and len(old) == n else np.ones(n)
            node[wkey] = base * weight
    for value in node.values():
        inject_weights(value, weight)
    return node


def baseline_entries(mc_output):
    """Number of denominator entries in an MC output (for the norm rescale)."""
    baseline = mc_output.get("Baseline", {})
    for leaf in baseline.values():
        if isinstance(leaf, dict) and "x" in leaf:
            return len(leaf["x"])
    return 0


def drop_empty_bins(mc_objs, tags, min_entries=1):
    """Discard pT bins with fewer than `min_entries` denominator events.

    A bin that survives the pT > 450 GeV baseline with zero events contributes
    nothing, but it still has to be looked up in the xsec table, and a bin with
    no published cross section would force the whole merge to fall back to
    unweighted. Dropping it here keeps an empty low-pT bin from blocking the
    weighting of the bins that matter.
    """
    keep_objs, keep_tags = [], []
    for obj, tag in zip(mc_objs, tags):
        n = baseline_entries(obj)
        if n < min_entries:
            print(f"  DROP {tag}: {n} baseline entries (< {min_entries})")
            continue
        keep_objs.append(obj)
        keep_tags.append(tag)
    return keep_objs, keep_tags


def resolve_bin_weights(year, tags, mc_objs):
    """Per-bin weights xsec/sumw, rescaled to preserve the total entry count.

    Returns (weights_by_tag, metadata) or (None, None) if the sumw file is
    missing — the caller then falls back to an unweighted merge with a warning,
    rather than aborting a long merge over a missing input file.
    """
    try:
        raw = qcd_muenriched_xsecs.bin_weights(year, bins=tags)
    except (FileNotFoundError, KeyError) as exc:
        print(f"  WARN: cannot weight this merge -- {exc}")
        return None, None

    labels = [qcd_muenriched_xsecs.bin_label(t) for t in tags]
    missing = [lab for lab in labels if lab not in raw]
    if missing:
        print(f"  WARN: no xsec/sumw for {missing} -- those bins would enter unweighted; "
              "refusing to produce a half-weighted merge")
        return None, None

    counts = [baseline_entries(o) for o in mc_objs]
    total_raw = sum(counts)
    total_weighted = sum(raw[lab] * n for lab, n in zip(labels, counts))
    scale = (total_raw / total_weighted) if total_weighted > 0 else 1.0

    weights = {tag: raw[lab] * scale for tag, lab in zip(tags, labels)}
    meta = {
        "xsec_source": "XSDB via LPC-HH/HH4b src/HH4b/xsecs.py#L72-L78",
        "sumw_source": f"qcd_muenriched_sumw_{year}.json",
        "norm_scale": scale,
        "note": ("weights are xsec/sumw rescaled by norm_scale so the weighted "
                 "denominator equals the raw entry count; only relative bin "
                 "weighting is physical, no lumi is applied"),
        "bins": {
            lab: {
                "xsec_pb": qcd_muenriched_xsecs.xsec(lab),
                "weight_raw": raw[lab],
                "weight_applied": raw[lab] * scale,
                "baseline_entries": n,
                # Fraction of the weighted denominator this bin supplies. A large
                # share carried by very few events is the dominant MC statistical
                # uncertainty, and is invisible in the raw entry counts.
                "weighted_share": (raw[lab] * n / total_weighted) if total_weighted > 0 else 0.0,
            }
            for lab, n in zip(labels, counts)
        },
    }
    return weights, meta


def merge_region(out_dir, year, region, apply_weights=True, mc_only=False,
                 args_min_entries=1, exclude_bins=(), out_tag=""):
    pairs = discover_subjob_files(out_dir, year, region, require_data=not mc_only)
    if exclude_bins:
        dropped = [t for _, _, t in pairs if t in exclude_bins]
        pairs = [pr for pr in pairs if pr[2] not in exclude_bins]
        print(f"[{region}] excluding {len(dropped)} pT bin(s): {dropped}")
    if not pairs:
        print(f"[{region}] no per-pT-bin coffea found under {out_dir} — skip")
        return False
    print(f"[{region}] found {len(pairs)} pT-bin sub-jobs:")
    for _, _, t in pairs: print(f"           {t}")

    out_data = os.path.join(out_dir, f"sf_2d_{year}_Inclusive_{region}_qcd_muenriched{out_tag}_data.coffea")

    # The data side is identical across sub-jobs (same MuonData keys), so any
    # per-bin data coffea will do. When the sub-jobs were MC-only there is none,
    # and we keep the canonical data coffea already sitting at the merged path
    # (written by an earlier full run) rather than rewriting it.
    data_src = next((d for _, d, _ in pairs if d), None)
    if data_src is not None:
        data = util.load(data_src)
        print(f"[{region}] using data side from {data_src}")
    elif os.path.exists(out_data):
        data = None  # already in place; do not touch
        print(f"[{region}] MC-only sub-jobs; keeping existing data side {out_data}")
    else:
        print(f"[{region}] MC-only sub-jobs and no existing {out_data} — "
              "run one --process-only data job for this region first; skip")
        return False

    # Add MC histograms across all pT bins, each scaled by xsec / sumw so the
    # pT spectrum of the stitched sample is physical (see module docstring).
    mc_objs = [util.load(p[0]) for p in pairs]
    tags = [p[2] for p in pairs]

    # Entry-count filter (authoritative; the size check above is only a cheap
    # pre-filter). Must run before weighting so an empty bin with no published
    # xsec cannot force an unweighted fallback.
    mc_objs, tags = drop_empty_bins(mc_objs, tags, min_entries=args_min_entries)
    if not mc_objs:
        print(f"[{region}] every pT bin was empty — skip")
        return False

    weight_meta = None
    if apply_weights:
        weights, weight_meta = resolve_bin_weights(year, tags, mc_objs)
        if weights is None:
            print(f"[{region}] falling back to an UNWEIGHTED merge -- the stitched "
                  "pT spectrum will be wrong; fix the sumw/xsec inputs before "
                  "using this output for an SF")
        else:
            print(f"[{region}] per-bin weights (xsec/sumw, "
                  f"rescaled x{weight_meta['norm_scale']:.6g}):")
            for tag in tags:
                lab = qcd_muenriched_xsecs.bin_label(tag)
                rec = weight_meta["bins"][lab]
                share = rec["weighted_share"]
                # A bin supplying a big slice of the denominator on a handful of
                # events dominates the MC statistical error while looking
                # negligible in the raw counts — call it out explicitly.
                flag = "  <-- LOW STATS" if share > 0.02 and rec["baseline_entries"] < 50 else ""
                print(f"           {lab:>14}  xsec={rec['xsec_pb']:>9g} pb  "
                      f"w={rec['weight_applied']:.6g}  "
                      f"entries={rec['baseline_entries']:>6d}  "
                      f"share={share:6.1%}{flag}")
            for obj, tag in zip(mc_objs, tags):
                inject_weights(obj, weights[tag])
    else:
        print(f"[{region}] --no-weights: summing raw event counts (legacy behaviour)")

    mc_merged = add_outputs(mc_objs)
    if weight_meta is not None:
        mc_merged[mc_weights.META_KEY] = weight_meta
    print(f"[{region}] merged {len(mc_objs)} MC outputs "
          f"({mc_weights.describe(mc_merged)})")

    # Per-era coffea (added 2026-07-09): each sub-job saves a
    # {era: coffea_output_of_that_era_data_only} dict. Data is the same across
    # sub-jobs, so we take the first per_era file that exists. Only used for
    # downstream per-era CSV regen; absent for MC-only sub-jobs.
    per_era_candidates = sorted(glob.glob(
        os.path.join(out_dir, f"sf_2d_{year}_Inclusive_{region}_qcd_muenriched_PT_*_per_era.coffea")
    ))
    per_era_data = None
    if per_era_candidates:
        per_era_data = util.load(per_era_candidates[0])
        print(f"[{region}] using per-era side from {per_era_candidates[0]}")

    out_mc = os.path.join(out_dir, f"sf_2d_{year}_Inclusive_{region}_qcd_muenriched{out_tag}_mc.coffea")
    out_per_era = os.path.join(out_dir, f"sf_2d_{year}_Inclusive_{region}_qcd_muenriched{out_tag}_per_era.coffea")
    if per_era_data is not None:
        util.save(per_era_data, out_per_era)
        print(f"[{region}] saved merged per-era to {out_per_era}")
    if data is not None:
        util.save(data, out_data)
    util.save(mc_merged, out_mc)
    print(f"[{region}] saved merged outputs:\n  {out_data}"
          f"{' (unchanged)' if data is None else ''}\n  {out_mc}")
    return True


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", required=True)
    ap.add_argument("--region", default="all",
                    help="fail | pass_bb | pass_cc | all")
    ap.add_argument("--min-bin-entries", type=int, default=1,
                    help="drop pT bins with fewer than this many baseline events "
                         "(default 1, i.e. drop only genuinely empty bins). Raise it "
                         "to cut bins whose large xsec weight rests on a handful of "
                         "events and dominates the MC statistical uncertainty.")
    ap.add_argument("--mc-only", action="store_true",
                    help="the pT-bin sub-jobs were submitted with --process-only mc, "
                         "so they have no data coffea; reuse the canonical "
                         "sf_2d_<year>_Inclusive_<region>_qcd_muenriched_data.coffea "
                         "already in out-dir and leave it untouched")
    ap.add_argument("--no-weights", action="store_true",
                    help="sum raw event counts instead of scaling each pT bin by "
                         "xsec/sumw (legacy behaviour; the stitched MC pT "
                         "spectrum is then wrong)")
    ap.add_argument("--exclude-bins", nargs="*", default=[],
                    help="pT-bin tags to drop, e.g. PT_170to300. That bin has very "
                         "few surviving events at large weight, so it can move the "
                         "SF by up to 0.05 on statistics too thin to support it.")
    ap.add_argument("--out-tag", default="",
                    help="Suffix on the merged output names. REQUIRED for any "
                         "variant merge, otherwise it overwrites the canonical files.")
    ap.add_argument("--out-dir",
                    default=None,
                    help="Path to sf_2d_<YEAR>/output (default inferred from --year)")
    args = ap.parse_args()

    here = os.path.dirname(os.path.abspath(__file__))
    out_dir = args.out_dir or os.path.join(here, f"sf_2d_{args.year}", "output")
    if not os.path.isdir(out_dir):
        sys.exit(f"ERROR: out dir not found: {out_dir}")

    regions = ["fail", "pass_bb", "pass_cc"] if args.region == "all" else [args.region]
    any_done = False
    for r in regions:
        if merge_region(out_dir, args.year, r,
                        apply_weights=not args.no_weights, mc_only=args.mc_only,
                        args_min_entries=args.min_bin_entries,
                        exclude_bins=set(args.exclude_bins), out_tag=args.out_tag):
            any_done = True

    if not any_done:
        sys.exit("no regions merged")

    print("\nMerge complete. To regenerate per-trigger CSVs and plots from the merged coffea,")
    print("invoke scale_factor_2d.py's plotting / CSV codepath on the merged files directly,")
    print("or use coffea.util.load + the existing helper functions in scale_factor_2d.py.")


if __name__ == "__main__":
    main()
