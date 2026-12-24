"""Build QCD MC variants for the pT-bin weighting comparison.

Three MC treatments of the pT-binned QCD muon-enriched denominator:

  unweighted            every bin entered with raw counts (what the AN table used)
  weighted, all bins    each bin scaled by xsec / sum-of-genWeights
  weighted, no 170to300 the same, dropping PT_170to300

Only the MC side varies; the data side is the lumimask re-run in every case, so
the differences here are the weighting choice alone.

This merges the MC only, straight from the per-pT-bin coffea. It exists because
merge_sf_2d_qcd_ptbin.py --mc-only insists on finding a data coffea carrying the
same output tag, which a variant merge by construction does not have.

Usage:
    python3 merge_qcd_mc_variants.py --variant unw
    python3 merge_qcd_mc_variants.py --variant noPT170 --exclude PT_170to300
"""
from __future__ import annotations
import argparse
import glob
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from coffea import util  # noqa: E402
import merge_sf_2d_qcd_ptbin as mq  # noqa: E402

YEARS = ["2022", "2022EE", "2023", "2023BPix", "2024"]
REGIONS = ["fail", "pass_bb", "pass_cc"]


def build(year, region, out_dir, weighted, exclude, tag, in_tag=""):
    """in_tag selects an alternative production's per-bin inputs (e.g. _mu55);
    it is stripped from the bin label so the xsec/sumw lookup still works."""
    pat = os.path.join(
        out_dir,
        f"sf_2d_{year}_Inclusive_{region}_qcd_muenriched{in_tag}_PT_*_mc.coffea")
    # `PT_*_mc.coffea` also matches the per-batch files (PT_300to470_b00_mc...),
    # which would double-count every event AND smuggle in bins meant to be
    # excluded, since their tag carries a _bNN suffix the exclude set misses.
    paths = [p for p in sorted(glob.glob(pat))
             if os.path.getsize(p) >= mq.EMPTY_MC_BYTES
             and not re.search(r"_b\d{2}_mc\.coffea$", os.path.basename(p))]
    tags, objs = [], []
    for p in paths:
        t = os.path.basename(p).split("_qcd_muenriched_")[1].rsplit("_mc.coffea", 1)[0]
        if in_tag and t.startswith(in_tag.lstrip("_") + "_"):
            t = t[len(in_tag.lstrip("_")) + 1:]
        if t in exclude:
            continue
        tags.append(t)
        objs.append(util.load(p))
    if not objs:
        print(f"  [{year}/{region}] no usable pT bins -- skip")
        return False

    # Bins that survive the pT>450 baseline with no events contribute nothing but
    # have no published xsec, which would otherwise force the whole merge to fall
    # back to unweighted. Same drop the canonical merge applies.
    objs, tags = mq.drop_empty_bins(objs, tags, min_entries=1)
    if not objs:
        print(f"  [{year}/{region}] all bins empty -- skip")
        return False

    if weighted:
        w, meta = mq.resolve_bin_weights(year, tags, objs)
        if w is None:
            print(f"  [{year}/{region}] no sumw table -- cannot weight; skip")
            return False
        for t, o in zip(tags, objs):
            mq.inject_weights(o, w[t])

    merged = mq.add_outputs(objs)

    out = os.path.join(
        out_dir, f"sf_2d_{year}_Inclusive_{region}_qcd_muenriched_{tag}_mc.coffea")
    util.save(merged, out)
    n = len(merged["Baseline"]["pt_vs_msd"]["x"])
    print(f"  [{year}/{region}] {len(objs)} bins ({'weighted' if weighted else 'raw'})"
          f"{' minus ' + ','.join(sorted(exclude)) if exclude else ''} "
          f"-> {n:,} events  {os.path.basename(out)}")
    return True


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--variant", required=True, help="output tag, e.g. unw / noPT170")
    ap.add_argument("--exclude", nargs="*", default=[])
    ap.add_argument("--unweighted", action="store_true")
    ap.add_argument("--years", nargs="+", default=YEARS)
    ap.add_argument("--in-tag", default="",
                    help="tag on the per-bin inputs, e.g. _mu55 (default: canonical)")
    a = ap.parse_args()
    here = os.path.dirname(os.path.abspath(__file__))
    ok = 0
    for y in a.years:
        d = os.path.join(here, f"sf_2d_{y}", "output")
        for r in REGIONS:
            ok += bool(build(y, r, d, not a.unweighted, set(a.exclude), a.variant,
                             in_tag=a.in_tag))
    print(f"\nbuilt {ok}/{len(a.years)*len(REGIONS)}")


if __name__ == "__main__":
    main()
