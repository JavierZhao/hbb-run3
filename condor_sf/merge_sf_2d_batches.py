"""Merge batch-fan-out coffea outputs into canonical per-region SF inputs.

submit_sf_2d_batch.sh fans a (year, region) SF measurement into many small jobs:
  - MC batches:   sf_2d_<Y>_Inclusive_<R>_<mc>_mc_b<NN>_mc.coffea
  - data batches: sf_2d_<Y>_Inclusive_<R>_<mc>_<MuonKey>_b<NN>_{data,per_era}.coffea

This merges them into:
  - sf_2d_<Y>_Inclusive_<R>_<mc>_mc.coffea       (sum of all MC batches)
  - sf_2d_<Y>_Inclusive_<R>_<mc>_per_era.coffea  (per-era dict, each era = sum of
                                                  its data batches)
  - sf_2d_<Y>_Inclusive_<R>_<mc>_data.coffea     (sum over all eras)
then regenerate the per-trigger + per-era CSVs via scale_factor_2d helpers.

Reuses the type-aware _accumulate from merge_sf_2d_qcd_ptbin (dict recurse,
Hist +, ndarray concat).

Usage:
    python3 merge_sf_2d_batches.py --year 2024 --region fail --mc-sample ttbar
    python3 merge_sf_2d_batches.py --year 2024 --region all  --mc-sample ttbar
"""
from __future__ import annotations
import argparse
import glob
import os
import re
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import scale_factor_2d as sf  # noqa: E402
from merge_sf_2d_qcd_ptbin import _accumulate  # noqa: E402  reuse type-aware accumulator
from coffea import util  # noqa: E402
import hist  # noqa: F401


def _accumulate_list(objs):
    objs = [o for o in objs if o is not None]
    if not objs:
        return None
    merged = objs[0]
    for o in objs[1:]:
        merged = _accumulate(merged, o)
    return merged


def merge_region(out_dir, year, region, mc_sample, data_mc_sample=None,
                 tag="", pt_min=None, mc_from=None):
    """Merge batch outputs for (year, region, mc_sample).

    tag: extra label carried by an alternative production (e.g. "_pt350" for the
    lowered-baseline study). It is inserted after <mc_sample> in BOTH the batch
    glob and the merged output name, so an alternative production can never
    overwrite the canonical 450 GeV files the AN is built from.

    pt_min: kinematic floor used when regenerating the CSVs. Must match the
    production's --baseline-pt-min, otherwise the CSVs would report efficiencies
    integrated above 450 for a sample produced down to 350.

    data_mc_sample: if given, the DATA-side batches are read from that other
    mc_sample's fan-out instead of this one's. The data side is physically
    identical across MC denominators (same MuonData eras, same triggers), so a
    QCD SF can reuse the ttbar data batches rather than re-running ~135 jobs.

    mc_from: take the MC side from an already-merged file
    sf_2d_<year>_Inclusive_<region>_<mc_from>_mc.coffea instead of merging MC
    batches. Used for the 2022-2023 QCD-mu SF on private NanoAODv14 data, whose
    QCD mu-enriched MC exists only in central v12 (e.g. --mc-sample qcd_muenriched
    --data-mc-sample ttbar --tag _mu55anti_v14 --mc-from qcd_muenriched_mu55anti_noPT170).
    """
    pt_min = sf.PT_MIN_AN if pt_min is None else float(pt_min)
    prefix = f"sf_2d_{year}_Inclusive_{region}_{mc_sample}{tag}_"
    data_prefix = (f"sf_2d_{year}_Inclusive_{region}_{data_mc_sample}{tag}_"
                   if data_mc_sample else prefix)
    if data_mc_sample:
        print(f"[{region}] reusing data side from mc_sample={data_mc_sample}")

    # --- MC batches ---
    if mc_from:
        src = os.path.join(out_dir, f"sf_2d_{year}_Inclusive_{region}_{mc_from}_mc.coffea")
        if not os.path.exists(src):
            print(f"[{region}] --mc-from file missing: {src} — skip")
            return False
        print(f"[{region}] MC side taken from {os.path.basename(src)}")
        mc_merged = util.load(src)
    else:
        mc_batches = sorted(glob.glob(os.path.join(out_dir, f"{prefix}mc_b*_mc.coffea")))
        if not mc_batches:
            print(f"[{region}] no MC batches ({prefix}mc_b*_mc.coffea) — skip")
            return False
        print(f"[{region}] merging {len(mc_batches)} MC batches")
        mc_merged = _accumulate_list([util.load(p) for p in mc_batches])

    # --- Data batches, grouped by muon era key ---
    # filenames: {prefix}{MuonKey}_b{NN}_per_era.coffea
    per_era_files = glob.glob(os.path.join(out_dir, f"{data_prefix}Muon*_b*_per_era.coffea"))
    # group by the era label used inside the per_era dict (each file is a
    # {era: output} dict for a single key-batch; keys of the same era must sum).
    era_batches = defaultdict(list)
    key_re = re.compile(re.escape(data_prefix) + r"(Muon\w+?)_b\d+_per_era\.coffea$")
    for p in sorted(per_era_files):
        era_batches["_all"].append(p)  # collect all; era labels come from dict contents
    if not per_era_files:
        print(f"[{region}] no data batches ({data_prefix}Muon*_b*_per_era.coffea) — skip")
        return False
    print(f"[{region}] merging {len(per_era_files)} data batch files")

    # Each per_era file is {era_label: coffea_output}. Accumulate across all
    # files, summing outputs that share an era_label.
    per_era_merged = {}
    for p in sorted(per_era_files):
        d = util.load(p)
        for era_label, obj in d.items():
            if era_label in per_era_merged:
                per_era_merged[era_label] = _accumulate(per_era_merged[era_label], obj)
            else:
                per_era_merged[era_label] = obj
    print(f"[{region}] merged eras: {sorted(per_era_merged.keys())}")

    # Integrated data = sum over eras
    data_merged = _accumulate_list(list(per_era_merged.values()))

    # --- Save canonical files ---
    out_mc   = os.path.join(out_dir, f"{prefix}mc.coffea")
    out_data = os.path.join(out_dir, f"{prefix}data.coffea")
    out_era  = os.path.join(out_dir, f"{prefix}per_era.coffea")
    util.save(mc_merged, out_mc)
    util.save(data_merged, out_data)
    util.save(per_era_merged, out_era)
    print(f"[{region}] saved:\n  {out_mc}\n  {out_data}\n  {out_era}")

    # --- Regenerate CSVs from the merged coffea ---
    csv_dir = os.path.join(out_dir, year, "Inclusive", region, mc_sample + tag)
    os.makedirs(csv_dir, exist_ok=True)
    yr_tag = f"{year}_Inclusive_{region}_{mc_sample}{tag}"
    print(f"[{region}] regenerating CSVs with pt_min={pt_min:.0f}")
    sf.generate_per_trigger_efficiency_csv(
        data_merged, mc_merged, sf.trig_vars_2d,
        triggers=sf.trigger_dict_periods[year], save_dir=csv_dir, year=yr_tag,
        pt_min=pt_min, pt_max=sf.PT_MAX_AN, msd_min=sf.MSD_MIN_AN, msd_max=sf.MSD_MAX_AN,
    )
    sf.generate_per_era_efficiency_csv(
        per_era_merged, mc_merged, sf.trig_vars_2d,
        triggers=sf.trigger_dict_periods[year], save_dir=csv_dir, year=yr_tag,
        pt_min=pt_min, pt_max=sf.PT_MAX_AN, msd_min=sf.MSD_MIN_AN, msd_max=sf.MSD_MAX_AN,
    )
    print(f"[{region}] regenerated per-trigger + per-era CSVs under {csv_dir}")
    return True


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", required=True)
    ap.add_argument("--region", default="all", help="fail | pass_bb | pass_cc | all")
    ap.add_argument("--mc-sample", default="ttbar")
    ap.add_argument("--data-mc-sample", default=None,
                    help="Read the DATA-side batches from this other mc_sample's "
                         "fan-out (data is identical across MC denominators). "
                         "E.g. --mc-sample qcd_muenriched --data-mc-sample ttbar.")
    ap.add_argument("--out-dir", default=None)
    ap.add_argument("--tag", default="",
                    help="Label of an alternative production, e.g. _pt350. Keeps "
                         "its merged output separate from the canonical files.")
    ap.add_argument("--mc-from", default=None,
                    help="Take the MC side from an existing merged file "
                         "sf_2d_<Y>_Inclusive_<R>_<MC_FROM>_mc.coffea (no MC batches).")
    ap.add_argument("--pt-min", type=float, default=None,
                    help="Kinematic floor for the regenerated CSVs; must match the "
                         "production's --baseline-pt-min (default: PT_MIN_AN=450).")
    args = ap.parse_args()

    here = os.path.dirname(os.path.abspath(__file__))
    out_dir = args.out_dir or os.path.join(here, f"sf_2d_{args.year}", "output")
    regions = ["fail", "pass_bb", "pass_cc"] if args.region == "all" else [args.region]
    any_ok = False
    for r in regions:
        if merge_region(out_dir, args.year, r, args.mc_sample, args.data_mc_sample,
                        tag=args.tag, pt_min=args.pt_min, mc_from=args.mc_from):
            any_ok = True
    if not any_ok:
        sys.exit("no regions merged")


if __name__ == "__main__":
    main()
