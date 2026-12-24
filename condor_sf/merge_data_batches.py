"""Merge the lumimask-rerun DATA batches and pair them with the existing MC.

The golden-JSON lumimask (corrections.get_lumimask) applies to data only, so the
re-run produces new data batches while the merged MC coffea stay valid --
including the QCD ones, which already carry per-event xsec weights from
mc_weights.py. This merges the fresh per-era data batches into

    sf_2d_<Y>_Inclusive_<R>_ttbar_lumi_{data,per_era}.coffea

leaving the pre-fix files untouched so the before/after comparison has both.

The data side is identical for either MC denominator (same Muon eras, same
triggers), so one set of data batches serves both ttbar and QCD.

Usage:
    python3 merge_data_batches.py --years 2022 2022EE 2023 2023BPix 2024
"""
from __future__ import annotations
import argparse
import glob
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from coffea import util  # noqa: E402
from merge_sf_2d_qcd_ptbin import _accumulate  # noqa: E402

REGIONS = ["fail", "pass_bb", "pass_cc"]


def merge_year_region(year, region, tag, out_dir):
    pre = f"sf_2d_{year}_Inclusive_{region}_ttbar{tag}_"
    files = sorted(glob.glob(os.path.join(out_dir, f"{pre}Muon*_b*_per_era.coffea")))
    if not files:
        print(f"  [{year}/{region}] no {tag} data batches -- skip")
        return False

    per_era = {}
    for p in files:
        for era, obj in util.load(p).items():
            per_era[era] = _accumulate(per_era[era], obj) if era in per_era else obj

    merged = None
    for obj in per_era.values():
        merged = obj if merged is None else _accumulate(merged, obj)

    out_data = os.path.join(out_dir, f"{pre}data.coffea")
    out_era = os.path.join(out_dir, f"{pre}per_era.coffea")
    util.save(merged, out_data)
    util.save(per_era, out_era)
    n = len(merged["Baseline"]["pt_vs_msd"]["y"])
    print(f"  [{year}/{region}] {len(files)} batches, eras={sorted(per_era)} "
          f"-> {n:,} baseline events")
    return True


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--years", nargs="+",
                    default=["2022", "2022EE", "2023", "2023BPix", "2024"])
    ap.add_argument("--regions", nargs="+", default=REGIONS)
    ap.add_argument("--tag", default="_lumi")
    a = ap.parse_args()
    here = os.path.dirname(os.path.abspath(__file__))
    ok = 0
    for y in a.years:
        out_dir = os.path.join(here, f"sf_2d_{y}", "output")
        for r in a.regions:
            ok += bool(merge_year_region(y, r, a.tag, out_dir))
    print(f"\nmerged {ok}/{len(a.years)*len(a.regions)} (year, region) data sets")


if __name__ == "__main__":
    main()
