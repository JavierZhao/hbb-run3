"""Sum the per-batch QCD MC coffea into one file per pT-hat bin.

submit_mu55_rerun.sh fans each QCD pT-hat bin into ~100-file batches:
    sf_2d_<Y>_Inclusive_<R>_qcd_muenriched<TAG>_<PTBIN>_b<NN>_mc.coffea
The stitching step (merge_qcd_mc_variants.py) expects one file per bin, so this
collapses the batch axis first, keeping the bin label in the name because the
xsec/sumw weight is per bin:
    sf_2d_<Y>_Inclusive_<R>_qcd_muenriched<TAG>_<PTBIN>_mc.coffea

Usage:
    python3 merge_qcd_ptbin_batches.py --tag _mu55
"""
from __future__ import annotations
import argparse, glob, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from coffea import util
import merge_sf_2d_qcd_ptbin as mq

YEARS = ["2022", "2022EE", "2023", "2023BPix", "2024"]
REGIONS = ["fail", "pass_bb", "pass_cc"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="_mu55")
    ap.add_argument("--years", nargs="+", default=YEARS)
    a = ap.parse_args()
    here = os.path.dirname(os.path.abspath(__file__))
    n_out = 0
    for y in a.years:
        out_dir = os.path.join(here, f"sf_2d_{y}", "output")
        for r in REGIONS:
            pre = f"sf_2d_{y}_Inclusive_{r}_qcd_muenriched{a.tag}_"
            pat = os.path.join(out_dir, pre + "PT_*_b[0-9][0-9]_mc.coffea")
            bins = {}
            for p in sorted(glob.glob(pat)):
                m = re.search(r"_(PT_[A-Za-z0-9]+)_b\d{2}_mc\.coffea$", os.path.basename(p))
                if m:
                    bins.setdefault(m.group(1), []).append(p)
            for b, paths in sorted(bins.items()):
                merged = mq.add_outputs([util.load(p) for p in sorted(paths)])
                out = os.path.join(out_dir, pre + f"{b}_mc.coffea")
                util.save(merged, out)
                n = len(merged["Baseline"]["pt_vs_msd"]["x"])
                print(f"  [{y}/{r}] {b}: {len(paths)} batches -> {n:,} events")
                n_out += 1
    print(f"\nwrote {n_out} per-bin files")


if __name__ == "__main__":
    main()
