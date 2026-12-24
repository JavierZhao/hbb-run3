"""Effective sample size of the pT-hat-weighted QCD MuEnriched denominator.

Answers: does the QCD sample have enough surviving events per pT-hat bin above
the 450 GeV baseline to support per-bin xsec/sumw weights?

The statistic is the Kish effective sample size, n_eff = (sum w)^2 / sum w^2.
n_eff << n_raw means the weighted histogram is carried by a small subset of
events, so its binomial-on-raw-counts error bar understates the true spread.

Also reports, per pT-hat bin, the share of raw surviving events against the
share of the weighted denominator. A bin that straddles the baseline cut
(PT_300to470) has a large xsec but only a thin surviving tail, so it supplies
a large weight share from a tiny event share -- that, and not the tiny
PT_170to300 bin, is the dominant failure mode.

Usage (inside the coffea apptainer):
    python3 qcd_weight_neff.py
"""
import contextlib
import glob
import io
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.chdir(os.path.dirname(os.path.abspath(__file__)))
from coffea import util  # noqa: E402
import merge_sf_2d_qcd_ptbin as mq  # noqa: E402
import scale_factor_2d as sf  # noqa: E402

VAR = "pt_vs_msd"
MSD_LO, MSD_HI = sf.MSD_MIN_AN, sf.MSD_MAX_AN
PT_MIN = 450.0
YEARS = ["2022", "2022EE", "2023", "2023BPix", "2024"]
REGIONS = ["fail", "pass_bb", "pass_cc"]


def kish(w):
    w = np.asarray(w, float)
    if w.size == 0 or np.sum(w * w) <= 0:
        return 0.0
    s = w.sum()
    return float(s * s / np.sum(w * w))


def load_bins(year, region):
    """Return (tags, objs, weights) for one year/region, or None if absent."""
    pat = (f"sf_2d_{year}/output/sf_2d_{year}_Inclusive_{region}"
           f"_qcd_muenriched_PT_*_mc.coffea")
    files = sorted(glob.glob(pat))
    if not files:
        return None
    tags, objs = [], []
    for f in files:
        tag = os.path.basename(f).split("qcd_muenriched_")[1].rsplit("_mc.coffea", 1)[0]
        tags.append(tag)
        objs.append(util.load(f))
    objs, tags = mq.drop_empty_bins(objs, tags, min_entries=1)
    # resolve_bin_weights is chatty about dropped/quarantined files; the caller
    # only wants the numbers.
    with contextlib.redirect_stdout(io.StringIO()):
        weights, _meta = mq.resolve_bin_weights(year, tags, objs)
    return tags, objs, (weights or {})


def surviving(obj):
    b = obj["Baseline"][VAR]
    msd = np.asarray(b["x"], float)
    pt = np.asarray(b["y"], float)
    return int(((pt >= PT_MIN) & (msd >= MSD_LO) & (msd < MSD_HI)).sum())


def main():
    print(f"{'year/region':<22}{'n_raw':>9}{'n_eff':>9}{'ratio':>8}"
          f"   dominant bin: raw share -> weight share")
    rows = []
    for year in YEARS:
        for region in REGIONS:
            got = load_bins(year, region)
            if not got:
                continue
            tags, objs, wts = got
            per = {t: surviving(o) for t, o in zip(tags, objs)}
            n_raw = sum(per.values())
            if not n_raw:
                continue
            w = np.concatenate([np.full(per[t], wts.get(t, 1.0))
                                for t in tags if per[t]])
            n_eff, w_tot = kish(w), w.sum()
            shares = sorted(((per[t] * wts.get(t, 1.0) / w_tot, per[t] / n_raw, t)
                             for t in tags if per[t]), reverse=True)
            ws, rs, top = shares[0]
            cum_w = cum_r = 0.0
            n_bins = 0
            for a, b, _ in shares:
                cum_w += a
                cum_r += b
                n_bins += 1
                if cum_w >= 0.5:
                    break
            rows.append((year, region, n_bins, cum_r, cum_w))
            print(f"{year + '/' + region:<22}{n_raw:>9,}{n_eff:>9,.0f}"
                  f"{n_eff / n_raw:>8.3f}   {top}: {100*rs:.2f}% raw"
                  f" -> {100*ws:.1f}% weight")
    print("\nsmallest set of bins carrying half the weighted denominator:")
    for year, region, n_bins, cum_r, cum_w in rows:
        print(f"  {year + '/' + region:<22} {n_bins} bin(s) = {100*cum_r:5.2f}%"
              f" of raw events carry {100*cum_w:.0f}% of the weight")


if __name__ == "__main__":
    main()
