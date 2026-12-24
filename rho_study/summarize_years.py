#!/usr/bin/env python3
"""
Per-year summary of the rho-boundary study (reads hists/, hists_nobb/ from fill_rho_hists.py and
hists/<year>/tau21.npz from plot_tau21.py). Writes summary/<metric>.csv and prints them.

  tau21_turnover : rho of the <tau21> minimum (data, QCD MC, fail; median over pT bins >= 400) and the
                   first rho where data/MC <tau21> exceeds its [-2.6,-2.2] level by > 3% (per pT bin, median)
  tf_rise        : QCD-MC pass/fail TF at rho bins -2.15 .. -1.75 divided by the [-3.5,-2.5] plateau, pT >= 400
  acceptance     : fraction of the 59-220 GeV window kept by rho < X for the 350-450 and 400-450 fit bins
  btag_trigger   : fraction of pass events that fired only an online-b-tag path, per low pT bin
"""
import argparse
from pathlib import Path

import numpy as np

YEARS = ["2022", "2022EE", "2023", "2023BPix", "2024"]
PT = np.array([300, 350, 400, 450, 500, 550, 600, 700, 800, 1200], dtype=float)
RB = np.linspace(-8, 0, 81)
RC = 0.5 * (RB[1:] + RB[:-1])
CUTS = [-2.1, -2.0, -1.9, -1.8]
MWIN = (59.0, 220.0)


def load(path):
    p = Path(path)
    return dict(np.load(p)) if p.exists() else None


def mean_t21(H, proc, ipt):
    sw = H[f"{proc}_parT"][0, ipt].sum(-1)
    n = H[f"{proc}_parT_n"][0, ipt]
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(n >= 50, H[f"{proc}_parT_swx"][0, ipt] / sw, np.nan)


def tau21_turnover(y):
    H = load(f"hists/{y}/tau21.npz")
    if H is None:
        return None
    rng = (RC > -3.0) & (RC < -1.4)
    mins, jumps = {"data": [], "QCD": []}, []
    for ipt in range(2, len(PT) - 1):  # pT >= 400
        m = {p: mean_t21(H, p, ipt) for p in ("data", "QCD")}
        for p in m:
            if np.isfinite(m[p][rng]).any():
                mins[p].append(RC[rng][np.nanargmin(m[p][rng])])
        r = m["data"] / m["QCD"]
        ref = np.nanmean(r[(RC > -2.6) & (RC < -2.2)])
        above = np.where((RC > -2.2) & (r > ref * 1.03))[0]
        if len(above):
            jumps.append(RC[above[0]])
    return np.median(mins["data"]), np.median(mins["QCD"]), np.median(jumps) if jumps else np.nan


def tf_rise(y):
    q = load(f"hists/{y}/QCD.npz")
    f, p = q["rho_parT"][0], q["rho_parT"][1]
    sel = [i for i, r in enumerate(RC) if -2.2 < r < -1.7]
    rows = []
    for ipt in range(2, len(PT) - 1):
        pl = (RC > -3.5) & (RC < -2.5)
        plat = p[ipt][pl].sum() / f[ipt][pl].sum()
        with np.errstate(divide="ignore", invalid="ignore"):
            rows.append([p[ipt][i] / f[ipt][i] / plat for i in sel])
    return [RC[i] for i in sel], np.nanmedian(np.array(rows), axis=0)


def acceptance(y, proc, ic, lo, hi, idx):
    h = load(f"hists/{y}/{proc}.npz")
    me = h["mass_bins"]
    mc = 0.5 * (me[1:] + me[:-1])
    ptc = lo + 0.3 * (hi - lo)  # make_datacards pT point
    yv = h["mass_parT"][ic][idx].sum(0)
    win = (mc > MWIN[0]) & (mc < MWIN[1])
    tot = yv[win].sum()
    return [yv[win & (mc < ptc * np.exp(c / 2))].sum() / tot for c in CUTS]


def btag_trigger(y, proc):
    a, b = load(f"hists/{y}/{proc}.npz"), load(f"hists_nobb/{y}/{proc}.npz")
    if a is None or b is None:
        return None
    pa, pb = a["rho_parT"][1].sum(1), b["rho_parT"][1].sum(1)
    return 1 - pb[:3] / pa[:3]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--years", nargs="+", default=YEARS)
    ap.add_argument("--outdir", default="summary")
    args = ap.parse_args()
    out = Path(args.outdir)
    out.mkdir(exist_ok=True)
    tables = {}

    rows = ["year,tau21_min_data,tau21_min_mc,datamc_jump_rho"]
    for y in args.years:
        t = tau21_turnover(y)
        rows.append(f"{y}," + (",".join(f"{v:.2f}" for v in t) if t else "n/a,n/a,n/a"))
    tables["tau21_turnover"] = rows

    rows = None
    for y in args.years:
        rho, med = tf_rise(y)
        if rows is None:
            rows = ["year," + ",".join(f"TF/plateau@{r:.2f}" for r in rho)]
        rows.append(f"{y}," + ",".join(f"{v:.2f}" for v in med))
    tables["tf_rise"] = rows

    rows = ["year,bin,sample," + ",".join(f"keep_rho<{c:g}" for c in CUTS)]
    for y in args.years:
        for lo, hi, idx in [(350, 450, [1, 2]), (400, 450, [2])]:
            for proc, ic, lab in [("ggFbb", 1, "ggF Hbb pass"), ("QCD", 0, "QCD MC fail"), ("Jetdata", 0, "data fail")]:
                rows.append(f"{y},{lo}-{hi},{lab}," + ",".join(f"{v:.3f}" for v in acceptance(y, proc, ic, lo, hi, idx)))
    tables["acceptance"] = rows

    rows = ["year,sample,btag_only_300-350,btag_only_350-400,btag_only_400-450"]
    for y in args.years:
        for proc in ("QCD", "ggFbb", "Jetdata"):
            f = btag_trigger(y, proc)
            if f is not None:
                rows.append(f"{y},{proc}," + ",".join(f"{v:.2f}" for v in f))
    tables["btag_trigger"] = rows

    for name, rows in tables.items():
        (out / f"{name}.csv").write_text("\n".join(rows) + "\n")
        print(f"== {name}")
        print("\n".join(rows))


if __name__ == "__main__":
    main()
