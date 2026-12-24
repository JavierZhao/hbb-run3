"""Can the trigger SF be measured in 3D (mSD, pT, TXbb) with the statistics we have?

Uses the inclusive `_txbb` production. For each candidate grid it fills the 3D
denominator/numerator for data and ttbar, forms the per-cell SF and its
statistical error, and reports how many cells are usable.

The binding constraint is per-YEAR statistics: the trigger menu changes between
years, so the SF is measured per year and the five years cannot be pooled.

Reported per (year, grid):
    cells        total cells in the grid
    empty        cells with no data or no MC event (SF undefined)
    thin         filled cells with < MIN_EVENTS data events
    med sigma    median per-cell SF uncertainty over filled cells
    f(<2%),f(<5%) fraction of ALL cells whose SF uncertainty is below that
    worst        the largest per-cell uncertainty among filled cells

A cell is only useful if its SF error is small compared with the effect being
corrected; the TXbb dependence found in the turn-on study is O(10-30%) below
500 GeV and <2% above it, so 2% is the scale that matters.

Usage (in the coffea apptainer):
    python3 txbb_3d_feasibility.py
"""
from __future__ import annotations

import argparse
import contextlib
import csv
import io
import os

import numpy as np

import txbb_study as t
import scale_factor_2d as sf
import mc_weights

MIN_EVENTS = 20

# mSD edges inside the analysis window (the AN 2D map uses 0,30,60,90,120,160,220,300;
# the baseline cuts mSD > 40, so the first usable edge is 40).
MSD_AN = [40, 60, 90, 120, 160, 220, 300]
MSD_COARSE = [40, 90, 160, 300]
PT_AN = [450, 525, 600, 700, 850, 1000]
PT_COARSE = [450, 550, 700, 1000]
TXBB_3 = [0, 0.4, 0.6, 1.0001]
TXBB_5 = [0, 0.4, 0.6, 0.8, 0.9, 1.0001]
TXBB_2 = [0, 0.6, 1.0001]

GRIDS = [
    ("AN 2D x 3 TXbb", MSD_AN, PT_AN, TXBB_3),
    ("AN 2D x 5 TXbb", MSD_AN, PT_AN, TXBB_5),
    ("coarse mSD/pT x 3 TXbb", MSD_COARSE, PT_COARSE, TXBB_3),
    ("coarse mSD/pT x 5 TXbb", MSD_COARSE, PT_COARSE, TXBB_5),
    ("coarse mSD/pT x 2 TXbb", MSD_COARSE, PT_COARSE, TXBB_2),
    ("2D only (no TXbb axis)", MSD_AN, PT_AN, [0, 1.0001]),
]


def fill3d(s, edges):
    """(sumw_pass, sumw_base, sumw2_base) on the 3D grid."""
    e = [np.asarray(x, float) for x in edges]
    lo, hi = e[1][0], e[1][-1]
    mb = (s.b["pt"] >= lo) & (s.b["pt"] < hi)
    mp = (s.p["pt"] >= lo) & (s.p["pt"] < hi)
    wb = s.b["w"][mb]
    base = np.stack([s.b["msd"][mb], s.b["pt"][mb], s.b["bb"][mb]], axis=1)
    pas = np.stack([s.p["msd"][mp], s.p["pt"][mp], s.p["bb"][mp]], axis=1)
    sb, _ = np.histogramdd(base, bins=e, weights=wb)
    s2b, _ = np.histogramdd(base, bins=e, weights=wb ** 2)
    sp, _ = np.histogramdd(pas, bins=e, weights=s.p["w"][mp])
    return sp, sb, s2b


def wilson_sigma(k, n, z=1.0):
    """1-sigma half-width of the Wilson interval on k/n.

    The pipeline's Gaussian binomial error sqrt(eff(1-eff)/n) collapses to
    EXACTLY ZERO when every event passes, which is common in the trigger
    plateau and would make a badly under-populated grid look perfectly
    measured. Wilson stays finite there (k=n=5 -> ~0.19), so it is the honest
    statistic for a feasibility count.
    """
    k = np.asarray(k, float); n = np.asarray(n, float)
    out = np.full(n.shape, np.nan)
    ok = n > 0
    denom = n[ok] + z ** 2
    out[ok] = (z / denom) * np.sqrt(k[ok] * (n[ok] - k[ok]) / n[ok] + z ** 2 / 4)
    return out


def assess(S, edges, mc="ttbar"):
    d = fill3d(S["data"], edges)
    m = fill3d(S[mc], edges)
    kd, nd = mc_weights.binomial_inputs(d[0].ravel(), d[1].ravel(), d[2].ravel())
    km, nm = mc_weights.binomial_inputs(m[0].ravel(), m[1].ravel(), m[2].ravel())
    with np.errstate(divide="ignore", invalid="ignore"):
        ed, em = np.where(nd > 0, kd / nd, np.nan), np.where(nm > 0, km / nm, np.nan)
        sd, sm = wilson_sigma(kd, nd), wilson_sigma(km, nm)
        # SF = ed/em, independent data and MC
        err = np.abs(ed / em) * np.sqrt((sd / ed) ** 2 + (sm / em) ** 2)
    filled = np.isfinite(err)
    ncell = err.size
    thin = int(np.sum(filled & (nd < MIN_EVENTS)))
    e = err[filled]
    return dict(cells=ncell, empty=int(ncell - filled.sum()), thin=thin,
                med=float(np.median(e)) if e.size else float("nan"),
                f2=float(np.sum(filled & (err < 0.02)) / ncell),
                f5=float(np.sum(filled & (err < 0.05)) / ncell),
                worst=float(np.max(e)) if e.size else float("nan"),
                n_data=int(d[1].sum()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="figures_txbb_study/txbb_3d_feasibility.csv")
    ap.add_argument("--mc", default="ttbar", help="ttbar | qcd variant key (unw/wall/no170)")
    a = ap.parse_args()

    rows = []
    for year in t.YEARS:
        with contextlib.redirect_stdout(io.StringIO()):
            S, _ = t.load_year(year, t.HERE, False)
        if S is None:
            print(f"[{year}] inputs incomplete -- skip")
            continue
        if a.mc != "ttbar":
            with contextlib.redirect_stdout(io.StringIO()):
                S[a.mc], _ = t.qcd_variant(S["qcd"], year, a.mc)
        print(f"\n=== {year}   (MC: {a.mc};  {int(S['data'].b['pt'].size):,} data events "
              f"above 350 GeV, {int((S['data'].b['pt'] >= 450).sum()):,} above 450)")
        print(f"{'grid':<26}{'cells':>6}{'empty':>7}{'thin':>6}{'med sigma':>11}"
              f"{'f(<2%)':>8}{'f(<5%)':>8}{'worst':>8}")
        for name, ms, pt, bb in GRIDS:
            r = assess(S, [ms, pt, bb], mc=a.mc)
            rows.append(dict(year=year, grid=name, mc=a.mc, **r))
            print(f"{name:<26}{r['cells']:>6}{r['empty']:>7}{r['thin']:>6}"
                  f"{r['med']:>11.4f}{r['f2']:>8.2f}{r['f5']:>8.2f}{r['worst']:>8.3f}")

    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print(f"\nCSV -> {a.out}")


if __name__ == "__main__":
    main()
