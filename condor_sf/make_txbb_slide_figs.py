"""Cross-year figures/tables for the TXbb slides, on top of txbb_study.py.

txbb_study.py draws one figure per year. For the deck the interesting statement
is the year-to-year comparison, so this adds:

  txbb_sf_vs_txbb_allyears.png   SF vs TXbb, one panel per year, one curve per
                                 pT window. The TXbb dependence below 500 GeV
                                 and its absence above are then one glance.
  txbb_ptwindow_sf.csv           the same numbers, per (year, TXbb region,
                                 pT window), which is what the slide tables quote.

Usage (in the coffea apptainer):
    python3 make_txbb_slide_figs.py --outdir figures_txbb_study
"""
from __future__ import annotations

import argparse
import contextlib
import csv
import io
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import txbb_study as t  # noqa: E402

WINDOWS = [(350, 450, "350-450"), (450, 500, "450-500"), (500, 1000, r"$\geq$500")]
COLORS = ["tab:blue", "tab:orange", "tab:green"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default="figures_txbb_study")
    ap.add_argument("--root", default=t.HERE)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    rows = []
    fig, axes = plt.subplots(1, len(t.YEARS), figsize=(13.6, 3.5), sharey=True)
    for ax, year in zip(np.atleast_1d(axes), t.YEARS):
        with contextlib.redirect_stdout(io.StringIO()):
            S, _ = t.load_year(year, a.root, False)
        if S is None:
            ax.set_title(f"{year} (missing)")
            continue

        # SF vs TXbb, one curve per pT window
        x = 0.5 * (t.TXBB_BINS[1:] + t.TXBB_BINS[:-1])
        xe = 0.5 * np.diff(t.TXBB_BINS)
        for (lo, hi, lab), c in zip(WINDOWS, COLORS):
            d = t.binned(S["data"], "bb", t.TXBB_BINS, pt=(lo, hi))
            m = t.binned(S["ttbar"], "bb", t.TXBB_BINS, pt=(lo, hi))
            s, se = t.scale_factor(d, m)
            ok = d[1] > 20
            ax.errorbar(x[ok], s[ok], yerr=se[ok], xerr=xe[ok], fmt="o", ms=3.2,
                        color=c, lw=1.1, label=lab if year == t.YEARS[0] else None)

        # the per-region numbers the slides quote
        for rkey, _, _, blo, bhi in t.REGIONS:
            for lo, hi, lab in WINDOWS:
                cut = dict(pt=(lo, hi), bb=(blo, bhi))
                d, m = t.sums(S["data"], **cut), t.sums(S["ttbar"], **cut)
                s, se = t.scale_factor(d, m)
                rows.append(dict(year=year, region=rkey, window=lab.replace(r"$\geq$", ">="),
                                 n_data=int(d[1][0]), eff_data=float(t.eff(*d)[0][0]),
                                 eff_ttbar=float(t.eff(*m)[0][0]),
                                 sf=float(s[0]), sf_err=float(se[0])))
        ax.axhline(1.0, color="k", ls="--", lw=1)
        for edge in (0.4, 0.6):
            ax.axvline(edge, color="grey", ls=":", lw=1)
        ax.set_title(year); ax.set_xlim(0, 1); ax.set_ylim(0.5, 1.12)
        ax.grid(alpha=0.3); ax.set_xlabel(r"TX$_{bb}$")
    np.atleast_1d(axes)[0].set_ylabel(r"SF = data / $t\bar{t}$")
    # inside the first panel: every panel is empty below SF ~0.65, and a legend
    # outside the axes either collides with the x labels or leaves a huge gap
    # once bbox_inches="tight" grows the canvas around it
    np.atleast_1d(axes)[0].legend(loc="lower left", fontsize=7.5, title_fontsize=7.5,
                                  title=r"candidate-jet $p_T$ [GeV]", framealpha=0.9,
                                  handletextpad=0.3, labelspacing=0.3)
    p = os.path.join(a.outdir, "txbb_sf_vs_txbb_allyears.png")
    fig.savefig(p, dpi=180, bbox_inches="tight"); plt.close(fig)

    cp = os.path.join(a.outdir, "txbb_ptwindow_sf.csv")
    with open(cp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

    hdr = "".join(f"{lab.replace(chr(36) + chr(92) + 'geq' + chr(36), '>='):>22}"
                  for _, _, lab in WINDOWS)
    print(f"{'year':>9} {'TXbb':>8}{hdr}")
    for r in rows:
        if r["region"] == "lt04" and r["window"] == "350-450":
            pass
    for year in t.YEARS:
        for rkey, _, short, _, _ in t.REGIONS:
            cells = ""
            for _, _, lab in WINDOWS:
                lab = lab.replace(r"$\geq$", ">=")
                m = next(q for q in rows if q["year"] == year and q["region"] == rkey
                         and q["window"] == lab)
                cells += f"{m['sf']:>14.3f}±{m['sf_err']:.3f}"
            print(f"{year:>9} {short:>8}{cells}")
    print(f"\n-> {p}\n-> {cp}")


if __name__ == "__main__":
    main()
