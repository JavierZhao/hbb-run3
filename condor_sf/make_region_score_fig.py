"""Trigger efficiency and SF vs tagger score *within* each analysis region.

Slide-2 of the 2026-09-20 deck shows efficiency vs TXbb inclusively. This makes
the same picture split into the three AN categories (fail / pass-bb / pass-cc),
which answers a different question: how much does the scale factor vary
*inside* a region? A region whose SF slides across its own score range is not
well described by the single number quoted per (year, category) in the AN.

The regions are rebuilt offline from the inclusive `_txbb` production:
    fail     TXbbcc <  TXBB_WP
    pass_bb  TXbbcc >= TXBB_WP and Xbb > Xcc
    pass_cc  TXbbcc >= TXBB_WP and Xcc > Xbb
That split is exact -- it reproduces the canonical per-region event counts to
the event (checked on 2022EE: 5,590 / 7,353).

x-axis is TXbb rather than TXbbcc: inside pass-bb and pass-cc the defining
score is confined to [0.82, 1], which leaves no room to see structure, while
TXbb spans a useful range in all three regions.

Usage (in the coffea apptainer):
    python3 make_region_score_fig.py --year 2024 --outdir figures_txbb_study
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
import scale_factor_2d as sfm  # noqa: E402

PT_SLICES = [(350, 400), (400, 450), (450, 500), (500, 600), (600, 1000)]
BINS = np.array([0, .1, .2, .3, .4, .5, .6, .7, .8, .9, 1.0 + 1e-9])
REGIONS = [("fail", "fail"), ("pass_bb", "pass-bb"), ("pass_cc", "pass-cc")]
MIN_EVENTS = 20


def region_mask(d, region):
    """AN category mask on a Sample's column dict."""
    wp = sfm.TXBB_WP
    if region == "fail":
        return d["bbcc"] < wp
    if region == "pass_bb":
        return (d["bbcc"] >= wp) & (d["bb"] > d["cc"])
    return (d["bbcc"] >= wp) & (d["cc"] > d["bb"])


def binned_in_region(s, region, lo, hi):
    """(sumw_pass, sumw_base, sumw2_base) vs TXbb inside one region/pT slice."""
    def sel(d):
        m = ((d["msd"] >= t.MSD_LO) & (d["msd"] < t.MSD_HI)
             & (d["pt"] >= lo) & (d["pt"] < hi))
        return m & region_mask(d, region)
    mb, mp = sel(s.b), sel(s.p)
    wb = s.b["w"][mb]
    sb, _ = np.histogram(s.b["bb"][mb], BINS, weights=wb)
    s2b, _ = np.histogram(s.b["bb"][mb], BINS, weights=wb ** 2)
    sp, _ = np.histogram(s.p["bb"][mp], BINS, weights=s.p["w"][mp])
    return sp, sb, s2b


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", default="2024")
    ap.add_argument("--outdir", default="figures_txbb_study")
    ap.add_argument("--root", default=t.HERE)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    with contextlib.redirect_stdout(io.StringIO()):
        S, _ = t.load_year(a.year, a.root, False)
    if S is None:
        raise SystemExit(f"{a.year}: inputs incomplete")

    x = 0.5 * (BINS[1:] + BINS[:-1])
    xe = 0.5 * np.diff(BINS)
    cmap = plt.cm.plasma(np.linspace(0, 0.85, len(PT_SLICES)))

    fig, axes = plt.subplots(2, 3, figsize=(13.2, 6.0), sharex=True,
                             gridspec_kw=dict(height_ratios=[2.0, 1.25], hspace=0.07,
                                              wspace=0.08))
    rows = []
    for col, (rkey, rlab) in enumerate(REGIONS):
        ax, rax = axes[0][col], axes[1][col]
        n_tot = int(region_mask(S["data"].b, rkey).sum())
        for (lo, hi), c in zip(PT_SLICES, cmap):
            d = binned_in_region(S["data"], rkey, lo, hi)
            m = binned_in_region(S["ttbar"], rkey, lo, hi)
            ok = (d[1] >= MIN_EVENTS) & (m[1] >= 5)
            if ok.sum() < 2:
                continue
            ed, red, _, _ = t.eff(*d)
            em, _, _, _ = t.eff(*m)
            s, se = t.scale_factor(d, m)
            lab = f"{lo:.0f}-{hi:.0f}" if col == 0 else None
            ax.errorbar(x[ok], ed[ok], yerr=red[ok], xerr=xe[ok], fmt="o", ms=3.4,
                        color=c, lw=1.1, label=lab)
            ax.plot(x[ok], em[ok], ls="--", color=c, alpha=0.55, lw=1.1)
            rax.errorbar(x[ok], s[ok], yerr=se[ok], xerr=xe[ok], fmt="o", ms=3.4,
                         color=c, lw=1.1)
            for i in np.where(ok)[0]:
                rows.append(dict(year=a.year, region=rkey, pt_lo=lo, pt_hi=hi,
                                 txbb_lo=BINS[i], txbb_hi=min(BINS[i + 1], 1.0),
                                 n_data=float(d[1][i]), eff_data=float(ed[i]),
                                 eff_ttbar=float(em[i]), sf=float(s[i]),
                                 sf_err=float(se[i])))
        ax.set_title(f"{rlab}   ({n_tot:,} data events)", fontsize=11)
        ax.set_ylim(0.15, 1.08); ax.grid(alpha=0.3)
        rax.axhline(1.0, color="k", ls="--", lw=1)
        rax.set_ylim(0.55, 1.15); rax.grid(alpha=0.3)
        rax.set_xlabel(r"candidate-jet TX$_{bb}$")
        rax.set_xlim(0, 1)
        if col:
            ax.tick_params(labelleft=False); rax.tick_params(labelleft=False)
    axes[0][0].set_ylabel("Trigger OR efficiency")
    axes[1][0].set_ylabel(r"SF = data / $t\bar{t}$")
    axes[0][0].legend(title=r"candidate-jet $p_T$ [GeV]", fontsize=7.5,
                      title_fontsize=7.5, loc="lower right", framealpha=0.9,
                      handletextpad=0.3, labelspacing=0.25)
    fig.suptitle(f"{a.year} — efficiency and SF vs TX$_{{bb}}$ inside each analysis region "
                 f"(points = data, dashed = $t\\bar{{t}}$)", y=0.965, fontsize=12)
    p = os.path.join(a.outdir, f"region_score_{a.year}.png")
    fig.savefig(p, dpi=180, bbox_inches="tight")
    plt.close(fig)

    cp = os.path.join(a.outdir, f"region_score_{a.year}.csv")
    with open(cp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

    # how much does the SF move inside each region, per pT slice?
    print(f"{a.year}: SF spread across TXbb bins, within each region")
    print(f"{'region':>9}{'pT slice':>12}{'bins':>6}{'SF min':>9}{'SF max':>9}{'spread':>9}")
    for rkey, rlab in REGIONS:
        for lo, hi in PT_SLICES:
            v = [r["sf"] for r in rows if r["region"] == rkey
                 and r["pt_lo"] == lo and r["pt_hi"] == hi and np.isfinite(r["sf"])]
            if len(v) < 2:
                continue
            print(f"{rlab:>9}{f'{lo:.0f}-{hi:.0f}':>12}{len(v):>6}"
                  f"{min(v):>9.3f}{max(v):>9.3f}{max(v)-min(v):>9.3f}")
    print(f"\n-> {p}\n-> {cp}")


if __name__ == "__main__":
    main()
