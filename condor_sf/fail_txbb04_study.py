"""Meeting 2026-09-25 follow-ups on the fail region, from the inclusive _txbb run.

1. Fail-region SF spread with TXbb < 0.4 excluded (vs all of fail), in the
   slide-3 format (max-min of the per-TXbb-bin SF per pT slice) and as the
   occupancy-weighted RMS used on slide 4; plus the integrated fail SF and the
   fraction of fail events removed by the cut.
2. The slide-3 figure with TXbbcc on the x-axis instead of TXbb. Fail lives
   below the 0.82 WP and pass-bb / pass-cc above it, so each column gets its
   own TXbbcc binning.

Usage (coffea apptainer):  python3 fail_txbb04_study.py [--years 2024]
"""
from __future__ import annotations
import argparse, contextlib, csv, io, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import txbb_study as t  # noqa: E402
from make_region_score_fig import region_mask, PT_SLICES, MIN_EVENTS  # noqa: E402

TXBB_BINS = np.array([0, .1, .2, .3, .4, .5, .6, .7, .8, .9, 1.0 + 1e-9])
TXBBCC_BINS = {
    "fail": np.array([0, .4, .5, .6, .7, .76, .82]),
    "pass_bb": np.array([.82, .86, .9, .93, .96, .98, 1.0 + 1e-9]),
    "pass_cc": np.array([.82, .86, .9, .93, .96, .98, 1.0 + 1e-9]),
}
REGIONS = [("fail", "fail"), ("pass_bb", "pass-bb"), ("pass_cc", "pass-cc")]
WINDOWS = [(450, 1000, ">=450"), (350, 450, "350-450")]


def binned(s, region, lo, hi, var, edges, extra=None):
    def sel(d):
        m = (region_mask(d, region) & (d["msd"] >= t.MSD_LO) & (d["msd"] < t.MSD_HI)
             & (d["pt"] >= lo) & (d["pt"] < hi))
        return m if extra is None else m & extra(d)
    mb, mp = sel(s.b), sel(s.p)
    wb = s.b["w"][mb]
    return (np.histogram(s.p[var][mp], edges, weights=s.p["w"][mp])[0],
            np.histogram(s.b[var][mb], edges, weights=wb)[0],
            np.histogram(s.b[var][mb], edges, weights=wb ** 2)[0])


def integ(s, region, lo, hi, extra=None):
    one = np.array([-1e9, 1e9])
    return binned(s, region, lo, hi, "pt", one, extra)


def spread(S, region, lo, hi, extra=None):
    d = binned(S["data"], region, lo, hi, "bb", TXBB_BINS, extra)
    m = binned(S["ttbar"], region, lo, hi, "bb", TXBB_BINS, extra)
    ok = (d[1] >= MIN_EVENTS) & (m[1] >= 5)
    s, _ = t.scale_factor(d, m)
    ok &= np.isfinite(s)
    si, sie = t.scale_factor(integ(S["data"], region, lo, hi, extra),
                             integ(S["ttbar"], region, lo, hi, extra))
    if ok.sum() < 2:
        return None
    v, w = s[ok], d[1][ok]
    return dict(n=int(ok.sum()), rng=float(v.max() - v.min()),
                wrms=float(np.sqrt(np.sum(w * (v - si[0]) ** 2) / w.sum())),
                sf=float(si[0]), sfe=float(sie[0]), ndata=float(d[1].sum()))


def fig_txbbcc(year, S, outdir):
    fig, axes = plt.subplots(2, 3, figsize=(13.2, 6.0), sharex=False,
                             gridspec_kw=dict(height_ratios=[2.0, 1.25], hspace=0.07,
                                              wspace=0.08))
    cmap = plt.cm.plasma(np.linspace(0, 0.85, len(PT_SLICES)))
    rows = []
    for col, (rk, rl) in enumerate(REGIONS):
        ax, rax = axes[0][col], axes[1][col]
        E = TXBBCC_BINS[rk]; x = 0.5 * (E[1:] + E[:-1]); xe = 0.5 * np.diff(E)
        ntot = int(region_mask(S["data"].b, rk).sum())
        for (lo, hi), c in zip(PT_SLICES, cmap):
            d = binned(S["data"], rk, lo, hi, "bbcc", E)
            m = binned(S["ttbar"], rk, lo, hi, "bbcc", E)
            ok = (d[1] >= MIN_EVENTS) & (m[1] >= 5)
            if ok.sum() < 2:
                continue
            ed, red, _, _ = t.eff(*d); em, _, _, _ = t.eff(*m)
            s, se = t.scale_factor(d, m)
            ax.errorbar(x[ok], ed[ok], yerr=red[ok], xerr=xe[ok], fmt="o", ms=3.4, color=c,
                        lw=1.1, label=f"{lo}-{hi}" if col == 0 else None)
            ax.plot(x[ok], em[ok], ls="--", color=c, alpha=0.55, lw=1.1)
            rax.errorbar(x[ok], s[ok], yerr=se[ok], xerr=xe[ok], fmt="o", ms=3.4, color=c, lw=1.1)
            v = s[ok & np.isfinite(s)]
            rows.append(dict(year=year, region=rk, pt=f"{lo}-{hi}", nbins=len(v),
                             spread=float(v.max() - v.min()) if len(v) > 1 else np.nan))
        ax.set_title(f"{rl}   ({ntot:,} data events)", fontsize=11)
        ax.set_ylim(0.15, 1.08); ax.grid(alpha=0.3); ax.set_xlim(E[0], min(E[-1], 1))
        ax.tick_params(labelbottom=False)
        rax.axhline(1, color="k", ls="--", lw=1); rax.grid(alpha=0.3)
        # fail reaches SF ~0.3 in its lowest-score bin; give it its own scale
        rax.set_ylim(*((0.2, 1.1) if rk == "fail" else (0.7, 1.08)))
        rax.set_xlim(E[0], min(E[-1], 1)); rax.set_xlabel(r"candidate-jet TX$_{bbcc}$")
        if col:
            ax.tick_params(labelleft=False)
    axes[0][0].set_ylabel("Trigger OR efficiency"); axes[1][0].set_ylabel(r"SF = data / $t\bar{t}$")
    axes[0][0].legend(title=r"candidate-jet $p_T$ [GeV]", fontsize=7.5, title_fontsize=7.5,
                      loc="lower right", framealpha=0.9, handletextpad=0.3, labelspacing=0.25)
    fig.suptitle(f"{year} — efficiency and SF vs TX$_{{bbcc}}$ inside each analysis region "
                 f"(points = data, dashed = $t\\bar{{t}}$)", y=0.965, fontsize=12)
    p = os.path.join(outdir, f"region_score_{year}_txbbcc.png")
    fig.savefig(p, dpi=180, bbox_inches="tight"); plt.close(fig)
    return p, rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--years", default=",".join(t.YEARS))
    ap.add_argument("--outdir", default="figures_txbb_study")
    a = ap.parse_args()
    ge04 = lambda d: d["bb"] >= 0.4  # noqa: E731
    out = []
    for year in [y for y in a.years.split(",") if y]:
        with contextlib.redirect_stdout(io.StringIO()):
            S, _ = t.load_year(year, t.HERE, False)
        if S is None:
            print(f"[{year}] incomplete"); continue
        fb = S["data"].b; fm = region_mask(fb, "fail")
        print(f"\n===== {year}   fail events with TXbb<0.4: "
              f"{(fm & (fb['bb'] < 0.4)).sum() / fm.sum():.1%} of fail (all pT);"
              f"   fail TXbbcc range [{fb['bbcc'][fm].min():.2f}, {fb['bbcc'][fm].max():.2f}]")
        print(f"{'pT':>10} | {'all fail: spread  wRMS   SF':>30} | {'TXbb>=0.4: spread  wRMS   SF':>31} | kept")
        for lo, hi in PT_SLICES + [(w[0], w[1]) for w in WINDOWS]:
            A = spread(S, "fail", lo, hi); B = spread(S, "fail", lo, hi, ge04)
            if A is None:
                continue
            fmt = lambda r: (f"{r['rng']:>8.3f} {r['wrms']:>6.3f} {r['sf']:.3f}±{r['sfe']:.3f}"  # noqa: E731
                             if r else f"{'(<2 bins)':>28}")
            keep = B["ndata"] / A["ndata"] if B else float("nan")
            print(f"{f'{lo}-{hi}':>10} | {fmt(A):>30} | {fmt(B):>31} | {keep:.0%}")
            for lab, r in (("all", A), ("ge04", B)):
                if r:
                    out.append(dict(year=year, pt_lo=lo, pt_hi=hi, sel=lab, **r))
        if year == "2024" or len(a.years.split(",")) == 1:
            p, rows = fig_txbbcc(year, S, a.outdir)
            print(f"\nTXbbcc-binned spread, {year} (slide-3 format):")
            for rk, rl in REGIONS:
                print(f"  {rl:>8}: " + "  ".join(f"{r['pt']}:{r['spread']:.3f}"
                                                  for r in rows if r["region"] == rk))
            print(f"-> {p}")
    with open(os.path.join(a.outdir, "fail_txbb04_spread.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)


if __name__ == "__main__":
    main()
