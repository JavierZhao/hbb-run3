"""Fail-region trigger turn-on vs pT under a TXbbcc floor -- and the reverse.

Two complementary views of the same 2D (pT, TXbbcc) efficiency surface:

  (a) turn-on in pT, one curve per TXbbcc *floor* (score >= floor). This is what
      a lowered analysis threshold would see if the fail region were also given a
      tagger lower bound.

  (b) the reverse: efficiency vs TXbbcc *score bin*, one curve per pT slice. If
      the trigger response factorised into (mSD, pT) alone these curves would be
      flat in score; the extent to which they are not is the size of the
      factorisation breakdown.

Both are shown for data, MC and their ratio, plus the 2D surface itself.

The fail region is score < TXBB_WP (0.82) by definition, so a floor selects the
slice [floor, 0.82). A floor of 0.8 therefore leaves only a thin sliver.

Input: the low-baseline control production. Prefers the full-statistics
_pt350 fan-out (350 GeV floor); falls back to _ptlow (300 GeV floor, quick test)
if asked for a lower pT range.

Usage:
    python3 fail_score_pt_study.py --year 2024 --tag _pt350 --outdir figures_scorept_2024
"""
from __future__ import annotations
import argparse, csv, os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from coffea import util
import scale_factor_2d as sf
from plot_style import use_compact
use_compact()

VAR = "pt_vs_msd"
WP = sf.TXBB_WP                     # 0.82: fail region upper bound
FLOORS = [0.0, 0.20, 0.40, 0.50, 0.60, 0.70]
SCORE_BINS = np.array([0.0, 0.20, 0.40, 0.55, 0.65, 0.72, 0.78, WP])
PT_BINS = np.array([350, 375, 400, 425, 450, 475, 500, 550, 600, 700, 1000], float)
PT_SLICES = [(350, 400), (400, 450), (450, 500), (500, 600), (600, 1000)]
MSD_LO, MSD_HI = sf.MSD_MIN_AN, sf.MSD_MAX_AN


def load(year, tag, side, cdir):
    p = os.path.join(cdir, f"sf_2d_{year}_Inclusive_fail_ttbar{tag}_{side}.coffea")
    if not os.path.exists(p):
        sys.exit(f"missing {p}")
    return util.load(p)


def cols(out, which):
    """(pt, msd, score) for the baseline or the trigger-OR numerator."""
    if which == "base":
        n = out["Baseline"][VAR]
        return (np.asarray(n["y"], float), np.asarray(n["x"], float),
                np.asarray(n["score"], float))
    n = out["Numerator"][VAR]
    return (np.asarray(n["pass_y"], float), np.asarray(n["pass_x"], float),
            np.asarray(n["pass_score"], float))


def _msd(m):
    return (m >= MSD_LO) & (m < MSD_HI)


def eff_1d(out, bins, axis, floor=None, pt_win=None):
    """Binned efficiency along `axis` ('pt' or 'score'), with an optional TXbbcc
    floor or pT window applied. Returns (k, n)."""
    bp, bm, bs = cols(out, "base")
    pp, pm, ps = cols(out, "num")

    def sel(pt, msd, sc):
        m = _msd(msd)
        if floor is not None:
            m &= sc >= floor
        if pt_win is not None:
            m &= (pt >= pt_win[0]) & (pt < pt_win[1])
        return m

    bsel, psel = sel(bp, bm, bs), sel(pp, pm, ps)
    bv = bp[bsel] if axis == "pt" else bs[bsel]
    pv = pp[psel] if axis == "pt" else ps[psel]
    n, _ = np.histogram(bv, bins=bins)
    k, _ = np.histogram(pv, bins=bins)
    return k.astype(float), n.astype(float)


def _panel(ax_e, ax_r, x, xerr, k_d, n_d, k_m, n_m, color, label):
    ed, red = sf.binomial_eff_err(k_d, n_d)
    em, _ = sf.binomial_eff_err(k_m, n_m)
    s, se = sf.sf_err_from_counts(k_d, n_d, k_m, n_m)
    ax_e.errorbar(x, ed, yerr=red, xerr=xerr, fmt="o", color=color, ms=4, label=label)
    ax_e.plot(x, em, ls="--", color=color, alpha=0.55, lw=1.2)
    ax_r.errorbar(x, s, yerr=se, xerr=xerr, fmt="o", color=color, ms=4)
    return ed, em, s, se


def fig_pt_by_floor(out_d, out_m, tag, outdir, rows):
    ctr = 0.5 * (PT_BINS[1:] + PT_BINS[:-1]); xe = 0.5 * np.diff(PT_BINS)
    fig, (ax, rax) = plt.subplots(2, 1, figsize=(8, 6.4), sharex=True,
                                  gridspec_kw=dict(height_ratios=[2.2, 1], hspace=0.08))
    cmap = plt.cm.viridis(np.linspace(0, 0.88, len(FLOORS)))
    for f, c in zip(FLOORS, cmap):
        kd, nd = eff_1d(out_d, PT_BINS, "pt", floor=f)
        km, nm = eff_1d(out_m, PT_BINS, "pt", floor=f)
        if nd.sum() < 50:
            continue
        lab = "no floor" if f == 0 else f"$\\geq${f:.2f}"
        ed, em, s, se = _panel(ax, rax, ctr, xe, kd, nd, km, nm, c, lab)
        for i in range(len(ctr)):
            if nd[i] > 0:
                rows.append(dict(view="pt_by_floor", floor=f, x_lo=PT_BINS[i],
                                 x_hi=PT_BINS[i+1], k_data=int(kd[i]), n_data=int(nd[i]),
                                 k_mc=int(km[i]), n_mc=int(nm[i]),
                                 eff_data=ed[i], eff_mc=em[i], sf=s[i], sf_err=se[i]))
    ax.axvline(450, color="grey", ls=":", lw=1.2)
    ax.axvspan(350, 450, color="tab:orange", alpha=0.08)
    ax.set_ylabel("Trigger OR efficiency"); ax.set_ylim(0.25, 1.05)
    ax.legend(title="TXbbcc floor", fontsize=8, ncol=2, loc="lower right")
    ax.set_title(f"{tag} fail region — $p_T$ turn-on vs TXbbcc floor "
                 f"(points = data, dashed = MC)")
    ax.grid(alpha=0.3)
    rax.axhline(1.0, color="k", ls="--", lw=1)
    rax.axvline(450, color="grey", ls=":", lw=1.2)
    rax.axvspan(350, 450, color="tab:orange", alpha=0.08)
    rax.set_ylabel("SF = data/MC"); rax.set_xlabel(r"Candidate-jet $p_T$ [GeV]")
    rax.set_ylim(0.55, 1.15); rax.grid(alpha=0.3)
    p = os.path.join(outdir, f"effpt_by_scorefloor_{tag}.png")
    fig.savefig(p, dpi=180, bbox_inches="tight"); plt.close(fig); return p


def fig_score_by_pt(out_d, out_m, tag, outdir, rows):
    ctr = 0.5 * (SCORE_BINS[1:] + SCORE_BINS[:-1]); xe = 0.5 * np.diff(SCORE_BINS)
    fig, (ax, rax) = plt.subplots(2, 1, figsize=(8, 6.4), sharex=True,
                                  gridspec_kw=dict(height_ratios=[2.2, 1], hspace=0.08))
    cmap = plt.cm.plasma(np.linspace(0, 0.85, len(PT_SLICES)))
    for (lo, hi), c in zip(PT_SLICES, cmap):
        kd, nd = eff_1d(out_d, SCORE_BINS, "score", pt_win=(lo, hi))
        km, nm = eff_1d(out_m, SCORE_BINS, "score", pt_win=(lo, hi))
        if nd.sum() < 50:
            continue
        ed, em, s, se = _panel(ax, rax, ctr, xe, kd, nd, km, nm, c, f"{lo:.0f}-{hi:.0f} GeV")
        for i in range(len(ctr)):
            if nd[i] > 0:
                rows.append(dict(view="score_by_pt", floor=f"{lo:.0f}-{hi:.0f}",
                                 x_lo=SCORE_BINS[i], x_hi=SCORE_BINS[i+1],
                                 k_data=int(kd[i]), n_data=int(nd[i]),
                                 k_mc=int(km[i]), n_mc=int(nm[i]),
                                 eff_data=ed[i], eff_mc=em[i], sf=s[i], sf_err=se[i]))
    # 5 entries in 3 columns is two rows, and dropping the floor to 0.10 leaves
    # clear space beneath the lowest curve (~0.43) for it to sit in.
    ax.set_ylabel("Trigger OR efficiency"); ax.set_ylim(0.05, 1.05)
    ax.legend(title=r"candidate-jet $p_T$", fontsize=7.5, ncol=3, loc="lower left",
              bbox_to_anchor=(0.005, 0.02), framealpha=0.9,
              columnspacing=1.0, handletextpad=0.4)
    ax.set_title(f"{tag} fail region — efficiency vs TXbbcc, per $p_T$ slice "
                 f"(points = data, dashed = MC)")
    ax.grid(alpha=0.3)
    rax.axhline(1.0, color="k", ls="--", lw=1)
    rax.set_ylabel("SF = data/MC"); rax.set_xlabel(r"Leading jet $TX_{bbcc}$ score")
    rax.set_ylim(0.55, 1.15); rax.grid(alpha=0.3)
    p = os.path.join(outdir, f"effscore_by_pt_{tag}.png")
    fig.savefig(p, dpi=180, bbox_inches="tight"); plt.close(fig); return p


def fig_2d(out_d, out_m, tag, outdir):
    """The underlying 2D (score, pT) surface: data eff, MC eff, and SF.

    Drawn on categorical (equal-width) cells rather than the true axis scale:
    the pT bins are strongly unequal, so a linear axis squeezes the 350-450 rows
    -- exactly the ones this study is about -- into an unreadable sliver.
    """
    bp, bm, bs = cols(out_d, "base"); pp, pm, ps = cols(out_d, "num")
    mb, mm, ms_ = cols(out_m, "base"); qp, qm, qs = cols(out_m, "num")
    E = [SCORE_BINS, PT_BINS]
    nd, _, _ = np.histogram2d(bs[_msd(bm)], bp[_msd(bm)], bins=E)
    kd, _, _ = np.histogram2d(ps[_msd(pm)], pp[_msd(pm)], bins=E)
    nm, _, _ = np.histogram2d(ms_[_msd(mm)], mb[_msd(mm)], bins=E)
    km, _, _ = np.histogram2d(qs[_msd(qm)], qp[_msd(qm)], bins=E)
    with np.errstate(divide="ignore", invalid="ignore"):
        ed = np.where(nd > 0, kd / nd, np.nan)
        em = np.where(nm > 0, km / nm, np.nan)
        s = np.where((em > 0) & np.isfinite(ed), ed / em, np.nan)

    ix = np.arange(len(SCORE_BINS)); iy = np.arange(len(PT_BINS))
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8))
    for a, M, ttl, vmin, vmax, cm in (
            (axes[0], ed, "data efficiency", 0.2, 1.0, "viridis"),
            (axes[1], em, "MC efficiency", 0.2, 1.0, "viridis"),
            (axes[2], s, "SF = data/MC", 0.6, 1.02, "RdYlBu_r")):
        mesh = a.pcolormesh(ix, iy, np.ma.masked_invalid(M).T, cmap=cm,
                            vmin=vmin, vmax=vmax)
        fig.colorbar(mesh, ax=a)
        for i in range(M.shape[0]):
            for j in range(M.shape[1]):
                if np.isfinite(M[i, j]):
                    a.text(i + 0.5, j + 0.5, f"{M[i,j]:.2f}", ha="center",
                           va="center", fontsize=7,
                           color=("w" if (cm == "viridis" and M[i, j] < 0.55) else "k"))
        a.set_xticks(ix); a.set_xticklabels([f"{v:.2f}" for v in SCORE_BINS],
                                            fontsize=7, rotation=45)
        a.set_yticks(iy); a.set_yticklabels([f"{v:.0f}" for v in PT_BINS], fontsize=7)
        # 450 GeV boundary, in index coordinates
        a.axhline(float(np.searchsorted(PT_BINS, 450.0)), color="k", ls=":", lw=1.4)
        a.set_xlabel(r"$TX_{bbcc}$"); a.set_title(ttl)
    axes[0].set_ylabel(r"candidate-jet $p_T$ [GeV]")
    fig.suptitle(f"{tag} fail region — trigger efficiency surface in (TXbbcc, $p_T$); "
                 f"dotted line = 450 GeV", y=1.02)
    p = os.path.join(outdir, f"eff2d_score_pt_{tag}.png")
    fig.savefig(p, dpi=180, bbox_inches="tight"); plt.close(fig); return p


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", default="2024")
    ap.add_argument("--tag", default="_pt350")
    ap.add_argument("--mc-sample", default="ttbar")
    ap.add_argument("--coffea-dir", default=None)
    ap.add_argument("--outdir", default=None)
    a = ap.parse_args()
    cdir = a.coffea_dir or f"sf_2d_{a.year}/output"
    outdir = a.outdir or f"figures_scorept_{a.year}"
    os.makedirs(outdir, exist_ok=True)
    od, om = load(a.year, a.tag, "data", cdir), load(a.year, a.tag, "mc", cdir)
    tag = f"{a.year}{a.tag}"
    rows = []
    ps = [fig_pt_by_floor(od, om, tag, outdir, rows),
          fig_score_by_pt(od, om, tag, outdir, rows),
          fig_2d(od, om, tag, outdir)]
    cp = os.path.join(outdir, f"scorept_{tag}.csv")
    with open(cp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    for p in ps: print(f"  -> {p}")
    print(f"  -> {cp}")

    # console summary: how much does the SF move with the floor, per pT window?
    print(f"\n=== {tag}: SF vs TXbbcc floor, by pT window ===")
    print(f"{'floor':>7} " + "".join(f"{f'{lo:.0f}-{hi:.0f}':>16}" for lo, hi in PT_SLICES))
    for f in FLOORS:
        cells = []
        for lo, hi in PT_SLICES:
            kd, nd = eff_1d(od, np.array([lo, hi], float), "pt", floor=f)
            km, nm = eff_1d(om, np.array([lo, hi], float), "pt", floor=f)
            if nd[0] < 20:
                cells.append(f"{'--':>16}"); continue
            s, se = sf.sf_err_from_counts(kd, nd, km, nm)
            cells.append(f"{s[0]:>9.4f}±{se[0]:<6.4f}")
        lab = "none" if f == 0 else f"{f:.2f}"
        print(f"{lab:>7} " + "".join(cells))


if __name__ == "__main__":
    main()
