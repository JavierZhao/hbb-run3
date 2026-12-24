"""Fine-binned trigger turn-on curves with fitted turn-on points.

The efficiency tables elsewhere in this study use coarse analysis-style bins
(350/375/400/...). Those are right for quoting an SF but too coarse to show the
*shape* of the turn-on. Here the rise is binned finely and fitted with

    eff(pT) = plateau * 0.5 * [ 1 + erf( (pT - mu) / (sqrt(2) sigma) ) ]

so the turn-on can be quoted as numbers rather than eyeballed: mu is the 50%
point, and the fit is inverted for the pT at which the OR reaches 95% and 99%
of its own plateau. Data and MC are fitted separately -- the gap between their
turn-on points is the thing the SF has to absorb.

Views produced (per year/region):
  turnon_fine_<tag>.png        combined OR, data vs MC, fits, 95%/99% markers
  turnon_fine_legs_<tag>.png   each trigger leg separately (data)
  turnon_fine_byfloor_<tag>.png  combined OR under several TXbbcc floors
  turnon_fine_byregion_<year>.png  fail vs pass-bb vs pass-cc

Usage:
    python3 plot_turnon_curves.py --year 2024 --tag _pt350
    python3 plot_turnon_curves.py --year 2024 --tag _ptlow --pt-lo 300
"""
from __future__ import annotations
import argparse, csv, os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from scipy.special import erf

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from coffea import util
import scale_factor_2d as sf
from plot_style import use_compact
use_compact()

VAR = "pt_vs_msd"
MSD_LO, MSD_HI = sf.MSD_MIN_AN, sf.MSD_MAX_AN
FLOORS = [0.0, 0.40, 0.60, 0.70]


def fine_bins(lo=350.0, fine_hi=620.0, step=15.0):
    """Fine bins through the turn-on, coarse in the plateau where nothing moves."""
    return np.concatenate([np.arange(lo, fine_hi, step), [650, 700, 800, 1000]])


def load(year, region, tag, side, cdir, mc="ttbar"):
    p = os.path.join(cdir, f"sf_2d_{year}_Inclusive_{region}_{mc}{tag}_{side}.coffea")
    return util.load(p) if os.path.exists(p) else None


def _cols(out, which, trig=None):
    if which == "base":
        n = out["Baseline"][VAR]
        return (np.asarray(n["y"], float), np.asarray(n["x"], float),
                np.asarray(n["score"], float))
    n = out["PerTrigger"][trig][VAR] if trig else out["Numerator"][VAR]
    return (np.asarray(n["pass_y"], float), np.asarray(n["pass_x"], float),
            np.asarray(n["pass_score"], float))


def eff(out, bins, trig=None, floor=None):
    bp, bm, bs = _cols(out, "base")
    pp, pm, ps = _cols(out, "num", trig)
    mb = (bm >= MSD_LO) & (bm < MSD_HI)
    mp = (pm >= MSD_LO) & (pm < MSD_HI)
    if floor:
        mb &= bs >= floor; mp &= ps >= floor
    n, _ = np.histogram(bp[mb], bins=bins)
    k, _ = np.histogram(pp[mp], bins=bins)
    e, r = sf.binomial_eff_err(k.astype(float), n.astype(float))
    return e, r, k.astype(float), n.astype(float)


def _model(x, c, amp, mu, sigma):
    """Offset + erf.

    A single erf cannot describe this OR: the low-threshold b-tagged leg is
    already partly efficient at 350, and the AK8PFJet425 leg adds a sharp step on
    top. Fitting a pure erf undershoots the data below 400 by ~0.1. The constant
    `c` absorbs the always-on component so the erf describes only the step.
    """
    return c + amp * 0.5 * (1.0 + erf((x - mu) / (np.sqrt(2.0) * np.abs(sigma))))


def _cross(ctr, e, target):
    """Model-independent pT at which the measured efficiency first reaches
    `target`, by linear interpolation between the two straddling bins."""
    for i in range(1, len(e)):
        if np.isfinite(e[i-1]) and np.isfinite(e[i]) and e[i-1] < target <= e[i]:
            f = (target - e[i-1]) / (e[i] - e[i-1])
            return ctr[i-1] + f * (ctr[i] - ctr[i-1])
    return np.nan


def fit_turnon(ctr, e, r, n):
    """Fit offset+erf and also read off the measured crossings.

    The quoted 95%/99% points are the *interpolated measured* ones -- they do not
    depend on the functional form. The fit is kept only as a smooth guide and as
    the source of the plateau value the fractions are taken relative to.
    """
    ok = np.isfinite(e) & (n > 20) & (r > 0)
    if ok.sum() < 5:
        return None
    try:
        p, _ = curve_fit(_model, ctr[ok], e[ok], sigma=r[ok],
                         p0=[0.4, 0.6, 440.0, 50.0], maxfev=40000,
                         bounds=([0.0, 0.0, 300.0, 5.0], [1.0, 1.0, 700.0, 300.0]))
    except Exception:
        return None
    c, amp, mu, sigma = p[0], p[1], p[2], abs(p[3])
    plateau = float(np.nanmax(e[ok][ctr[ok] > 550])) if (ctr[ok] > 550).any() else c + amp
    return dict(c=c, amp=amp, plateau=plateau, mu=mu, sigma=sigma,
                x95=_cross(ctr, e, 0.95 * plateau),
                x99=_cross(ctr, e, 0.99 * plateau))


def _draw(ax, ctr, xerr, e, r, color, marker, label, fitres=None, xs=None):
    ax.errorbar(ctr, e, yerr=r, xerr=xerr, fmt=marker, color=color, ms=4, label=label)
    if fitres and xs is not None:
        ax.plot(xs, _model(xs, fitres["c"], fitres["amp"], fitres["mu"], fitres["sigma"]),
                color=color, lw=1.2, alpha=0.8)


def fig_or(year, region, tag, cdir, outdir, bins, rows):
    od, om = load(year, region, tag, "data", cdir), load(year, region, tag, "mc", cdir)
    if od is None or om is None:
        return None
    ctr = 0.5 * (bins[1:] + bins[:-1]); xerr = 0.5 * np.diff(bins)
    xs = np.linspace(bins[0], 700, 400)
    ed, rd, kd, nd = eff(od, bins)
    em, rm, km, nm = eff(om, bins)
    fd, fm = fit_turnon(ctr, ed, rd, nd), fit_turnon(ctr, em, rm, nm)

    fig, (ax, rax) = plt.subplots(2, 1, figsize=(8, 6.4), sharex=True,
                                  gridspec_kw=dict(height_ratios=[2.3, 1], hspace=0.08))
    _draw(ax, ctr, xerr, ed, rd, "k", "o", "data", fd, xs)
    _draw(ax, ctr, xerr, em, rm, "tab:blue", "s", r"MC ($t\bar{t}$)", fm, xs)
    for f, c, nm_ in ((fd, "k", "data"), (fm, "tab:blue", "MC")):
        if not f: continue
        for q, ls in (("x95", ":"), ("x99", "-.")):
            ax.axvline(f[q], color=c, ls=ls, lw=1.0, alpha=0.65)
    ax.axvline(450, color="tab:red", ls="--", lw=1.3, label="current 450 GeV cut")
    ax.set_ylabel("Trigger OR efficiency"); ax.set_ylim(0, 1.08)
    ax.set_title(f"{year} {region} — combined-OR turn-on (fit: erf)")
    ax.legend(fontsize=8, loc="lower right"); ax.grid(alpha=0.3)
    if fd and fm:
        ax.text(0.02, 0.96,
                f"95% of plateau:  data {fd['x95']:.0f}, MC {fm['x95']:.0f} GeV\n"
                f"99% of plateau:  data {fd['x99']:.0f}, MC {fm['x99']:.0f} GeV",
                transform=ax.transAxes, va="top", fontsize=8.5,
                bbox=dict(fc="w", ec="0.7", alpha=0.9))
        rows.append(dict(year=year, region=region, view="OR", floor="", leg="OR",
                         data_x95=fd["x95"], data_x99=fd["x99"], data_mu=fd["mu"],
                         mc_x95=fm["x95"], mc_x99=fm["x99"], mc_mu=fm["mu"]))
    s, se = sf.sf_err_from_counts(kd, nd, km, nm)
    rax.axhline(1.0, color="k", ls="--", lw=1)
    rax.errorbar(ctr, s, yerr=se, xerr=xerr, fmt="^", color="tab:red", ms=4)
    rax.axvline(450, color="tab:red", ls="--", lw=1.3)
    rax.set_ylabel("SF = data/MC"); rax.set_xlabel(r"Candidate-jet $p_T$ [GeV]")
    rax.set_ylim(0.5, 1.15); rax.grid(alpha=0.3)
    p = os.path.join(outdir, f"turnon_fine_{year}_{region}{tag}.png")
    fig.savefig(p, dpi=180, bbox_inches="tight"); plt.close(fig); return p


def fig_legs(year, region, tag, cdir, outdir, bins):
    od = load(year, region, tag, "data", cdir)
    if od is None: return None
    ctr = 0.5 * (bins[1:] + bins[:-1])
    fig, ax = plt.subplots(figsize=(8, 5))
    e, r, _, _ = eff(od, bins)
    ax.errorbar(ctr, e, yerr=r, fmt="o-", color="k", lw=2, ms=4, label="Combined OR", zorder=5)
    for t in sf.trigger_dict_periods[year]:
        if t not in od.get("PerTrigger", {}): continue
        e, r, _, n = eff(od, bins, trig=t)
        ax.errorbar(ctr, e, yerr=r, fmt="o-", lw=1.1, ms=3, alpha=0.8,
                    label=t.replace("HLT_", "")[:40])
    ax.axvline(450, color="tab:red", ls="--", lw=1.3)
    ax.set_xlabel(r"Candidate-jet $p_T$ [GeV]"); ax.set_ylabel("Data efficiency")
    ax.set_ylim(0, 1.05); ax.set_title(f"{year} {region} — per-leg turn-on (data)")
    ax.legend(fontsize=7, loc="upper left", ncol=2); ax.grid(alpha=0.3)
    p = os.path.join(outdir, f"turnon_fine_legs_{year}_{region}{tag}.png")
    fig.savefig(p, dpi=180, bbox_inches="tight"); plt.close(fig); return p


def fig_byfloor(year, region, tag, cdir, outdir, bins, rows):
    od, om = load(year, region, tag, "data", cdir), load(year, region, tag, "mc", cdir)
    if od is None: return None
    ctr = 0.5 * (bins[1:] + bins[:-1]); xs = np.linspace(bins[0], 700, 400)
    fig, (ax, rax) = plt.subplots(2, 1, figsize=(8, 6.4), sharex=True,
                                  gridspec_kw=dict(height_ratios=[2.3, 1], hspace=0.08))
    cols = plt.cm.viridis(np.linspace(0, 0.85, len(FLOORS)))
    for f, c in zip(FLOORS, cols):
        ed, rd, kd, nd = eff(od, bins, floor=f or None)
        em, rm, km, nm = eff(om, bins, floor=f or None)
        if nd.sum() < 200: continue
        lab = "no floor" if f == 0 else f"TXbbcc $\\geq${f:.2f}"
        fd = fit_turnon(ctr, ed, rd, nd)
        _draw(ax, ctr, None, ed, rd, c, "o", lab, fd, xs)
        s, se = sf.sf_err_from_counts(kd, nd, km, nm)
        rax.errorbar(ctr, s, yerr=se, fmt="o", color=c, ms=3.5)
        if fd:
            rows.append(dict(year=year, region=region, view="byfloor", floor=f, leg="OR",
                             data_x95=fd["x95"], data_x99=fd["x99"], data_mu=fd["mu"],
                             mc_x95="", mc_x99="", mc_mu=""))
    ax.axvline(450, color="tab:red", ls="--", lw=1.3)
    ax.set_ylabel("Data efficiency (combined OR)"); ax.set_ylim(0, 1.08)
    ax.set_title(f"{year} {region} — turn-on vs TXbbcc floor")
    ax.legend(fontsize=8, loc="lower right"); ax.grid(alpha=0.3)
    rax.axhline(1.0, color="k", ls="--", lw=1); rax.axvline(450, color="tab:red", ls="--", lw=1.3)
    rax.set_ylabel("SF = data/MC"); rax.set_xlabel(r"Candidate-jet $p_T$ [GeV]")
    rax.set_ylim(0.5, 1.15); rax.grid(alpha=0.3)
    p = os.path.join(outdir, f"turnon_fine_byfloor_{year}_{region}{tag}.png")
    fig.savefig(p, dpi=180, bbox_inches="tight"); plt.close(fig); return p


def fig_byregion(year, tag, cdir, outdir, bins):
    ctr = 0.5 * (bins[1:] + bins[:-1]); xs = np.linspace(bins[0], 700, 400)
    fig, ax = plt.subplots(figsize=(8, 5))
    for reg, c in (("fail", "tab:blue"), ("pass_bb", "tab:green"), ("pass_cc", "tab:orange")):
        od = load(year, reg, tag, "data", cdir)
        if od is None: continue
        e, r, k, n = eff(od, bins)
        f = fit_turnon(ctr, e, r, n)
        _draw(ax, ctr, None, e, r, c, "o", reg.replace("_", "-"), f, xs)
    ax.axvline(450, color="tab:red", ls="--", lw=1.3, label="current cut")
    ax.set_xlabel(r"Candidate-jet $p_T$ [GeV]"); ax.set_ylabel("Data efficiency (combined OR)")
    ax.set_ylim(0, 1.08); ax.set_title(f"{year} — turn-on by analysis category (data)")
    ax.legend(fontsize=8, loc="lower right"); ax.grid(alpha=0.3)
    p = os.path.join(outdir, f"turnon_fine_byregion_{year}{tag}.png")
    fig.savefig(p, dpi=180, bbox_inches="tight"); plt.close(fig); return p


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", default="2024")
    ap.add_argument("--tag", default="_pt350")
    ap.add_argument("--regions", default="fail,pass_bb,pass_cc")
    ap.add_argument("--coffea-dir", default=None)
    ap.add_argument("--outdir", default=None)
    ap.add_argument("--pt-lo", type=float, default=350.0)
    ap.add_argument("--step", type=float, default=15.0)
    a = ap.parse_args()
    cdir = a.coffea_dir or f"sf_2d_{a.year}/output"
    outdir = a.outdir or f"figures_turnon_{a.year}"
    os.makedirs(outdir, exist_ok=True)
    bins = fine_bins(a.pt_lo, step=a.step)
    rows, made = [], []
    for reg in [r.strip() for r in a.regions.split(",") if r.strip()]:
        for fn in (fig_or, fig_legs):
            p = fn(a.year, reg, a.tag, cdir, outdir, bins, rows) if fn is fig_or \
                else fn(a.year, reg, a.tag, cdir, outdir, bins)
            if p: made.append(p)
        p = fig_byfloor(a.year, reg, a.tag, cdir, outdir, bins, rows)
        if p: made.append(p)
    p = fig_byregion(a.year, a.tag, cdir, outdir, bins)
    if p: made.append(p)
    for p in made: print(f"  -> {p}")
    if rows:
        cp = os.path.join(outdir, f"turnon_points_{a.year}{a.tag}.csv")
        with open(cp, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
        print(f"  -> {cp}")
        print(f"\n=== fitted turn-on points ({a.year}{a.tag}) ===")
        hdr = ("region", "view", "floor", "data 95%", "data 99%", "MC 95%", "MC 99%")
        print("{:>9} {:>8} {:>6} {:>9} {:>9} {:>8} {:>8}".format(*hdr))
        def _f(v):
            return "--" if v == "" or v is None else "{:.0f}".format(v)
        for r in rows:
            print("{:>9} {:>8} {:>6} {:>9} {:>9} {:>8} {:>8}".format(
                r["region"], r["view"], str(r["floor"]),
                _f(r["data_x95"]), _f(r["data_x99"]), _f(r["mc_x95"]), _f(r["mc_x99"])))


if __name__ == "__main__":
    main()
