"""Fail-region trigger turn-on vs pT, and a TXbbcc lower-bound scan.

Two questions this answers:

  (1) What does the trigger turn-on actually look like in the fail region as a
      function of the candidate-jet pT?  The pT-threshold study (pt_threshold_scan.py)
      reports the *cumulative* efficiency for pT >= threshold; that smears the
      turn-on shape.  Here we report the *differential* efficiency per pT bin,
      which is the actual turn-on curve.

  (2) The fail region is defined by an upper bound only (TXbbcc < 0.82).  If we
      also impose a lower bound, does the 350-450 GeV window survive?  The worry
      is that the fail region is populated only by high-pT jets, which would make
      it useless as a place to measure the SF at a lowered pT threshold.

      Note the scan variable is the AN Eq. 4 combined score TXbbcc =
      (Xbb+Xcc)/(Xbb+Xcc+QCD) -- that is what defines the regions and what the
      processor stores per event.  Xbb alone is not stored separately.

Inputs are the LOW-BASELINE production (scale_factor_2d.py --baseline-pt-min 300),
so the curve extends below the nominal 450 GeV analysis cut:
    sf_2d_<Y>/output/sf_2d_<Y>_Inclusive_fail_ttbar_ptlow_{data,mc}.coffea

Usage:
    python3 fail_region_turnon.py --year 2024 --coffea-dir sf_2d_2024/output \
        --suffix _ptlow --outdir figures_fail_turnon_2024
"""
from __future__ import annotations
import argparse
import csv
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from coffea import util  # noqa: E402
import scale_factor_2d as sf  # noqa: E402
from plot_style import use_compact  # noqa: E402

use_compact()

VAR = "pt_vs_msd"
PT_BINS = np.array([300, 325, 350, 375, 400, 425, 450, 475, 500,
                    550, 600, 700, 850, 1000], float)
SCORE_MINS = [0.0, 0.40, 0.50, 0.60, 0.70, 0.75, 0.80]
WINDOW = (350.0, 450.0)   # the pT window we care about for a lowered threshold
NOMINAL = 450.0


# --------------------------------------------------------------- data access
def _base(out):
    b = out["Baseline"][VAR]
    return np.asarray(b["y"], float), np.asarray(b["score"], float)


def _pass(out, trigger):
    if trigger == "OR":
        n = out["Numerator"][VAR]
    else:
        if "PerTrigger" not in out or trigger not in out["PerTrigger"]:
            return np.array([]), np.array([])
        n = out["PerTrigger"][trigger][VAR]
    return np.asarray(n["pass_y"], float), np.asarray(n["pass_score"], float)


def eff_vs_pt(out, trigger, score_min, bins):
    """Differential efficiency per pT bin, with a TXbbcc floor applied."""
    b_pt, b_s = _base(out)
    p_pt, p_s = _pass(out, trigger)
    nb, _ = np.histogram(b_pt[b_s >= score_min], bins=bins)
    kp, _ = np.histogram(p_pt[p_s >= score_min], bins=bins) if len(p_pt) else (
        np.zeros(len(bins) - 1, int), None)
    eff, err = sf.binomial_eff_err(kp.astype(float), nb.astype(float))
    return eff, err, kp, nb


def counts_in_window(out, trigger, score_min, lo, hi):
    b_pt, b_s = _base(out)
    p_pt, p_s = _pass(out, trigger)
    n = int(np.sum((b_s >= score_min) & (b_pt >= lo) & (b_pt < hi)))
    k = int(np.sum((p_s >= score_min) & (p_pt >= lo) & (p_pt < hi))) if len(p_pt) else 0
    return k, n


# ------------------------------------------------------------------- plots
def plot_turnon(out_d, out_m, tag, outdir, score_min=0.0):
    eff_d, err_d, kd, nd = eff_vs_pt(out_d, "OR", score_min, PT_BINS)
    eff_m, err_m, km, nm = eff_vs_pt(out_m, "OR", score_min, PT_BINS)
    s, se = sf.sf_err_from_counts(kd.astype(float), nd.astype(float),
                                  km.astype(float), nm.astype(float))
    ctr = 0.5 * (PT_BINS[1:] + PT_BINS[:-1])
    xe = 0.5 * np.diff(PT_BINS)

    fig, (ax, rax) = plt.subplots(2, 1, figsize=(8, 6.5), sharex=True,
                                  gridspec_kw=dict(height_ratios=[3, 1], hspace=0.08))
    ax.errorbar(ctr, eff_d, yerr=err_d, xerr=xe, fmt="o", color="k", label="Data", zorder=3)
    ax.errorbar(ctr, eff_m, yerr=err_m, xerr=xe, fmt="s", color="tab:blue",
                alpha=0.8, label="MC (\\ttbar)".replace("\\ttbar", r"$t\bar{t}$"))
    ax.axvline(NOMINAL, color="k", ls="--", lw=1.1)
    ax.axvspan(WINDOW[0], WINDOW[1], color="tab:orange", alpha=0.12,
               label=f"{WINDOW[0]:.0f}-{WINDOW[1]:.0f} GeV window")
    ax.set_ylabel("Trigger OR efficiency")
    ttl = f"{tag} fail region — turn-on vs $p_T$"
    if score_min > 0:
        ttl += f"  (TXbbcc $\\geq$ {score_min:.2f})"
    ax.set_title(ttl)
    ax.legend(loc="lower right")
    ax.grid(alpha=0.3)
    ax.set_ylim(0, 1.05)

    rax.axhline(1.0, color="k", ls="--", lw=1)
    rax.errorbar(ctr, s, yerr=se, xerr=xe, fmt="^", color="tab:red")
    rax.axvline(NOMINAL, color="k", ls="--", lw=1.1)
    rax.axvspan(WINDOW[0], WINDOW[1], color="tab:orange", alpha=0.12)
    rax.set_ylabel("SF = data/MC")
    rax.set_xlabel(r"Candidate-jet $p_T$ [GeV]")
    rax.set_ylim(0.5, 1.25)
    rax.grid(alpha=0.3)
    p = os.path.join(outdir, f"turnon_{tag}_fail_OR.png")
    fig.savefig(p, dpi=180, bbox_inches="tight")
    plt.close(fig)
    return p


def plot_legs(out_d, tag, outdir, triggers, score_min=0.0):
    ctr = 0.5 * (PT_BINS[1:] + PT_BINS[:-1])
    fig, ax = plt.subplots(figsize=(8, 5))
    e, _, _, _ = eff_vs_pt(out_d, "OR", score_min, PT_BINS)
    ax.plot(ctr, e, "o-", color="tab:blue", lw=2.2, label="Combined (OR)", zorder=3)
    for t in triggers:
        e, _, _, _ = eff_vs_pt(out_d, t, score_min, PT_BINS)
        if np.all(~np.isfinite(e)) or np.nansum(e) == 0:
            continue
        ax.plot(ctr, e, "o-", lw=1.2, alpha=0.8, label=t.replace("HLT_", "")[:38])
    ax.axvline(NOMINAL, color="k", ls="--", lw=1.1)
    ax.axvspan(WINDOW[0], WINDOW[1], color="tab:orange", alpha=0.12)
    ax.set_xlabel(r"Candidate-jet $p_T$ [GeV]")
    ax.set_ylabel("Data efficiency")
    ax.set_title(f"{tag} fail region — per-leg turn-on vs $p_T$")
    ax.legend(fontsize=7, loc="upper left")
    ax.grid(alpha=0.3)
    ax.set_ylim(0, 1.05)
    p = os.path.join(outdir, f"turnon_{tag}_fail_legs.png")
    fig.savefig(p, dpi=180, bbox_inches="tight")
    plt.close(fig)
    return p


def plot_score_scan(out_d, out_m, tag, outdir):
    """Does a TXbbcc floor drain the 350-450 GeV window out of the fail region?"""
    b_pt, b_s = _base(out_d)
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.2))

    # (a) pT spectrum, shape-normalised, for a few floors
    ax = axes[0]
    for smin in (0.0, 0.50, 0.70, 0.80):
        v = b_pt[b_s >= smin]
        if len(v) < 20:
            continue
        h, _ = np.histogram(v, bins=PT_BINS)
        # density, not raw fraction: the bins are unequal width, so a plain
        # fraction-per-bin makes the wide high-pT bins look artificially full.
        dens = h / h.sum() / np.diff(PT_BINS)
        ax.step(PT_BINS, np.append(dens, dens[-1]), where="post",
                label=f"$\\geq${smin:.2f}  (N={len(v)})")
    ax.axvspan(*WINDOW, color="tab:orange", alpha=0.12)
    ax.set_xlabel(r"Candidate-jet $p_T$ [GeV]")
    ax.set_ylabel("Fraction of fail region / GeV")
    ax.set_yscale("log")
    ax.set_title("Shape of the fail-region $p_T$ spectrum")
    ax.legend(title="TXbbcc floor", fontsize=8)
    ax.grid(alpha=0.3)

    # (b) population of the 350-450 window vs the floor
    ax = axes[1]
    fr, nw, nt = [], [], []
    for smin in SCORE_MINS:
        m = b_s >= smin
        w = m & (b_pt >= WINDOW[0]) & (b_pt < WINDOW[1])
        nt.append(int(m.sum()))
        nw.append(int(w.sum()))
        fr.append(100.0 * w.sum() / max(m.sum(), 1))
    ax.plot(SCORE_MINS, fr, "o-", color="tab:red")
    ax.set_xlabel("TXbbcc lower bound")
    ax.set_ylabel(f"% of fail region in {WINDOW[0]:.0f}-{WINDOW[1]:.0f} GeV")
    ax.set_title("Window fraction is flat in the floor")
    ax.set_ylim(0, max(60, max(fr) * 1.3))
    ax.grid(alpha=0.3)

    # (c) absolute statistics available in the window
    ax = axes[2]
    ax.plot(SCORE_MINS, nt, "s-", color="k", label="fail region, all $p_T$")
    ax.plot(SCORE_MINS, nw, "o-", color="tab:orange",
            label=f"fail region, {WINDOW[0]:.0f}-{WINDOW[1]:.0f}")
    ax.set_yscale("log")
    ax.set_xlabel("TXbbcc lower bound")
    ax.set_ylabel("Data events")
    ax.set_title("Statistics, not kinematics, is the limit")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3, which="both")

    fig.suptitle(f"{tag} — fail region under a TXbbcc lower bound", y=1.02)
    p = os.path.join(outdir, f"failpop_{tag}_scorescan.png")
    fig.savefig(p, dpi=180, bbox_inches="tight")
    plt.close(fig)
    return p


def plot_turnon_by_score(out_d, tag, outdir):
    """Turn-on shape vs the TXbbcc floor -- the PNetBB leg is score-dependent."""
    ctr = 0.5 * (PT_BINS[1:] + PT_BINS[:-1])
    fig, ax = plt.subplots(figsize=(8, 5))
    for smin in (0.0, 0.50, 0.70, 0.80):
        e, r, _, nb = eff_vs_pt(out_d, "OR", smin, PT_BINS)
        if nb.sum() < 50:
            continue
        ax.errorbar(ctr, e, yerr=r, fmt="o-", lw=1.4,
                    label=f"TXbbcc $\\geq$ {smin:.2f}")
    ax.axvline(NOMINAL, color="k", ls="--", lw=1.1)
    ax.axvspan(*WINDOW, color="tab:orange", alpha=0.12)
    ax.set_xlabel(r"Candidate-jet $p_T$ [GeV]")
    ax.set_ylabel("Data efficiency (combined OR)")
    ax.set_title(f"{tag} fail region — turn-on vs TXbbcc floor")
    ax.legend(fontsize=8, loc="lower right")
    ax.grid(alpha=0.3)
    ax.set_ylim(0, 1.05)
    p = os.path.join(outdir, f"turnon_{tag}_fail_by_scoremin.png")
    fig.savefig(p, dpi=180, bbox_inches="tight")
    plt.close(fig)
    return p


# -------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", required=True)
    ap.add_argument("--mc-sample", default="ttbar")
    ap.add_argument("--coffea-dir", required=True)
    ap.add_argument("--suffix", default="_ptlow")
    ap.add_argument("--outdir", default="figures_fail_turnon")
    args = ap.parse_args()

    pre = f"sf_2d_{args.year}_Inclusive_fail_{args.mc_sample}{args.suffix}_"
    f_d = os.path.join(args.coffea_dir, pre + "data.coffea")
    f_m = os.path.join(args.coffea_dir, pre + "mc.coffea")
    if not (os.path.exists(f_d) and os.path.exists(f_m)):
        sys.exit(f"missing coffea:\n  {f_d}\n  {f_m}")
    out_d, out_m = util.load(f_d), util.load(f_m)
    os.makedirs(args.outdir, exist_ok=True)
    tag = f"{args.year}_{args.mc_sample}"
    triggers = sf.trigger_dict_periods[args.year]

    # ---- turn-on table (no floor) ----
    eff_d, err_d, kd, nd = eff_vs_pt(out_d, "OR", 0.0, PT_BINS)
    eff_m, err_m, km, nm = eff_vs_pt(out_m, "OR", 0.0, PT_BINS)
    s, se = sf.sf_err_from_counts(kd.astype(float), nd.astype(float),
                                  km.astype(float), nm.astype(float))
    print(f"\n=== {tag} fail region: DIFFERENTIAL turn-on (no TXbbcc floor) ===")
    print(f"{'pT bin':>13} {'N data':>8} {'eff data':>10} {'eff MC':>9} {'SF':>9} {'+-':>7}")
    for i in range(len(PT_BINS) - 1):
        print(f"{PT_BINS[i]:>5.0f}-{PT_BINS[i+1]:<7.0f} {nd[i]:>8d} "
              f"{eff_d[i]:>10.4f} {eff_m[i]:>9.4f} {s[i]:>9.4f} {se[i]:>7.4f}")

    # ---- TXbbcc lower-bound scan, focused on the 350-450 window ----
    rows = []
    print(f"\n=== {tag} fail region: TXbbcc lower-bound scan ===")
    print(f"{'floor':>6} {'N fail':>8} {'N 350-450':>10} {'frac':>7} "
          f"{'effD':>8} {'effM':>8} {'SF(350-450)':>12} {'+-':>7}")
    for smin in SCORE_MINS:
        b_pt, b_s = _base(out_d)
        m_pt, m_s = _base(out_m)
        n_all = int(np.sum(b_s >= smin))
        kd_w, nd_w = counts_in_window(out_d, "OR", smin, *WINDOW)
        km_w, nm_w = counts_in_window(out_m, "OR", smin, *WINDOW)
        sw, sew = sf.sf_err_from_counts(np.array([kd_w], float), np.array([nd_w], float),
                                        np.array([km_w], float), np.array([nm_w], float))
        ed = kd_w / nd_w if nd_w else np.nan
        em = km_w / nm_w if nm_w else np.nan
        frac = 100.0 * nd_w / max(n_all, 1)
        rows.append(dict(score_min=smin, n_fail_data=n_all, n_window_data=nd_w,
                         frac_window_pct=frac, k_window_data=kd_w,
                         n_window_mc=nm_w, k_window_mc=km_w,
                         eff_data=ed, eff_mc=em,
                         sf=float(sw[0]), sf_err=float(sew[0])))
        print(f"{smin:>6.2f} {n_all:>8d} {nd_w:>10d} {frac:>6.1f}% "
              f"{ed:>8.4f} {em:>8.4f} {sw[0]:>12.4f} {sew[0]:>7.4f}")

    csv_p = os.path.join(args.outdir, f"failscan_{tag}.csv")
    with open(csv_p, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    ps = [plot_turnon(out_d, out_m, tag, args.outdir),
          plot_legs(out_d, tag, args.outdir, triggers),
          plot_score_scan(out_d, out_m, tag, args.outdir),
          plot_turnon_by_score(out_d, tag, args.outdir)]
    print(f"\nCSV  -> {csv_p}")
    for p in ps:
        print(f"Plot -> {p}")


if __name__ == "__main__":
    main()
