"""Systematic study: how does the trigger SF depend on the candidate-jet pT threshold?

The analysis currently requires the probe (Higgs-candidate) AK8 jet to have
pT > 450 GeV, chosen to sit in the plateau of every leg of the trigger OR.
Lowering that threshold would increase signal acceptance, but risks biasing the
SF because the trigger turn-on is steep below the plateau and data/MC model the
turn-on differently.

This scans the threshold using coffea outputs produced with a LOWER baseline
(scale_factor_2d.py --baseline-pt-min 300). Because the per-trigger efficiency
window is applied to the raw per-event arrays (not the 2D binning), a single
production run yields the SF at every threshold >= the baseline floor.

For each threshold we report, per trigger leg and for the combined OR:
    eff_data, eff_mc, SF = eff_data/eff_mc, with binomial stat errors

Outputs:
    - CSV: SF vs threshold, per trigger
    - plots: SF vs threshold (combined OR + per leg), efficiency vs threshold

Usage:
    python3 pt_threshold_scan.py --year 2024 --region fail --mc-sample ttbar \
        --coffea-dir sf_2d_2024/output --outdir figures_pt_scan
"""
from __future__ import annotations
import argparse
import csv
import json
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

use_compact()  # scale_factor_2d applies hep.style.ROOT at import — too big for these panels

VAR = "pt_vs_msd"
DEFAULT_THRESHOLDS = [300, 325, 350, 375, 400, 425, 450, 475, 500, 550]


def _eff(out, trigger, pt_min, pt_max, msd_min, msd_max):
    """(eff, err, k_pass, n_base) in the given kinematic window."""
    bx = np.asarray(out["Baseline"][VAR]["x"], float)
    by = np.asarray(out["Baseline"][VAR]["y"], float)
    nb = int(np.sum((by >= pt_min) & (by < pt_max) & (bx >= msd_min) & (bx < msd_max)))
    if trigger == "OR":
        px = np.asarray(out["Numerator"][VAR]["pass_x"], float)
        py = np.asarray(out["Numerator"][VAR]["pass_y"], float)
    else:
        if "PerTrigger" not in out or trigger not in out["PerTrigger"]:
            return 0.0, 0.0, 0, nb
        px = np.asarray(out["PerTrigger"][trigger][VAR]["pass_x"], float)
        py = np.asarray(out["PerTrigger"][trigger][VAR]["pass_y"], float)
    kp = int(np.sum((py >= pt_min) & (py < pt_max) & (px >= msd_min) & (px < msd_max)))
    e, r = sf.binomial_eff_err(np.array([kp]), np.array([nb]))
    return (float(e[0]) if np.isfinite(e[0]) else 0.0,
            float(r[0]) if np.isfinite(r[0]) else 0.0, kp, nb)


def scan(out_d, out_m, triggers, thresholds, pt_max, msd_min, msd_max):
    rows = []
    for thr in thresholds:
        for trig in list(triggers) + ["OR"]:
            ed, rd, kd, nd = _eff(out_d, trig, thr, pt_max, msd_min, msd_max)
            em, rm, km, nm = _eff(out_m, trig, thr, pt_max, msd_min, msd_max)
            s, se = sf.sf_err_from_counts(np.array([kd]), np.array([nd]),
                                          np.array([km]), np.array([nm]))
            rows.append(dict(
                threshold=thr,
                trigger="Combined (OR)" if trig == "OR" else trig.replace("HLT_", ""),
                eff_data=ed, err_data=rd, n_data=nd, k_data=kd,
                eff_mc=em, err_mc=rm, n_mc=nm, k_mc=km,
                sf=float(s[0]) if np.isfinite(s[0]) else float("nan"),
                sf_err=float(se[0]) if np.isfinite(se[0]) else float("nan"),
            ))
    return rows


def plot_scan(rows, tag, outdir, nominal=450):
    os.makedirs(outdir, exist_ok=True)
    trigs = sorted({r["trigger"] for r in rows}, key=lambda t: (t != "Combined (OR)", t))

    # --- SF vs threshold, combined OR (headline) ---
    orr = [r for r in rows if r["trigger"] == "Combined (OR)"]
    thr = np.array([r["threshold"] for r in orr], float)
    s = np.array([r["sf"] for r in orr], float)
    se = np.array([r["sf_err"] for r in orr], float)

    fig, (ax, bx) = plt.subplots(2, 1, figsize=(8, 7), sharex=True,
                                 gridspec_kw=dict(height_ratios=[2, 1], hspace=0.08))
    ax.errorbar(thr, s, yerr=se, fmt="o-", color="tab:red", label="Combined OR")
    ax.axvline(nominal, color="k", ls="--", lw=1.2, label=f"nominal cut ({nominal} GeV)")
    # reference band: SF at the nominal threshold
    ref = next((r["sf"] for r in orr if r["threshold"] == nominal), np.nan)
    if np.isfinite(ref):
        ax.axhline(ref, color="grey", ls=":", lw=1)
        ax.fill_between([thr.min(), thr.max()], ref - 0.01, ref + 0.01,
                        color="grey", alpha=0.15, label=r"$\pm$1% of nominal")
    ax.set_ylabel("Scale factor")
    ax.set_title(f"{tag} — SF vs candidate-jet $p_T$ threshold", fontsize=11)
    ax.legend(fontsize=9)
    ax.grid(alpha=0.3)

    ed = np.array([r["eff_data"] for r in orr], float)
    em = np.array([r["eff_mc"] for r in orr], float)
    bx.plot(thr, ed, "o-", color="k", label="Data eff")
    bx.plot(thr, em, "s-", color="tab:blue", label="MC eff")
    bx.axvline(nominal, color="k", ls="--", lw=1.2)
    bx.set_xlabel(r"Candidate-jet $p_T$ threshold [GeV]")
    bx.set_ylabel("Efficiency")
    bx.legend(fontsize=9)
    bx.grid(alpha=0.3)
    p1 = os.path.join(outdir, f"ptscan_sf_{tag}.png")
    fig.savefig(p1, dpi=180, bbox_inches="tight")
    plt.close(fig)

    # --- per-leg efficiency vs threshold ---
    fig, ax = plt.subplots(figsize=(8, 5.5))
    for t in trigs:
        rr = [r for r in rows if r["trigger"] == t]
        x = np.array([r["threshold"] for r in rr], float)
        y = np.array([r["eff_data"] for r in rr], float)
        ax.plot(x, y, "o-", lw=2 if t == "Combined (OR)" else 1.2,
                label=t[:38], alpha=1.0 if t == "Combined (OR)" else 0.75)
    ax.axvline(nominal, color="k", ls="--", lw=1.2)
    ax.set_xlabel(r"Candidate-jet $p_T$ threshold [GeV]")
    ax.set_ylabel("Data efficiency")
    ax.set_title(f"{tag} — per-leg data efficiency vs threshold", fontsize=11)
    ax.legend(fontsize=7, loc="lower right")
    ax.grid(alpha=0.3)
    p2 = os.path.join(outdir, f"ptscan_legs_{tag}.png")
    fig.savefig(p2, dpi=180, bbox_inches="tight")
    plt.close(fig)
    return p1, p2, ref


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", required=True)
    ap.add_argument("--region", default="fail")
    ap.add_argument("--mc-sample", default="ttbar")
    ap.add_argument("--coffea-dir", required=True)
    ap.add_argument("--outdir", default="figures_pt_scan")
    ap.add_argument("--suffix", default="", help="coffea filename suffix, e.g. _ptlow")
    ap.add_argument("--thresholds", default=",".join(str(t) for t in DEFAULT_THRESHOLDS))
    ap.add_argument("--nominal", type=float, default=450.0)
    args = ap.parse_args()

    thresholds = [float(t) for t in args.thresholds.split(",")]
    pre = f"sf_2d_{args.year}_Inclusive_{args.region}_{args.mc_sample}{args.suffix}_"
    f_d = os.path.join(args.coffea_dir, pre + "data.coffea")
    f_m = os.path.join(args.coffea_dir, pre + "mc.coffea")
    if not (os.path.exists(f_d) and os.path.exists(f_m)):
        sys.exit(f"missing coffea:\n  {f_d}\n  {f_m}")

    out_d, out_m = util.load(f_d), util.load(f_m)
    triggers = sf.trigger_dict_periods[args.year]
    rows = scan(out_d, out_m, triggers, thresholds,
                sf.PT_MAX_AN, sf.MSD_MIN_AN, sf.MSD_MAX_AN)

    tag = f"{args.year}_{args.region}_{args.mc_sample}"
    os.makedirs(args.outdir, exist_ok=True)
    csv_p = os.path.join(args.outdir, f"ptscan_{tag}.csv")
    with open(csv_p, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    p1, p2, ref = plot_scan(rows, tag, args.outdir, nominal=args.nominal)

    # Console summary: combined-OR SF vs threshold + deviation from nominal
    print(f"\n=== {tag}: combined-OR SF vs pT threshold "
          f"(nominal {args.nominal:.0f} GeV) ===")
    print(f"{'thr':>6} {'n_data':>8} {'eff_data':>9} {'eff_mc':>8} {'SF':>8} {'+-':>7} {'dSF/nom':>9}")
    for r in [x for x in rows if x["trigger"] == "Combined (OR)"]:
        d = (r["sf"] - ref) if np.isfinite(ref) else float("nan")
        print(f"{r['threshold']:>6.0f} {r['n_data']:>8d} {r['eff_data']:>9.4f} "
              f"{r['eff_mc']:>8.4f} {r['sf']:>8.4f} {r['sf_err']:>7.4f} {d:>+9.4f}")
    print(f"\nCSV  -> {csv_p}\nPlots-> {p1}\n        {p2}")


if __name__ == "__main__":
    main()
