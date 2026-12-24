"""Slide figure for the dijet tag-and-probe (HH4b QCD CR) trigger SF.

Top: SF = data / QCD per leading-jet pT slice, one column per region, for each
year available in figures_txbb_study/dijet_tp_<year>.csv. Bottom: alpha of the
control path vs the OR (1 = unbiased). Below ~450 GeV the tag jet itself fires
the OR, alpha drops and the SF there is not a trigger SF.

    python3 plot_dijet_tp.py --years 2024 --out <png>
"""
import argparse, csv, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

COL = dict(zip(["2022", "2022EE", "2023", "2023BPix", "2024"],
               ["#1f4e9c", "#5b8fd6", "#e8a33d", "#b0701c", "#d62728"]))
REG = [("fail", "fail"), ("pass_bb", "pass-bb"), ("pass_cc", "pass-cc")]
ap = argparse.ArgumentParser(); ap.add_argument("--years", default="2024"); ap.add_argument("--out", required=True)
a = ap.parse_args()
years = [y for y in a.years.split(",") if os.path.exists(f"figures_txbb_study/dijet_tp_{y}.csv")]
fig, axes = plt.subplots(2, 3, figsize=(13, 5.4), sharex=True,
                         gridspec_kw=dict(height_ratios=[1.6, 1], hspace=0.08, wspace=0.08))
for j, (r, rl) in enumerate(REG):
    ax, bx = axes[0][j], axes[1][j]
    for k, y in enumerate(years):
        rows = sorted((q for q in csv.DictReader(open(f"figures_txbb_study/dijet_tp_{y}.csv"))
                       if q["region"] == r and q["kind"] == "slice"), key=lambda q: float(q["lo"]))
        lo = np.array([float(q["lo"]) for q in rows]); hi = np.minimum([float(q["hi"]) for q in rows], 800)
        x = 0.5 * (lo + hi) + (k - (len(years) - 1) / 2) * 5
        ax.errorbar(x, [float(q["sf"]) for q in rows], yerr=[float(q["sf_err"]) for q in rows],
                    fmt="o-", ms=3.5, lw=1, color=COL[y], label=y)
        bx.plot(x, [float(q["alpha"]) for q in rows], "s-", ms=3.5, lw=1, color=COL[y])
    for z in (ax, bx):
        z.axvspan(300, 450, color="0.85", alpha=0.5, lw=0); z.grid(alpha=0.3)
    ax.axhline(1, color="k", ls="--", lw=0.8); ax.set_ylim(0.96, 1.06); ax.set_title(rl, fontsize=11)
    bx.axhline(1, color="k", ls="--", lw=0.8); bx.set_ylim(0.78, 1.02)
    bx.set_xlabel("leading-jet $p_T$ [GeV]  (last point: 700-1000)")
    if j:
        ax.tick_params(labelleft=False); bx.tick_params(labelleft=False)
axes[0][0].set_ylabel("SF = data / QCD\n(dijet tag-and-probe)")
axes[1][0].set_ylabel("$\\alpha$(control, OR)\nin QCD MC")
axes[0][0].legend(fontsize=8, loc="upper right", ncol=2)
axes[0][1].text(375, 1.05, "tag fires the OR:\nnot a trigger SF", ha="center", va="top", fontsize=8, color="0.3")
fig.savefig(a.out, dpi=170, bbox_inches="tight"); print(f"-> {a.out}")
