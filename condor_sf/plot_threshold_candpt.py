"""Figure for the candidate-pT threshold scan (threshold_candpt.py CSV).

Top: SF = data / QCD (QCD-enriched region) per candidate-pT slice, one line
per year, one column per region. Bottom: the SF's spread across TXbbcc bins
in the same slice. Dotted lines mark the 350 and 450 GeV thresholds.

    python3 plot_threshold_candpt.py --out <png>
"""
import argparse, csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

YEARS = ["2022", "2022EE", "2023", "2023BPix", "2024"]
COL = dict(zip(YEARS, ["#1f4e9c", "#5b8fd6", "#e8a33d", "#b0701c", "#d62728"]))
REG = [("fail", "fail"), ("pass_bb", "pass-bb"), ("pass_cc", "pass-cc")]

ap = argparse.ArgumentParser()
ap.add_argument("--csv", default="figures_txbb_study/threshold_candpt.csv")
ap.add_argument("--out", required=True)
a = ap.parse_args()
rows = [r for r in csv.DictReader(open(a.csv)) if r["kind"] == "slice"]
fig, axes = plt.subplots(2, 3, figsize=(13, 5.8), sharex=True,
                         gridspec_kw=dict(height_ratios=[1.6, 1], hspace=0.08, wspace=0.08))
for j, (r, rl) in enumerate(REG):
    ax, bx = axes[0][j], axes[1][j]
    for k, y in enumerate(YEARS):
        s = sorted((q for q in rows if q["year"] == y and q["region"] == r), key=lambda q: float(q["lo"]))
        if not s:
            continue
        lo = np.array([float(q["lo"]) for q in s]); hi = np.minimum([float(q["hi"]) for q in s], 700)
        x = 0.5 * (lo + hi) + (k - 2) * 5
        ax.errorbar(x, [float(q["sf"]) for q in s], yerr=[float(q["sf_err"]) for q in s],
                    fmt="o-", ms=3.5, lw=1, color=COL[y], label=y)
        bx.plot(x, [float(q["score_spread"]) for q in s], "s-", ms=3.5, lw=1, color=COL[y])
    for z in (ax, bx):
        z.axvline(350, color="gray", ls=":", lw=1); z.axvline(450, color="gray", ls=":", lw=1)
        z.grid(alpha=0.3)
    ax.axhspan(0.98, 1.02, color="#7fb77e", alpha=0.15, lw=0)
    ax.axhline(1, color="k", ls="--", lw=0.8); ax.set_ylim(0.82, 1.27); ax.set_title(rl, fontsize=11)
    bx.set_ylim(0, 0.35); bx.set_xlabel("candidate-jet $p_T$ [GeV]  (last point: 550-1000)")
    if j:
        ax.tick_params(labelleft=False); bx.tick_params(labelleft=False)
axes[0][0].set_ylabel("SF = data / QCD\n(QCD-enriched region)")
axes[1][0].set_ylabel("SF spread across\nTX$_{bbcc}$ bins")
axes[0][0].legend(fontsize=8, loc="upper right", ncol=2)
fig.savefig(a.out, dpi=170, bbox_inches="tight"); print(f"-> {a.out}")
