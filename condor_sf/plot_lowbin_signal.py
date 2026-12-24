"""Signal MC trigger efficiency per candidate-pT slice, both category schemes,
for the 350-450 GeV add-on category (from threshold_report.py's signal CSV).

Usage: python3 plot_lowbin_signal.py --csv figures_threshold_v14/threshold_signal.csv --out <png>
"""
import argparse, csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

YEARS = ["2022", "2022EE", "2023", "2023BPix", "2024"]
CATS = [["fail", "pass_bb", "pass_cc"], ["txbb_lt04", "txbb_04to06", "txbb_ge06"]]
LABEL = {"fail": "fail", "pass_bb": "pass-bb", "pass_cc": "pass-cc", "txbb_lt04": "TXbb < 0.4",
         "txbb_04to06": "0.4 ≤ TXbb < 0.6", "txbb_ge06": "TXbb ≥ 0.6"}
COLOR = {"ggF": "#2a78d6", "VBF": "#eb6834", "VH": "#1baf7a"}


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--csv", required=True); ap.add_argument("--out", required=True)
    a = ap.parse_args()
    S = [r for r in csv.DictReader(open(a.csv)) if r["kind"] == "slice"]
    fig, axs = plt.subplots(2, 3, figsize=(13, 6.6), sharey=True)
    for i, row in enumerate(CATS):
        for j, c in enumerate(row):
            ax = axs[i][j]
            ax.axvspan(350, 450, color="#e8e8e8", zorder=0)
            for s, col in COLOR.items():
                for k, y in enumerate(YEARS):
                    p = sorted((r for r in S if r["year"] == y and r["cat"] == c and r["sample"] == s),
                               key=lambda r: int(r["lo"]))
                    xc = [0.5 * (int(r["lo"]) + min(int(r["hi"]), 650)) for r in p]
                    ax.plot(xc, [float(r["eff"]) for r in p], color=col, marker="o", ms=3, lw=1.2,
                            alpha=0.35 + 0.13 * k, label=s if (k == len(YEARS) - 1 and i == 0 and j == 0) else None)
            ax.set_title(LABEL[c], fontsize=11); ax.set_ylim(0.4, 1.02); ax.grid(alpha=0.25)
            if i == 1:
                ax.set_xlabel("candidate-jet $p_T$ slice [GeV] (last: ≥550)")
            if j == 0:
                ax.set_ylabel("signal MC trigger efficiency")
            ax.text(400, 0.43, "new bin", ha="center", fontsize=8, color="#555")
    axs[0][0].legend(fontsize=9, loc="lower right", title="darker = later year", title_fontsize=8)
    fig.tight_layout(); fig.savefig(a.out, dpi=140); print("->", a.out)


if __name__ == "__main__":
    main()
