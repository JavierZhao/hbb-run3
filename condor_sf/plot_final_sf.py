"""Final trigger SFs for the Nov 4 talk: QCD mu-enriched nominal (total uncertainty) vs
tight ttbar, per year and category, >= 450 (an_trig_sf_annom.csv) and the proposed
350-450 category (lowbin_an_table_350_450.csv). Usage: python3 plot_final_sf.py --out <png>"""
import argparse, csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

YEARS = ["2022", "2022EE", "2023", "2023BPix", "2024"]
NOM, ALT = "#eb6834", "#184f95"


def panel(ax, rows, cats, title, ylim):
    for j, (c, lab) in enumerate(cats):
        for i, y in enumerate(YEARS):
            r = next(r for r in rows if r["year"] == y and r["category"] == c)
            x = j * (len(YEARS) + 1.2) + i
            ax.errorbar(x - 0.14, float(r["sf"]), yerr=float(r["total"]), fmt="o", ms=6, color=NOM, elinewidth=2,
                        capsize=0, label="QCD μ-enriched (nominal), total unc." if (i, j) == (0, 0) else None)
            ax.errorbar(x + 0.14, float(r["sf_ttbar_tight"]), yerr=float(r["stat_ttbar_tight"]), fmt="D", ms=5,
                        color=ALT, elinewidth=1.2, capsize=0, label="tight tt̄ (alternative), stat." if (i, j) == (0, 0) else None)
        mid = j * (len(YEARS) + 1.2) + (len(YEARS) - 1) / 2
        ax.text(mid, ylim[1] - 0.012 * (ylim[1] - ylim[0]) * 3, lab, ha="center", va="top", fontsize=11, weight="bold", color="#222")
    ticks = [j * (len(YEARS) + 1.2) + i for j in range(len(cats)) for i in range(len(YEARS))]
    ax.set_xticks(ticks); ax.set_xticklabels(YEARS * len(cats), rotation=60, fontsize=8.5, color="#444")
    ax.axhline(1, color="#999", lw=0.8, ls="--"); ax.set_ylim(*ylim); ax.set_title(title, fontsize=12, loc="left")
    ax.spines[["top", "right"]].set_visible(False); ax.grid(axis="y", alpha=0.25); ax.tick_params(axis="y", labelsize=9, colors="#444")


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--out", required=True)
    ap.add_argument("--scheme", choices=["tagger", "txbb"], default="tagger"); a = ap.parse_args()
    if a.scheme == "txbb":  # an_tables_annom.py --scheme txbb, lowbin_an_table.py --scheme txbb
        hi = list(csv.DictReader(open("an_trig_sf_txbb.csv")))
        lo = list(csv.DictReader(open("lowbin_an_table_txbb_350_450.csv")))
        tx = [("txbb_lt04", "$T_{Xbb}$ < 0.4"), ("txbb_04to06", "0.4–0.6"), ("txbb_ge06", "≥ 0.6")]
        cats_hi, cats_lo, t_hi = tx, tx[1:], "450 ≤ $p_\\mathrm{T}$ < 1200 GeV, bins of $T_{Xbb}$"
    else:
        hi = list(csv.DictReader(open("an_trig_sf_annom.csv")))
        lo = list(csv.DictReader(open("lowbin_an_table_350_450.csv")))
        cats_hi = [("fail", "fail"), ("pass_bb", "pass-bb"), ("pass_cc", "pass-cc")]
        cats_lo, t_hi = [("fail_ge04", "fail (≥ 0.4)"), ("pass_bb", "pass-bb"), ("pass_cc", "pass-cc")], "AN categories, 450 ≤ $p_\\mathrm{T}$ < 1200 GeV"
    fig, axs = plt.subplots(1, 2, figsize=(14, 4.6), gridspec_kw=dict(width_ratios=[len(cats_hi), len(cats_lo)]))
    panel(axs[0], hi, cats_hi, t_hi, (0.92, 1.06))
    panel(axs[1], lo, cats_lo, "proposed 350 ≤ $p_\\mathrm{T}$ < 450 GeV", (0.80, 1.25))
    axs[0].set_ylabel("trigger SF (data / MC)", fontsize=10, color="#444")
    fig.legend(*axs[0].get_legend_handles_labels(), loc="upper center", ncol=2, frameon=False, fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.92)); fig.savefig(a.out, dpi=150)


if __name__ == "__main__":
    main()
