"""Signal in the add-on 350-450 GeV category, both category schemes, from
threshold_report.py's threshold_signal.csv (candidate pT slices, per year / sample).

Per (scheme, category, sample), 5-year mean and range over years:
  ratio_trig  triggered signal in 350-450 / triggered signal of the >= 450 analysis
  ratio_base  the same before the trigger (what a 100%-efficient trigger would give)
  eff_350_400, eff_400_450, eff_ge450   signal MC trigger efficiency
ggF / VBF yields are raw counts, VH xsec-weighted: only ratios within a sample are
meaningful, so nothing is summed across samples.

Outputs: <outdir>/lowbin_signal_summary.csv, lowbin_signal_yield.png
Usage: python3 lowbin_signal_summary.py --csv figures_threshold_v14_oct22/threshold_signal.csv --outdir figures_lowbin_v14_oct22
"""
import argparse, csv, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

YEARS = ["2022", "2022EE", "2023", "2023BPix", "2024"]
SCHEMES = {"tagger": ["fail", "pass_bb", "pass_cc"], "txbb": ["txbb_lt04", "txbb_04to06", "txbb_ge06"]}
LABEL = {"fail": "fail", "pass_bb": "pass-bb", "pass_cc": "pass-cc", "txbb_lt04": "TXbb < 0.4",
         "txbb_04to06": "0.4 ≤ TXbb < 0.6", "txbb_ge06": "TXbb ≥ 0.6"}
SAMPLES = ["ggF", "VBF", "VH"]
COLOR = {"ggF": "#2a78d6", "VBF": "#eb6834", "VH": "#1baf7a"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", required=True)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    R = list(csv.DictReader(open(a.csv)))

    def y(scheme, yr, s, c, lo, hi, kind, key):
        return sum(float(r[key]) for r in R if r["scheme"] == scheme and r["year"] == yr and r["sample"] == s
                   and r["cat"] == c and float(r["lo"]) == lo and float(r["hi"]) == hi and r["kind"] == kind)

    rows = []
    for scheme, cats in SCHEMES.items():
        for c in cats:
            for s in SAMPLES:
                per = []
                for yr in YEARS:
                    t_bin = y(scheme, yr, s, c, 350, 400, "slice", "y_trig") + y(scheme, yr, s, c, 400, 450, "slice", "y_trig")
                    b_bin = y(scheme, yr, s, c, 350, 400, "slice", "y_base") + y(scheme, yr, s, c, 400, 450, "slice", "y_base")
                    hi_rows = [r for r in R if r["scheme"] == scheme and r["year"] == yr and r["sample"] == s
                               and r["cat"] == c and r["kind"] == "cumulative" and float(r["lo"]) == 450]
                    if not hi_rows:
                        continue
                    t_hi, b_hi = float(hi_rows[0]["y_trig"]), float(hi_rows[0]["y_base"])
                    e1 = [float(r["eff"]) for r in R if r["scheme"] == scheme and r["year"] == yr and r["sample"] == s
                          and r["cat"] == c and r["kind"] == "slice" and float(r["lo"]) == 350]
                    e2 = [float(r["eff"]) for r in R if r["scheme"] == scheme and r["year"] == yr and r["sample"] == s
                          and r["cat"] == c and r["kind"] == "slice" and float(r["lo"]) == 400]
                    per.append(dict(rt=t_bin / t_hi, rb=b_bin / b_hi, e1=e1[0], e2=e2[0], e3=t_hi / b_hi,
                                    eb=t_bin / b_bin))
                if not per:
                    continue
                agg = {k: (np.mean([p[k] for p in per]), min(p[k] for p in per), max(p[k] for p in per)) for k in per[0]}
                rows.append(dict(scheme=scheme, cat=c, sample=s,
                                 ratio_trig=agg["rt"][0], ratio_trig_min=agg["rt"][1], ratio_trig_max=agg["rt"][2],
                                 ratio_base=agg["rb"][0], eff_bin=agg["eb"][0], eff_bin_min=agg["eb"][1],
                                 eff_bin_max=agg["eb"][2], eff_350_400=agg["e1"][0], eff_400_450=agg["e2"][0],
                                 eff_ge450=agg["e3"][0]))
    os.makedirs(a.outdir, exist_ok=True)
    with open(os.path.join(a.outdir, "lowbin_signal_summary.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    for r in rows:
        print(f"{LABEL[r['cat']]:18s} {r['sample']:4s} trig ratio {r['ratio_trig']:.2f} "
              f"[{r['ratio_trig_min']:.2f}-{r['ratio_trig_max']:.2f}]  base ratio {r['ratio_base']:.2f}  "
              f"eff 350-400 {r['eff_350_400']:.3f}  400-450 {r['eff_400_450']:.3f}  bin {r['eff_bin']:.3f} "
              f"[{r['eff_bin_min']:.3f}-{r['eff_bin_max']:.3f}]  >=450 {r['eff_ge450']:.3f}")

    plt.rcParams.update({"font.size": 10, "axes.titleweight": "bold"})
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.3), sharey=True)
    axs[0].set_ylim(0, 3.0)
    for j, (scheme, cats) in enumerate(SCHEMES.items()):
        ax = axs[j]
        for i, c in enumerate(cats):
            for k, s in enumerate(SAMPLES):
                r = next((r for r in rows if r["cat"] == c and r["sample"] == s), None)
                if r is None:
                    continue
                x = i + (k - 1) * 0.26
                ax.bar(x, r["ratio_base"], width=0.24, color="none", edgecolor=COLOR[s], linewidth=1.2,
                       hatch="///", label="before trigger" if (j == 0 and i == 0 and k == 0) else None)
                ax.bar(x, r["ratio_trig"], width=0.24, color=COLOR[s], label=s if (j == 0 and i == 0) else None)
                ax.errorbar(x, r["ratio_trig"], yerr=[[r["ratio_trig"] - r["ratio_trig_min"]],
                                                      [r["ratio_trig_max"] - r["ratio_trig"]]],
                            fmt="none", ecolor="#333", elinewidth=1, capsize=2)
                ax.text(x, max(r["ratio_trig_max"], r["ratio_base"]) + 0.04, f"{r['ratio_trig']:.2f}",
                        ha="center", va="bottom", fontsize=8)
        ax.axhline(1, color="#888", lw=0.8, ls="--")
        ax.set_xticks(range(3)); ax.set_xticklabels([LABEL[c] for c in cats])
        ax.set_title("fail / pass-bb / pass-cc" if scheme == "tagger" else "TXbb categories")
        ax.spines[["top", "right"]].set_visible(False); ax.grid(axis="y", alpha=0.25)
    axs[0].set_ylabel("signal in 350–450 / signal at ≥ 450\n(filled: triggered; hatched: before trigger)")
    fig.legend(*axs[0].get_legend_handles_labels(), loc="upper center", ncol=4, fontsize=9, frameon=False)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(os.path.join(a.outdir, "lowbin_signal_yield.png"), dpi=150)
    print("->", a.outdir)


if __name__ == "__main__":
    main()
