"""Composition figures for the SF control regions (from summarize_composition.py CSVs).

    python3 make_cr_composition_fig.py --out <png>
Left: nominal vs QCD-enriched (anti-isolated muon) region, MC stacked by
process with data on top. Right: process fractions of the MC in each region,
nominal and anti-isolated side by side.
"""
import argparse, csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

P = ["ttbar semilep", "ttbar dilep", "ttbar had", "single top", "W+jets (lnu)",
     "DY", "VV", "QCD mu-enr."]
L = [r"$t\bar{t}$ semilep", r"$t\bar{t}$ dilep", r"$t\bar{t}$ had", "single top",
     r"W($\ell\nu$)+jets", r"DY($\mu\mu$)", "VV", r"QCD $\mu$-enr."]
C = ["#1f4e9c", "#5b8fd6", "#a9c6ee", "#7fb77e", "#e8a33d", "#c9c9c9", "#9467bd", "#d62728"]
DARK = {"#1f4e9c", "#d62728", "#9467bd"}
R = [("fail", "fail"), ("pass_bb", "pass-bb"), ("pass_cc", "pass-cc")]
MODES = [("iso", "isolated $\\mu$ (nominal)"), ("anti", "non-isolated $\\mu$")]


def load(mode):
    rows = list(csv.DictReader(open(f"figures_txbb_study/cr_composition_2024_{mode}.csv")))
    out = {}
    for r, _ in R:
        sub = {q["process"]: q for q in rows if q["region"] == r}
        out[r] = ({p: max(float(sub[p]["yield_"]), 0.0) if p in sub else 0.0 for p in P},
                  float(next(iter(sub.values()))["data"]))
    return out


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--out", required=True)
    ap.add_argument("--modes", default="iso,anti", help="iso,anti (both) or iso (nominal only)")
    a = ap.parse_args()
    global MODES
    MODES = [x for x in MODES if x[0] in a.modes.split(",")]
    D = {m: load(m) for m, _ in MODES}
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 4.6),
                                 gridspec_kw=dict(width_ratios=[1.15, 1], wspace=0.3))
    # left: stacked yields, iso and anti adjacent per region
    x0, xt, xl = 0, [], []
    for r, rl in R:
        for j, (m, ml) in enumerate(MODES):
            y, d = D[m][r]; bottom = 0
            for p, l, c in zip(P, L, C):
                a1.bar(x0, y[p], bottom=bottom, color=c, width=0.8,
                       label=l if (x0 == 0) else None, hatch="//" if m == "anti" else None,
                       edgecolor="white", linewidth=0.3)
                bottom += y[p]
            a1.errorbar(x0, d, yerr=np.sqrt(d), fmt="ko", ms=4.5, label="data" if x0 == 0 else None)
            xt.append(x0); xl.append(f"{rl}\n{'iso' if m == 'iso' else 'non-iso'}")
            x0 += 1
        x0 += 0.6
    a1.set_yscale("log"); a1.set_ylim(100, 3e5); a1.set_xticks(xt, xl, fontsize=8)
    a1.set_ylabel("events, 109.95 fb$^{-1}$")
    a1.legend(fontsize=7.5, ncol=3, loc="upper right", frameon=False)
    a1.set_title("MC (stacked) vs data" + ("; hatched = non-isolated $\\mu$" if len(MODES) > 1 else ""), fontsize=10.5)
    # right: fractions
    ypos, ylab = [], []
    k = 0
    for r, rl in R:
        for m, ml in MODES:
            y, _ = D[m][r]; tot = sum(y.values()); left = 0
            for p, c in zip(P, C):
                f = y[p] / tot
                # no hatching here: it makes the percentage labels unreadable,
                # and the y labels already say which selection each bar is
                a2.barh(k, f, left=left, color=c, height=0.75,
                        edgecolor="white", linewidth=0.3)
                if f > 0.07:
                    a2.text(left + f / 2, k, f"{f:.0%}", ha="center", va="center", fontsize=8,
                            color="white" if c in DARK else "black")
                left += f
            ypos.append(k); ylab.append(f"{rl}, {'iso' if m == 'iso' else 'non-iso'}")
            k += 1
        k += 0.5
    a2.set_yticks(ypos, ylab, fontsize=8.5); a2.invert_yaxis(); a2.set_xlim(0, 1)
    a2.set_xlabel("fraction of total MC yield")
    a2.set_title("estimated composition (from MC)", fontsize=10.5)
    fig.savefig(a.out, dpi=170, bbox_inches="tight")


if __name__ == "__main__":
    main()
