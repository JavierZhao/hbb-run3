"""Five-year summary: nominal (data/ttbar) vs QCD-enriched (data/QCD) trigger SF.

Reads the integrated rows of figures_txbb_study/sf_antiiso_vs_nominal_<year>.txt
(written by compare_antiiso_sf.py --year <year>), prints a table and draws
SF per year for each region with the difference below.

    python3 summary_antiiso_allyears.py --out <png>
"""
import argparse, re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

YEARS = ["2022", "2022EE", "2023", "2023BPix", "2024"]
REGIONS = [("fail", "fail"), ("pass_bb", "pass-bb"), ("pass_cc", "pass-cc")]
NUM = r"([0-9.]+)±([0-9.]+)"


def read(year):
    out, reg = {}, None
    lines = open(f"figures_txbb_study/sf_antiiso_vs_nominal_{year}.txt").read().splitlines()
    for i, l in enumerate(lines):
        m = re.match(r"=+ \S+ (\w+)", l)
        if m:
            reg = m.group(1)
        if "-- integrated" in l:
            v = re.findall(NUM, lines[i + 2])
            out[reg] = dict(nom=tuple(map(float, v[0])), anti=tuple(map(float, v[2])),
                            anti_tt=tuple(map(float, v[3])))
    return out


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--out", required=True)
    a = ap.parse_args()
    D = {y: read(y) for y in YEARS}
    print(f"{'year':9s} {'region':8s} {'nominal (data/tt)':>18s} {'QCD-enr (data/QCD)':>19s} {'diff %':>8s} {'signif':>7s}")
    for y in YEARS:
        for r, _ in REGIONS:
            (s0, e0), (s1, e1) = D[y][r]["nom"], D[y][r]["anti"]
            print(f"{y:9s} {r:8s} {s0:.4f}±{e0:.4f}   {s1:.4f}±{e1:.4f}   {100 * (s1 - s0):+6.2f}  {(s1 - s0) / np.hypot(e0, e1):6.1f}")
    x = np.arange(len(YEARS))
    fig, axes = plt.subplots(2, 3, figsize=(13, 5.6), sharex=True,
                             gridspec_kw=dict(height_ratios=[2, 1.1], hspace=0.08, wspace=0.08))
    for j, (r, rl) in enumerate(REGIONS):
        ax, dx = axes[0][j], axes[1][j]
        nom = np.array([D[y][r]["nom"] for y in YEARS]); ant = np.array([D[y][r]["anti"] for y in YEARS])
        ax.errorbar(x - 0.08, nom[:, 0], yerr=nom[:, 1], fmt="o", color="#1f4e9c", ms=5,
                    label=r"nominal: data / $t\bar{t}$ (AN)")
        ax.errorbar(x + 0.08, ant[:, 0], yerr=ant[:, 1], fmt="o", color="#d62728", ms=5,
                    label="QCD-enriched: data / QCD")
        ax.axhline(1, color="k", ls="--", lw=0.8); ax.set_ylim(0.895, 1.015); ax.grid(alpha=0.3)
        ax.set_title(rl, fontsize=11)
        d = 100 * (ant[:, 0] - nom[:, 0]); de = 100 * np.hypot(ant[:, 1], nom[:, 1])
        dx.errorbar(x, d, yerr=de, fmt="s", color="k", ms=4)
        dx.axhspan(-1, 1, color="#e8a33d", alpha=0.25, lw=0, label="AN sample-dependence term (1%)")
        dx.axhline(0, color="k", lw=0.8); dx.set_ylim(-1.5, 7); dx.grid(alpha=0.3)
        dx.set_xticks(x, YEARS, fontsize=9)
        if j:
            ax.tick_params(labelleft=False); dx.tick_params(labelleft=False)
    axes[0][0].set_ylabel("trigger SF"); axes[1][0].set_ylabel("difference [%]")
    axes[0][0].legend(fontsize=8, loc="lower right"); axes[1][0].legend(fontsize=7.5, loc="upper right")
    fig.savefig(a.out, dpi=170, bbox_inches="tight"); print(f"-> {a.out}")


if __name__ == "__main__":
    main()
