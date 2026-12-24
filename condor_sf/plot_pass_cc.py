"""Figures for 'what is in pass-cc' from pass_cc_composition.py CSVs (one year).

  passcc_composition_<Y>.png  left: process mix of pass-cc per control region;
                              right: candidate-jet hadron flavour per region
  passcc_txbb_<Y>.png         TXbb distribution inside pass-cc, data vs MC per
                              region, with the signal (ggF, VH) overlaid

Usage: python3 plot_pass_cc.py --year 2024 --indir figures_passcc --outdir <dir>
"""
import argparse, csv, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROC = ["ttbar semilep", "ttbar dilep", "ttbar had", "single top", "W+jets", "Z/DY+jets", "VV", "QCD"]
PCOL = ["#2a78d6", "#86b6ef", "#1c5cab", "#1baf7a", "#eda100", "#e87ba4", "#4a3aa7", "#e34948"]
FLAV = ["bb", "b", "cc", "c", "light"]
FCOL = ["#1c5cab", "#86b6ef", "#e34948", "#f4a3a2", "#b8b8b8"]
TXE = np.array([0, .1, .2, .3, .4, .6, .8, 1.0])
f = lambda x: float(x) if x not in ("", "nan", None) else float("nan")  # noqa: E731


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", default="2024"); ap.add_argument("--indir", default="figures_passcc"); ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    A = list(csv.DictReader(open(f"{a.indir}/partA_{a.year}.csv")))
    B = list(csv.DictReader(open(f"{a.indir}/partB_{a.year}.csv")))
    C = list(csv.DictReader(open(f"{a.indir}/partC_{a.year}.csv")))
    D = list(csv.DictReader(open(f"{a.indir}/partD_{a.year}.csv")))

    # ---------------- composition: process mix and flavour, per region
    regions = [("isolated μ\n(ttbar method)", [r for r in A if r["region"] == "iso"]),
               ("non-isolated μ\n(QCD-μ method)", [r for r in A if r["region"] == "anti"]),
               ("dijet, ≥ 450", [r for r in C if r["pt_lo"] == "450" and r["process"] in PROC]),
               ("dijet, 350–450", [r for r in C if r["pt_lo"] == "350" and r["process"] in PROC])]
    qflav = {lo: next((r for r in C if r["pt_lo"] == lo and r["process"] == "QCD flavour"), None) for lo in ("450", "350")}
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(13, 3.9), gridspec_kw=dict(width_ratios=[1, 1], wspace=0.08))
    for k, (lab, rows) in enumerate(regions):
        fr = {r["process"]: f(r["frac"]) for r in rows}
        left = 0
        for p, col in zip(PROC, PCOL):
            v = fr.get(p, 0.0)
            ax.barh(k, v, left=left, color=col, height=0.7, edgecolor="white", linewidth=2, label=p if k == 0 else None)
            if v > 0.06:
                ax.text(left + v / 2, k, f"{v:.0%}", ha="center", va="center", fontsize=8,
                        color="white" if col in ("#2a78d6", "#1c5cab", "#4a3aa7", "#e34948") else "black")
            left += v
        # flavour: muon regions = sum over processes; dijet = sum over processes when the records
        # carry per-process flavour (v14), else QCD only (v12 / 2024 dijet_tp_flav)
        if "dijet" in lab:
            lo = "450" if "≥" in lab else "350"
            pf = {r["process"][:-len(" flavour")]: r for r in C if r["pt_lo"] == lo and r["process"].endswith(" flavour")}
            if len(pf) > 1:
                fl = {x: sum(f(r["frac"]) * f(pf[r["process"]][f"flav_{x}"]) for r in rows if r["process"] in pf) for x in FLAV}
                flab = lab
            else:
                q = qflav[lo]
                fl = {x: f(q[f"flav_{x}"]) for x in FLAV} if q else {}
                flab = lab + "\n(QCD only)"
        else:
            fl = {x: sum(f(r["frac"]) * f(r[f"flav_{x}"]) for r in rows) for x in FLAV}
            flab = lab
        left = 0
        for x, col in zip(FLAV, FCOL):
            v = fl.get(x, 0.0)
            bx.barh(k, v, left=left, color=col, height=0.7, edgecolor="white", linewidth=2, label=x if k == 0 else None)
            if v > 0.06:
                bx.text(left + v / 2, k, f"{v:.0%}", ha="center", va="center", fontsize=8,
                        color="white" if col in ("#1c5cab", "#e34948") else "black")
            left += v
    ax.set_yticks(range(len(regions)), [r[0] for r in regions], fontsize=9); ax.invert_yaxis()
    bx.set_yticks(range(len(regions)), [""] * len(regions)); bx.invert_yaxis()
    for z, t in ((ax, "process (fraction of MC in pass-cc)"), (bx, "candidate-jet hadron flavour")):
        z.set_xlim(0, 1); z.set_title(t, fontsize=10.5); z.spines[["top", "right"]].set_visible(False)
    ax.legend(ncol=4, fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, -0.08), frameon=False)
    bx.legend(ncol=5, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.08), frameon=False)
    fig.savefig(os.path.join(a.outdir, f"passcc_composition_{a.year}.png"), dpi=160, bbox_inches="tight"); plt.close(fig)

    # ---------------- TXbb shapes in pass-cc
    def shape(r):
        return np.array([f(v) for k, v in r.items() if k.startswith("txbb_")])
    xc = 0.5 * (TXE[1:] + TXE[:-1]); wd = np.diff(TXE)
    fig, axs = plt.subplots(1, 2, figsize=(12, 3.8), sharey=True)
    for j, lo in enumerate(("450", "350")):
        ax = axs[j]
        series = [("ttbar method: data", next(r for r in B if r["region"] == "ttbar" and r["sample"] == "data" and r["pt_lo"] == lo), "#2a78d6", "o", "-"),
                  ("ttbar method: ttbar MC", next(r for r in B if r["region"] == "ttbar" and r["sample"] == "MC" and r["pt_lo"] == lo), "#2a78d6", None, "--"),
                  ("QCD-μ: data", next(r for r in B if r["region"] == "qcd_mu" and r["sample"] == "data" and r["pt_lo"] == lo), "#eb6834", "s", "-"),
                  ("QCD-μ: QCD MC", next(r for r in B if r["region"] == "qcd_mu" and r["sample"] == "MC" and r["pt_lo"] == lo), "#eb6834", None, "--"),
                  ("dijet: data", next(r for r in C if r["pt_lo"] == lo and r["process"] == "TXbb shape data"), "#1baf7a", "^", "-"),
                  ("dijet: MC", next(r for r in C if r["pt_lo"] == lo and r["process"] == "TXbb shape MC"), "#1baf7a", None, "--"),
                  ("signal ggF", next(r for r in D if r["sample"] == "ggF" and r["pt_lo"] == lo), "#222222", "D", ":"),
                  ("signal VH", next(r for r in D if r["sample"] == "VH" and r["pt_lo"] == lo), "#888888", "v", ":")]
        for lab, r, col, mk, ls in series:
            ax.plot(xc, shape(r) / wd, color=col, marker=mk, ms=4, lw=1.6, ls=ls, label=lab)
        ax.set_yscale("log"); ax.set_xlabel("candidate TXbb = Xbb / (Xbb + QCD)"); ax.grid(alpha=0.25)
        ax.set_title(f"pass-cc, candidate $p_T$ {'≥ 450' if lo == '450' else '350–450'} GeV ({a.year})", fontsize=10.5)
    axs[0].set_ylabel("normalised density"); axs[1].legend(fontsize=7.5, ncol=2, loc="upper right")
    fig.tight_layout(); fig.savefig(os.path.join(a.outdir, f"passcc_txbb_{a.year}.png"), dpi=160); plt.close(fig)
    print("->", a.outdir)


if __name__ == "__main__":
    main()
