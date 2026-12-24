"""Process composition of the SF control regions in TXbb bins, four methods side by
side: ttbar (isolated muon, nominal), ttbar tight (extra-lepton veto + b-tagged AK4,
--ttbar-tight), QCD mu (non-isolated muon) and QCD dijet. MC yields summed over the
five years, candidate pT >= 450.

Sources:
  ttbar nominal / tight  per-event columns of ttbar_purity_study.py (tp_out/<Y>), cut
                         sets 'nominal' and 'btag08' of ttbar_purity_scan.py (same MC
                         files and selection as the comp4 composition run)
  QCD mu, dijet          figures_method_eval_v3/composition_txbb.csv
Data events in the panel titles (the SF measurements, 450-1200 GeV, three TXbb bins,
five years): figures_tight_ttbar/tight_ttbar_sf.csv (ttbar nominal / tight / QCD mu)
and figures_method_eval_v3/method_eval.csv (dijet).

Usage (coffea apptainer, from hbb-run3):
  ./condor_sf/shell IMG "cd condor_sf && python3 purity_four_methods.py [--out figures_tight_ttbar/purity_four_methods.png]"
"""
import argparse, collections, csv, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_argv, sys.argv = sys.argv, sys.argv[:1]
import ttbar_purity_scan as TPS  # noqa: E402
import method_eval_txbb as ME  # noqa: E402
sys.argv = _argv
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

CATS = ME.CATS
PANELS = [("tt_nom", "ttbar (isolated μ)"), ("tt_tight", "ttbar tight (lepton veto + b-tag)"),
          ("qcd_mu", "QCD (non-isolated μ)"), ("qcd_dijet", "QCD (dijet T&P)")]


def tp_yields():
    """{series: {cat: {group: sumw}}} for ttbar nominal / tight, summed over years."""
    out = {s: {c: collections.Counter() for c in CATS} for s in ("tt_nom", "tt_tight")}
    for y in ME.YEARS:
        D, M, groups = TPS.load(y)
        ME.TR.add_txbb(M, y)
        for s, cut in (("tt_nom", "nominal"), ("tt_tight", "btag08")):
            cm = TPS.cut_mask(M, cut, y)
            for c in CATS:
                m = cm & ME.TR.category(M, c)
                for i, g in enumerate(groups):
                    out[s][c][g] += float(M["weight"][m & (M["g"] == i)].sum())
    return out


def comp_yields():
    out = {s: {c: collections.Counter() for c in CATS} for s in ("qcd_mu", "qcd_dijet", "tt_nom_comp4")}
    key = {"qcd_mu": "qcd_mu", "qcd_dijet": "qcd_dijet", "ttbar": "tt_nom_comp4"}
    for r in csv.DictReader(open(os.path.join(HERE, "figures_method_eval_v3", "composition_txbb.csv"))):
        out[key[r["method"]]][r["cat"]][r["group"]] += float(r["sumw"])
    return out


def data_events():
    n = collections.Counter()
    for r in csv.DictReader(open(os.path.join(HERE, "figures_tight_ttbar", "tight_ttbar_sf.csv"))):
        if r["kind"] == "txbb":
            n[r["series"]] += float(r["n_data"])
    for r in csv.DictReader(open(os.path.join(HERE, "figures_method_eval_v3", "method_eval.csv"))):
        if r["method"] == "qcd_dijet":
            n["qcd_dijet"] += float(r["n_data"])
    return n


def classes(G):
    tot = sum(G.values())
    return {pc: sum(G[g] for g in members) / tot for pc, members in ME.PCLASS} if tot else {}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(HERE, "figures_tight_ttbar", "purity_four_methods.png"))
    a = ap.parse_args()
    Y = {**tp_yields(), **comp_yields()}
    N = data_events()

    print("cross-check, ttbar nominal from tp_out vs comp4 (fractions of the MC, per TXbb bin):")
    for c in CATS:
        f1, f2 = classes(Y["tt_nom"][c]), classes(Y["tt_nom_comp4"][c])
        print(f"  {c:12s} " + "  ".join(f"{pc} {f1[pc]:.3f}/{f2[pc]:.3f}" for pc, _ in ME.PCLASS))
    print("\nper panel and TXbb bin: ttbar semilep. / all top / QCD fraction of the MC")
    for s, lab in PANELS:
        line = []
        for c in CATS:
            G = Y[s][c]; tot = sum(G.values())
            semi = G["ttbar semilep"] / tot
            top = sum(G[g] for g in ("ttbar semilep", "ttbar dilep", "ttbar had", "ttbar", "single top")) / tot
            line.append(f"{semi:.2f}/{top:.2f}/{G['QCD'] / tot:.2f}")
        print(f"  {lab:36s} N_data {int(N[s]):7d}   " + "   ".join(line))

    matplotlib.rcdefaults()
    plt.rcParams.update({"font.size": 10, "axes.titleweight": "bold"})
    fig, axs = plt.subplots(1, 4, figsize=(15.5, 4.5), sharey=True)
    for j, (s, lab) in enumerate(PANELS):
        ax = axs[j]
        for i, c in enumerate(CATS):
            f = classes(Y[s][c])
            bottom = 0.0
            for pc, _ in ME.PCLASS:
                v = f.get(pc, 0.0)
                ax.bar(i, v, bottom=bottom, color=ME.PCOLOR[pc], width=0.62, edgecolor="white", linewidth=1.5,
                       label=pc if (j == 0 and i == 0) else None)
                if v > 0.06:
                    ax.text(i, bottom + v / 2, f"{v:.0%}", ha="center", va="center", fontsize=8,
                            color="white" if pc in ("ttbar", "QCD") else "#222")
                bottom += v
        ax.set_xticks(range(3)); ax.set_xticklabels([ME.LABEL[c] for c in CATS], fontsize=8.5)
        ax.set_title(f"{lab}\nN = {int(N[s]):,} data events", fontsize=10)
        ax.set_ylim(0, 1); ax.spines[["top", "right"]].set_visible(False); ax.grid(axis="y", alpha=0.25)
    axs[0].set_ylabel("fraction of MC yield\n(5 years, cand. pT ≥ 450)")
    fig.legend(loc="upper center", ncol=5, fontsize=9, frameon=False, bbox_to_anchor=(0.5, 1.01))
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    fig.savefig(a.out, dpi=150)
    print(f"-> {a.out}")


if __name__ == "__main__":
    main()
