"""Tight-ttbar trigger SF (--ttbar-tight) vs the nominal ttbar SF and the QCD-mu SF,
from the merged SF productions, all years.

Series (data / MC, AN window, OR of the year):
  tt_old   nominal ttbar, 2024 data before the completeness fix  (ttbar_mu55)
  tt_nom   nominal ttbar: 2024 ttbar_mu55c (complete data) / ttbar_mu55 MC;
           2022-23 ttbar_mu55_v14 (private v14, GloParT)
  tt_tight tight ttbar: ttbar_mu55tt (2024), ttbar_mu55tt_v14 (2022-23)
  qcd_mu   non-isolated muon: 2024 qcd_muenriched_mu55antic (data + no-170 stitched QCD MC)
           (complete re-production);
           2022-23 qcd_muenriched_mu55anti_v14 (v14 data / v12 QCD MC)
Binnings: integrated per region (fail / pass_bb / pass_cc); TXbb < 0.4 / 0.4-0.6 / >= 0.6
with the three regions combined; candidate pT.

Usage (coffea apptainer):  python3 compare_tight_ttbar.py [--years ...] [--outdir figures_tight_ttbar]
"""
import argparse, csv, os
import numpy as np
from coffea import util
import scale_factor_2d as sf
import compare_antiiso_sf as CA

YEARS = ["2022", "2022EE", "2023", "2023BPix", "2024"]
REGIONS = ["fail", "pass_bb", "pass_cc"]
TXBB_EDGES = np.array([0, 0.4, 0.6, 1.0 + 1e-9])
TXBB_LAB = ["TXbb < 0.4", "0.4 ≤ TXbb < 0.6", "TXbb ≥ 0.6"]
PT_EDGES = np.array([450, 500, 550, 650, 1200.])  # last edge = --pt-max
SERIES = ["tt_old", "tt_nom", "tt_tight", "qcd_mu"]
SLABEL = {"tt_old": "ttbar nominal (2024 before data fix)", "tt_nom": "ttbar nominal",
          "tt_tight": "ttbar tight (lepton veto + b-tag)", "qcd_mu": "QCD (non-isolated μ)"}
COLOR = {"tt_old": "#86b6ef", "tt_nom": "#2a78d6", "tt_tight": "#184f95", "qcd_mu": "#eb6834"}
MARKER = {"tt_old": "o", "tt_nom": "o", "tt_tight": "D", "qcd_mu": "s"}


def files(year):
    """series -> (data sample tag, MC sample tag) of the merged files."""
    if year == "2024":
        return {"tt_old": ("ttbar_mu55", "ttbar_mu55"), "tt_nom": ("ttbar_mu55c", "ttbar_mu55c"),
                "tt_tight": ("ttbar_mu55tt", "ttbar_mu55tt"),
                "qcd_mu": ("qcd_muenriched_mu55antic", "qcd_muenriched_mu55antic")}
    return {"tt_nom": ("ttbar_mu55_v14", "ttbar_mu55_v14"), "tt_tight": ("ttbar_mu55tt_v14", "ttbar_mu55tt_v14"),
            "qcd_mu": ("qcd_muenriched_mu55anti_v14", "qcd_muenriched_mu55anti_v14")}


def load(year, region, data_tag, mc_tag):
    pd = CA.OUT.format(y=year, r=region, s=data_tag + "_data")
    pm = CA.OUT.format(y=year, r=region, s=mc_tag + "_mc")
    if not (os.path.exists(pd) and os.path.exists(pm)):
        return None
    return CA.cols(util.load(pd)), CA.cols(util.load(pm))


def concat(parts):
    out = []
    for i in range(2):
        out.append(tuple({k: np.concatenate([p[i][j][k] for p in parts]) for k in parts[0][i][j]} for j in range(2)))
    return out


def sf_bins(D, M, var, edges):
    ed, em = CA.eff(*D, var, edges), CA.eff(*M, var, edges)
    s, u = CA.ratio(ed, em)
    return s, u, ed[2], ed[0], em[0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--years", default=",".join(YEARS))
    ap.add_argument("--outdir", default="figures_tight_ttbar")
    ap.add_argument("--pt-max", type=float, default=1200.0,
                    help="upper edge of the window (the analysis fits up to 1200 GeV; AN tables use 1000)")
    a = ap.parse_args()
    # the window lives in sf.PT_MAX_AN, which compare_antiiso_sf.eff reads at call time
    sf.PT_MAX_AN = a.pt_max
    PT_EDGES[-1] = a.pt_max
    os.makedirs(a.outdir, exist_ok=True)
    rows = []
    for y in a.years.split(","):
        for s, (dt, mt) in files(y).items():
            per = {r: load(y, r, dt, mt) for r in REGIONS}
            for r, L in per.items():
                if L is None:
                    print(f"[{y}] {s} {r}: missing"); continue
                for var, edges, kind in (("pt", np.array([sf.PT_MIN_AN, sf.PT_MAX_AN]), "integrated"),
                                         ("pt", PT_EDGES, "pt")):
                    v, u, n, ed, em = sf_bins(*L, var, edges)
                    for i in range(len(edges) - 1):
                        rows.append(dict(year=y, series=s, region=r, kind=kind, lo=edges[i], hi=edges[i + 1],
                                         sf=v[i], err=u[i], n_data=n[i], eff_data=ed[i], eff_mc=em[i]))
            ok = [L for L in per.values() if L is not None]
            if len(ok) == 3:
                D, M = concat(ok)
                v, u, n, ed, em = sf_bins(D, M, "bb", TXBB_EDGES)
                for i in range(3):
                    rows.append(dict(year=y, series=s, region="all", kind="txbb", lo=TXBB_EDGES[i],
                                     hi=TXBB_EDGES[i + 1], sf=v[i], err=u[i], n_data=n[i], eff_data=ed[i], eff_mc=em[i]))
    with open(os.path.join(a.outdir, "tight_ttbar_sf.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

    years = [y for y in a.years.split(",") if any(r["year"] == y for r in rows)]
    L = []
    for kind, keys in (("integrated", REGIONS), ("txbb", [0, 1, 2])):
        L.append(f"\n=== {kind}")
        for k in keys:
            L.append(f"-- {k if kind == 'integrated' else TXBB_LAB[k]}")
            L.append(f"{'year':9s}" + "".join(f"{s:>22s}" for s in SERIES))
            for y in years:
                line = f"{y:9s}"
                for s in SERIES:
                    m = [r for r in rows if r["year"] == y and r["series"] == s and r["kind"] == kind
                         and (r["region"] == k if kind == "integrated" else r["lo"] == TXBB_EDGES[k])]
                    line += (f"  {m[0]['sf']:.4f}±{m[0]['err']:.4f} {int(m[0]['n_data']):6d}" if m else f"{'-':>22s}")
                L.append(line)
    open(os.path.join(a.outdir, "summary.txt"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    matplotlib.rcdefaults()
    plt.rcParams.update({"font.size": 10, "axes.titleweight": "bold"})
    for kind, keys, labs, fn in (("integrated", REGIONS, ["fail", "pass-bb", "pass-cc"], "sf_regions.png"),
                                 ("txbb", [0, 1, 2], TXBB_LAB, "sf_txbb.png")):
        fig, axs = plt.subplots(1, 3, figsize=(13, 4.2), sharey=True)
        for j, k in enumerate(keys):
            ax = axs[j]
            for i, s in enumerate(SERIES):
                pts = [(years.index(r["year"]), r["sf"], r["err"]) for r in rows if r["series"] == s and r["kind"] == kind
                       and (r["region"] == k if kind == "integrated" else r["lo"] == TXBB_EDGES[k])]
                if not pts:
                    continue
                x, v, u = map(np.array, zip(*pts))
                ax.errorbar(x + (i - 1.5) * 0.12, v, yerr=u, fmt=MARKER[s], color=COLOR[s], ms=6,
                            mfc="none" if s == "tt_old" else COLOR[s], capsize=0, elinewidth=1.4,
                            label=SLABEL[s] if j == 0 else None)
            ax.axhline(1, color="#888", lw=0.8, ls="--"); ax.grid(axis="y", alpha=0.25)
            ax.spines[["top", "right"]].set_visible(False)
            ax.set_xticks(range(len(years))); ax.set_xticklabels(years, fontsize=9); ax.set_title(labs[j])
        axs[0].set_ylabel("trigger SF (AN window)")
        fig.legend(*axs[0].get_legend_handles_labels(), loc="upper center", ncol=4, fontsize=9, frameon=False)
        fig.tight_layout(rect=(0, 0, 1, 0.93)); fig.savefig(os.path.join(a.outdir, fn), dpi=150); plt.close(fig)
    print(f"-> {a.outdir}/")


if __name__ == "__main__":
    main()
