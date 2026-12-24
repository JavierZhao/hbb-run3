"""Scan of HH4b-style tightening cuts on the isolated-muon (ttbar-method) SF region:
ttbar purity, statistics and SF per cut set, year and category.

Input: tp_out/<year>/*.coffea from ttbar_purity_study.py (all MC of the composition
run + all SF-production muon data). MC normalised xsec * L / sum genWeight per sample.

Cut sets (cumulative unless noted; b-tag = medium WP of the era's recommended AK4
tagger, PNet 2022-23 / UParT 2024):
  nominal      the SF production's selection
  lepveto      no 2nd isolated muon (pT > 30), no loose electron (pT > 30)
  btag15       + an AK4 b-tag with dR > 1.5 from the probe (HH4b)
  btag08       lepveto + an AK4 b-tag with dR > 0.8 from the probe (looser alternative)
  met50        btag15 + PuppiMET > 50
  dphi20       met50 + dphi(mu, probe) > 2.0
  hh4b         dphi20 + no AK8 jet with pT > 160 besides the probe (the full HH4b set)
Per (year, cut, category): MC fractions (ttbar semilep = SF denominator; all top),
data events, kept fraction of data, MC/data, SF with ttbar-semilep-only, all-top
(tt + single t) and full-mix denominators, contamination = eff_den / eff_mix - 1,
statistical errors.

Usage (coffea apptainer, from hbb-run3: ./condor_sf/shell IMG "cd condor_sf && python3 ttbar_purity_scan.py"):
  python3 ttbar_purity_scan.py [--years ...] [--outdir figures_ttbar_purity]
"""
import argparse, collections, csv, glob, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_argv, sys.argv = sys.argv, sys.argv[:1]
import scale_factor_2d as sf  # noqa: E402
import method_eval_txbb as ME  # noqa: E402
sys.argv = _argv
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from coffea import util  # noqa: E402

YEARS = ME.YEARS
BWP = {"2022": 0.2450, "2022EE": 0.2605, "2023": 0.1917, "2023BPix": 0.1919, "2024": 0.1272}
CUTS = ["nominal", "lepveto", "btag15", "btag08", "met50", "dphi20", "hh4b"]
CLABEL = {"nominal": "nominal", "lepveto": "+ extra-lepton veto", "btag15": "+ b-tag ΔR>1.5",
          "btag08": "veto + b-tag ΔR>0.8", "met50": "+ MET>50", "dphi20": "+ Δφ(μ,probe)>2.0",
          "hh4b": "+ no extra AK8 (HH4b)"}
CATS = {"inclusive": None, "fail": "fail", "pass_bb": "pass_bb", "pass_cc": "pass_cc",
        "txbb_lt04": "txbb_lt04", "txbb_04to06": "txbb_04to06", "txbb_ge06": "txbb_ge06"}
TOP = ("ttbar semilep", "ttbar dilep", "ttbar had", "single top")


def cut_mask(c, cut, year):
    wp = BWP[year]
    m = np.ones(len(c["weight"]), bool)
    if cut == "nominal":
        return m
    m &= (c["n_mu_iso"] <= 1) & (c["n_ele"] == 0)
    if cut == "lepveto":
        return m
    if cut == "btag08":
        return m & (c["b1_08"] >= wp)
    m &= c["b1_15"] >= wp
    if cut == "btag15":
        return m
    m &= c["met"] > 50
    if cut == "met50":
        return m
    m &= c["dphi_mu_cand"] > 2.0
    if cut == "dphi20":
        return m
    return m & (c["n_ak8"] <= 1)


def cat_mask(c, cat):
    if cat == "inclusive":
        return np.ones(len(c["weight"]), bool)
    return ME.TR.category(c, cat)


def load(year):
    data, mc, sumw, xsec = collections.defaultdict(list), collections.defaultdict(lambda: collections.defaultdict(list)), \
        collections.Counter(), {}
    files = sorted(glob.glob(os.path.join(HERE, "tp_out", year, "*.coffea")))
    for f in files:
        o = util.load(f)
        meta = o["__meta__"]
        for ds, c in o.items():
            if ds == "__meta__":
                continue
            if ds.startswith("data_"):
                for k, v in c.items():
                    if not k.startswith("_"):
                        data[k].append(np.asarray(v))
                continue
            sumw[ds] += c["_sumw"]; xsec[ds] = meta["xsec"]
            for k, v in c.items():
                if not k.startswith("_"):
                    mc[ds][k].append(np.asarray(v))
    D = {k: np.concatenate(v).astype(float) for k, v in data.items()} if data else None
    groups = [g for g, _ in ME.MU_GROUPS]
    parts = []
    for ds, c in mc.items():
        cc = {k: np.concatenate(v).astype(float) for k, v in c.items()}
        cc["weight"] = cc["weight"] * xsec[ds] * ME.MU_LUMI[year] / sumw[ds]
        g = ME.grp(ds, ME.MU_GROUPS)
        cc["g"] = np.full(len(cc["weight"]), groups.index(g) if g in groups else -1)
        parts.append(cc)
    M = {k: np.concatenate([p[k] for p in parts]) for k in parts[0]} if parts else None
    print(f"[{year}] {len(files)} files; data {0 if D is None else len(D['weight'])}, "
          f"MC {0 if M is None else len(M['weight'])} selected events")
    return D, M, groups


def measure(year, D, M, groups):
    rows = []
    gi = {g: i for i, g in enumerate(groups)}
    for c in (D, M):
        c["orr"] = c["orr"].astype(bool)
    for cut in CUTS:
        cd, cm = cut_mask(D, cut, year), cut_mask(M, cut, year)
        for cat in CATS:
            md, mm = cd & cat_mask(D, cat), cm & cat_mask(M, cat)
            w = M["w"] if "w" in M else M["weight"]
            tot = w[mm].sum()
            tt = mm & (M["g"] == gi["ttbar semilep"])
            top = mm & np.isin(M["g"], [gi[g] for g in TOP])
            ed, ede, nd = ME.TR.weff(D["weight"], md, D["orr"])
            et, ete, nt = ME.TR.weff(w, tt, M["orr"])
            em, eme, nm = ME.TR.weff(w, mm, M["orr"])
            eo, eoe, no = ME.TR.weff(w, top, M["orr"])
            r = dict(year=year, cut=cut, cat=cat, n_data=int(md.sum()),
                     kept_data=md.sum() / max((cat_mask(D, cat)).sum(), 1),
                     purity=w[tt].sum() / tot if tot > 0 else np.nan,
                     top_frac=w[top].sum() / tot if tot > 0 else np.nan,
                     mc_over_data=tot / md.sum() if md.sum() else np.nan,
                     eff_data=ed, eff_tt=et, eff_mix=em, neff_tt=nt)
            for g in groups:
                r[f"frac:{g}"] = w[mm & (M["g"] == gi[g])].sum() / tot if tot > 0 else np.nan
            ok = nd >= ME.TR.MIN_N and nt >= ME.TR.MIN_N and et > 0 and em > 0
            r["sf_tt"] = ed / et if ok else np.nan
            r["sf_mix"] = ed / em if ok else np.nan
            r["sf_tt_err"] = r["sf_tt"] * np.hypot(ede / ed, ete / et) if ok else np.nan
            r["sf_mix_err"] = r["sf_mix"] * np.hypot(ede / ed, eme / em) if ok else np.nan
            r["contam"] = et / em - 1 if ok else np.nan
            r["sf_top"] = ed / eo if ok and eo > 0 else np.nan
            r["sf_top_err"] = r["sf_top"] * np.hypot(ede / ed, eoe / eo) if ok and eo > 0 else np.nan
            r["contam_top"] = eo / em - 1 if ok and eo > 0 else np.nan
            rows.append(r)
    return rows


def figures(rows, years, outdir):
    matplotlib.rcdefaults()
    plt.rcParams.update({"font.size": 10, "axes.titleweight": "bold"})
    cats = ["txbb_lt04", "txbb_04to06", "txbb_ge06"]
    fig, axs = plt.subplots(2, 3, figsize=(13, 7.2), sharex=True)
    x = np.arange(len(CUTS))
    ycol = plt.cm.viridis(np.linspace(0.1, 0.85, len(years)))
    for j, cat in enumerate(cats):
        for i, y in enumerate(years):
            sel = {r["cut"]: r for r in rows if r["year"] == y and r["cat"] == cat}
            if not sel:
                continue
            axs[0][j].plot(x, [sel[c]["purity"] for c in CUTS], "o-", color=ycol[i], ms=4, lw=1.4, label=y)
            axs[1][j].plot(x, [sel[c]["kept_data"] for c in CUTS], "o-", color=ycol[i], ms=4, lw=1.4, label=y)
        axs[0][j].set_title(ME.LABEL[cat]); axs[0][j].set_ylim(0.3, 1.0); axs[1][j].set_ylim(0, 1.05)
        for ax in axs[:, j]:
            ax.grid(alpha=0.25); ax.spines[["top", "right"]].set_visible(False)
        axs[1][j].set_xticks(x); axs[1][j].set_xticklabels([CLABEL[c] for c in CUTS], rotation=35, ha="right", fontsize=8)
    axs[0][0].set_ylabel("ttbar semilep. purity (MC)"); axs[1][0].set_ylabel("fraction of data kept")
    axs[0][0].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(outdir, "purity_vs_cut.png"), dpi=150); plt.close(fig)

    fig, axs = plt.subplots(1, 3, figsize=(13, 4.3), sharey=True)
    for j, cat in enumerate(cats):
        ax = axs[j]
        for i, y in enumerate(years):
            sel = {r["cut"]: r for r in rows if r["year"] == y and r["cat"] == cat}
            if not sel:
                continue
            xs = x + (i - 2) * 0.08
            ax.errorbar(xs, [sel[c]["sf_tt"] for c in CUTS], yerr=[sel[c]["sf_tt_err"] for c in CUTS], fmt="o",
                        color=ycol[i], ms=4, label=f"{y} ttbar-only" if j == 0 else None)
            ax.plot(xs, [sel[c]["sf_mix"] for c in CUTS], "_", color=ycol[i], ms=10, mew=2,
                    label=f"{y} full mix" if j == 0 else None)
        ax.axhline(1, color="#888", lw=0.8, ls="--"); ax.grid(alpha=0.25); ax.spines[["top", "right"]].set_visible(False)
        ax.set_title(ME.LABEL[cat]); ax.set_xticks(x)
        ax.set_xticklabels([CLABEL[c] for c in CUTS], rotation=35, ha="right", fontsize=8)
    axs[0].set_ylabel("trigger SF (dots: ttbar-only denom.,\nbars: full-MC-mix denom.)")
    axs[0].legend(fontsize=7, ncol=2)
    fig.tight_layout(); fig.savefig(os.path.join(outdir, "sf_vs_cut.png"), dpi=150); plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--years", default=",".join(YEARS))
    ap.add_argument("--outdir", default="figures_ttbar_purity")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    rows, years = [], []
    for y in a.years.split(","):
        D, M, groups = load(y)
        if D is None or M is None:
            continue
        for c in (D, M):
            ME.TR.add_txbb(c, y)
        rows += measure(y, D, M, groups)
        years.append(y)
    keys = list(rows[0])
    with open(os.path.join(a.outdir, "ttbar_purity_scan.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(rows)
    L = []
    for cat in CATS:
        L.append(f"\n=== {cat}")
        L.append(f"{'cut':24s}" + "".join(f"{y:>41s}" for y in years))
        L.append(f"{'':24s}" + "".join(f"{'pur  top  kept   N   SFtt  SFtop  SFmix':>41s}" for _ in years))
        for cut in CUTS:
            s = f"{CLABEL[cut]:24s}"
            for y in years:
                r = next(r for r in rows if r["year"] == y and r["cut"] == cut and r["cat"] == cat)
                s += f"  {r['purity']:.2f} {r['top_frac']:.2f} {r['kept_data']:.2f} {r['n_data']:6d} {r['sf_tt']:.3f} {r['sf_top']:.3f} {r['sf_mix']:.3f}"
            L.append(s)
    open(os.path.join(a.outdir, "summary.txt"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))
    figures(rows, years, a.outdir)
    print(f"-> {a.outdir}/")


if __name__ == "__main__":
    main()
