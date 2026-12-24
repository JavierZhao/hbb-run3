"""Trigger SF maps and mSD-sculpting check for an add-on low-pT category
(candidate pT 350-450), plus the effect of a lower tagger cut on the fail region.

Everything is defined on the CANDIDATE jet (highest TXbbcc of the two leading
AK8 jets): pT and mSD, as the analysis category and fit observable are.

SF methods (same records and reference selections as threshold_report.py):
  qcd_mu  nominal   data / QCD mu-enriched, non-isolated muon (ref_trig_study_anti_pt300)
  ttbar   syst.     data / ttbar, isolated muon (ref_trig_study_pt300)
  qcd_dijet         cross-check only (alpha 0.89-0.97 below 450)
Categories: fail / pass_bb / pass_cc, TXbb < 0.4 / 0.4-0.6 / >= 0.6, and fail
with a lower TXbbcc cut (fail_ge01/02/04: 0.1/0.2/0.4 <= TXbbcc < 0.82).

Outputs (per year, --outdir/<year>/):
  maps.csv      per (method, category, pT bin, mSD bin): eff data/MC, SF, errors
  msdeff.csv    per (method, category, pT range): data and MC OR efficiency vs mSD
  integrated.csv per (method, category, pT range): SF, flatness, alpha, data count
and with --combine: summary tables + figures in --outdir.

Usage (coffea apptainer): python3 lowbin_maps.py --years 2024 ; python3 lowbin_maps.py --combine
"""
import argparse, csv, gc, importlib, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import scale_factor_2d as sf  # noqa: E402
import analyze_dijet_tp as AD  # noqa: E402
import threshold_report as T  # noqa: E402

YEARS = T.YEARS
PT_BINS = [(350, 400), (400, 450)]
PT_RANGES = [(350, 450), (450, 1200)]
MSD = [40, 60, 90, 120, 160, 220, 300]
FAIL_LOW = {"fail_ge01": 0.1, "fail_ge02": 0.2, "fail_ge04": 0.4}
CATS = ["fail", "pass_bb", "pass_cc", "txbb_lt04", "txbb_04to06", "txbb_ge06"] + list(FAIL_LOW)
METHODS = ["qcd_mu", "ttbar", "qcd_dijet"]


def category(c, r):
    if r in FAIL_LOW:
        s = c["score"]
        return (s >= FAIL_LOW[r]) & (s < sf.TXBB_WP)
    return T.category(c, r)


def load(year, m):
    if m == "qcd_dijet":
        if "cand_msd" not in AD.COLS:
            AD.COLS.append("cand_msd")
        D, Q, _ = AD.load(year)
        out = {}
        for k, c in (("D", D), ("M", Q)):
            T.add_txbb(c, year)
            out[k] = dict(c=c, w=c["weight"].astype(float), ref=c["ref"], sig=c["sig_bits"] > 0,
                          base=(c["cand_msd"] >= MSD[0]) & (c["cand_msd"] < MSD[-1]) & (c["cand_pt"] < 1200))
        return out
    A, D, M, gd, gm = T.load_muon_method(year, m, extra_cols=("cand_msd",))
    nn = len(sf.trigger_dict_periods[year])
    out = {}
    for k, c, g in (("D", D, gd), ("M", M, gm)):
        T.add_txbb(c, year, g)
        out[k] = dict(c=c, w=c["weight"].astype(float), ref=A.ref_any(c), sig=A.or_mask(c, nn),
                      base=(c["mu_pt"] > 55) & (c["cand_msd"] >= MSD[0]) & (c["cand_msd"] < MSD[-1])
                      & (c["cand_pt"] < 1200))
    return out


def sel(X, r, lo, hi, mlo=None, mhi=None):
    c = X["c"]
    m = X["base"] & X["ref"] & category(c, r) & (c["cand_pt"] >= lo) & (c["cand_pt"] < hi)
    if mlo is not None:
        m &= (c["cand_msd"] >= mlo) & (c["cand_msd"] < mhi)
    return m


def cell(R, r, lo, hi, mlo=None, mhi=None):
    md, mm = sel(R["D"], r, lo, hi, mlo, mhi), sel(R["M"], r, lo, hi, mlo, mhi)
    ed, ede, nd = T.weff(R["D"]["w"], md, R["D"]["sig"])
    em, eme, nm = T.weff(R["M"]["w"], mm, R["M"]["sig"])
    ok = nd >= 20 and nm >= 20 and em > 0
    s = ed / em if ok else np.nan
    se = s * np.hypot(ede / ed if ed else 0, eme / em) if ok else np.nan
    return dict(eff_data=ed, eff_data_err=ede, eff_mc=em, eff_mc_err=eme, n_data=nd, neff_mc=nm, sf=s, sf_err=se)


def flat_alpha(R, r, lo, hi):
    """flatness over the category's own tagger sub-bins (fail variants: score bins inside the cut)"""
    if r in FAIL_LOW:
        E = [x for x in [0, .1, .2, .4, .6, .82] if x >= FAIL_LOW[r]]
        var = "score"
    else:
        var, E = T.SUB[r]
    vals = []
    for a, b in zip(E[:-1], E[1:]):
        c = cell(dict(D=dict(R["D"], base=R["D"]["base"] & (R["D"]["c"][var] >= a) & (R["D"]["c"][var] < b)),
                      M=dict(R["M"], base=R["M"]["base"] & (R["M"]["c"][var] >= a) & (R["M"]["c"][var] < b))),
                 r, lo, hi)
        if np.isfinite(c["sf"]):
            vals.append(c["sf"])
    M = R["M"]; c = M["c"]
    den = M["base"] & category(c, r) & (c["cand_pt"] >= lo) & (c["cand_pt"] < hi)
    es, _, n = T.weff(M["w"], den, M["sig"]); er, _, _ = T.weff(M["w"], den, M["ref"])
    eb, _, _ = T.weff(M["w"], den, M["sig"] & M["ref"])
    return (max(vals) - min(vals) if len(vals) >= 2 else np.nan), (es * er / eb if n >= 30 and eb > 0 else np.nan)


def measure(year, outdir):
    os.makedirs(outdir, exist_ok=True)
    maps, msdeff, integ = [], [], []
    for m in METHODS:
        R = load(year, m)
        nfail = {}
        for r in CATS:
            for lo, hi in PT_BINS:
                for a, b in zip(MSD[:-1], MSD[1:]):
                    maps.append(dict(year=year, method=m, cat=r, pt_lo=lo, pt_hi=hi, msd_lo=a, msd_hi=b,
                                     **cell(R, r, lo, hi, a, b)))
            for lo, hi in PT_RANGES:
                for a, b in zip(MSD[:-1], MSD[1:]):
                    msdeff.append(dict(year=year, method=m, cat=r, pt_lo=lo, pt_hi=hi, msd_lo=a, msd_hi=b,
                                       **cell(R, r, lo, hi, a, b)))
                x = cell(R, r, lo, hi)
                fl, al = flat_alpha(R, r, lo, hi)
                n_all = sel(R["D"], "fail", lo, hi).sum()
                integ.append(dict(year=year, method=m, cat=r, pt_lo=lo, pt_hi=hi, **x, flat=fl, alpha=al,
                                  frac_of_fail_data=(x["n_data"] / n_all) if r.startswith("fail") and n_all else np.nan))
        del R; gc.collect()
        print(f"[{year}] {m} done", flush=True)
    for fn, rows in (("maps.csv", maps), ("msdeff.csv", msdeff), ("integrated.csv", integ)):
        with open(os.path.join(outdir, fn), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)


# ------------------------------------------------------------------ combine
def read(path):
    out = []
    for r in csv.DictReader(open(path)):
        for k, v in r.items():
            if k not in ("year", "method", "cat"):
                r[k] = float(v) if v not in ("", "nan") else np.nan
        out.append(r)
    return out


def signal_fail_fractions():
    """signal: fraction of the fail category kept by each lower cut, and trigger eff, 350-450 and >=450"""
    rows = []
    for y in YEARS:
        for s in T.SAMPLES:
            S = T.load_signal(y, s)
            if S is None:
                continue
            B, Tr = S["baseline"], S["current_OR"]
            for lo, hi in PT_RANGES:
                def yld(X, r):
                    m = X["sel"] & category(X, r) & (X["cand_pt"] >= lo) & (X["cand_pt"] < hi)
                    return X["w"][m].sum()
                yb_fail = yld(B, "fail"); yb_all = sum(yld(B, r) for r in ("fail", "pass_bb", "pass_cc"))
                for r in ["fail"] + list(FAIL_LOW):
                    rows.append(dict(year=y, sample=s, cat=r, pt_lo=lo, pt_hi=hi,
                                     frac_of_fail=yld(B, r) / yb_fail if yb_fail else np.nan,
                                     frac_of_all=yld(B, r) / yb_all if yb_all else np.nan,
                                     eff=yld(Tr, r) / yld(B, r) if yld(B, r) else np.nan))
    return rows


def fig_eff_vs_msd(msde, cols, outdir, fname):
    fig, axs = plt.subplots(2, len(YEARS), figsize=(3.2 * len(YEARS), 6), sharey=True, squeeze=False)
    for j, y in enumerate(YEARS):
        for i, (lo, hi) in enumerate(PT_RANGES):
            ax = axs[i][j]
            for r, col in cols.items():
                for kind, ls in (("eff_data", "-"), ("eff_mc", "--")):
                    p = [x for x in msde if x["year"] == y and x["method"] == "qcd_mu" and x["cat"] == r
                         and x["pt_lo"] == lo]
                    if not p:
                        continue
                    xc = [0.5 * (x["msd_lo"] + x["msd_hi"]) for x in p]
                    ax.plot(xc, [x[kind] for x in p], ls=ls, color=col, marker="o" if kind == "eff_data" else None,
                            ms=4, lw=1.6, label=(f"{r} " + ("data" if kind == "eff_data" else "MC")) if j == 0 and i == 0 else None)
            ax.set_ylim(0.3, 1.02); ax.grid(alpha=0.25)
            ax.set_title(f"{y}, cand. $p_T$ {lo}-{hi if hi < 1200 else ''}".rstrip("-") + (" GeV" if hi < 1200 else "+ GeV"), fontsize=9.5)
            if i == 1:
                ax.set_xlabel("candidate $m_{SD}$ [GeV]")
        axs[0][0].set_ylabel("OR efficiency (non-iso μ region)")
        axs[1][0].set_ylabel("OR efficiency (non-iso μ region)")
    axs[0][0].legend(fontsize=7, loc="lower right")
    fig.tight_layout(); fig.savefig(os.path.join(outdir, fname), dpi=150); plt.close(fig)


def fig_maps(outdir, cats, suffix, scheme):
    for y in ("2024", "2022EE"):
        mp = read(os.path.join(outdir, y, "maps.csv"))
        fig, axs = plt.subplots(2, len(cats), figsize=(3.3 * len(cats), 5.2), squeeze=False)
        for j, r in enumerate(cats):
            for i, what in enumerate(("sf", "diff")):
                ax = axs[i][j]
                Z = np.full((len(PT_BINS), len(MSD) - 1), np.nan)
                for x in mp:
                    if x["cat"] != r or x["method"] != "qcd_mu":
                        continue
                    pi = [b[0] for b in PT_BINS].index(int(x["pt_lo"])); mi = MSD.index(int(x["msd_lo"]))
                    if what == "sf":
                        Z[pi, mi] = x["sf"]
                    else:
                        t = [z for z in mp if z["method"] == "ttbar" and z["cat"] == r and z["pt_lo"] == x["pt_lo"]
                             and z["msd_lo"] == x["msd_lo"]]
                        Z[pi, mi] = abs(t[0]["sf"] - x["sf"]) if t else np.nan
                im = ax.imshow(Z, origin="lower", aspect="auto", cmap="RdBu_r" if what == "sf" else "Oranges",
                               vmin=0.8 if what == "sf" else 0, vmax=1.2 if what == "sf" else 0.25,
                               extent=[0, len(MSD) - 1, 0, len(PT_BINS)])
                for pi in range(len(PT_BINS)):
                    for mi in range(len(MSD) - 1):
                        if np.isfinite(Z[pi, mi]):
                            ax.text(mi + 0.5, pi + 0.5, f"{Z[pi, mi]:.2f}", ha="center", va="center", fontsize=7)
                ax.set_xticks(range(len(MSD)), MSD, fontsize=7); ax.set_yticks(range(len(PT_BINS) + 1), [350, 400, 450], fontsize=7)
                ax.set_title(f"{T.LABEL.get(r, r.replace('fail_ge0', 'fail, TXbbcc ≥ 0.'))}\n" +
                             ("SF (data/QCD, non-iso μ)" if what == "sf" else "|SF(ttbar) − SF(QCD μ)|"), fontsize=8.5)
                if j == 0:
                    ax.set_ylabel("candidate $p_T$ [GeV]", fontsize=8)
                if i == 1:
                    ax.set_xlabel("candidate $m_{SD}$ [GeV]", fontsize=8)
        fig.suptitle(f"{y}: trigger SF maps for a 350–450 GeV category ({scheme})", fontsize=11)
        fig.tight_layout(); fig.savefig(os.path.join(outdir, f"lowbin_maps{suffix}_{y}.png"), dpi=150); plt.close(fig)


def combine(outdir):
    matplotlib.rcdefaults()
    integ = sum((read(os.path.join(outdir, y, "integrated.csv")) for y in YEARS
                 if os.path.exists(os.path.join(outdir, y, "integrated.csv"))), [])
    msde = sum((read(os.path.join(outdir, y, "msdeff.csv")) for y in YEARS
                if os.path.exists(os.path.join(outdir, y, "msdeff.csv"))), [])
    sig = signal_fail_fractions()
    with open(os.path.join(outdir, "signal_fail_cuts.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(sig[0])); w.writeheader(); w.writerows(sig)

    # data OR efficiency vs candidate mSD (qcd_mu), 350-450 vs >=450, both schemes
    fig_eff_vs_msd(msde, {"fail": "#2a78d6", "fail_ge02": "#eb6834", "fail_ge04": "#1baf7a"}, outdir, "fail_eff_vs_msd.png")
    fig_eff_vs_msd(msde, {"txbb_lt04": "#2a78d6", "txbb_04to06": "#eb6834", "txbb_ge06": "#1baf7a"}, outdir, "txbb_eff_vs_msd.png")
    # SF maps 350-450 (qcd_mu nominal) and |ttbar - qcd_mu|, 2024 and 2022EE, both schemes
    fig_maps(outdir, ["fail", "fail_ge04", "pass_bb", "pass_cc"], "", "fail / pass-bb / pass-cc")
    fig_maps(outdir, ["txbb_lt04", "txbb_04to06", "txbb_ge06"], "_txbb", "TXbb bins")
    print(f"-> {outdir}/")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--years", default=",".join(YEARS))
    ap.add_argument("--outdir", default="figures_lowbin")
    ap.add_argument("--combine", action="store_true")
    ap.add_argument("--v14", action="store_true", help="2022-2023 from private-v14 (GloParT) records, see threshold_report.MUON_INPUTS")
    a = ap.parse_args()
    T.V14 = a.v14
    if a.combine:
        return combine(a.outdir)
    for y in a.years.split(","):
        measure(y, os.path.join(a.outdir, y))


if __name__ == "__main__":
    main()
