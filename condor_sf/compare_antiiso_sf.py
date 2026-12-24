"""Trigger SF in the QCD-enriched (anti-isolated muon) region vs the nominal one.

For each region of one year (--year, default 2024) (fail / pass_bb / pass_cc):
  nominal   data_mu55     / ttbar_mu55            (the AN measurement)
            data_mu55     / QCD_mu55_noPT170
  QCD-enr.  data_mu55anti / QCD_mu55anti_noPT170  (the natural pairing here)
            data_mu55anti / ttbar_mu55anti
integrated over the AN window, then in bins of candidate pT and of TXbb, with
the pull of the QCD-enriched SF against the nominal one.

Usage (coffea apptainer):  python3 compare_antiiso_sf.py [--regions fail,pass_cc]
                           [--fig out.png]   # SF vs pT and vs TXbb, one column per region
"""
import argparse, os
import numpy as np
from coffea import util
import scale_factor_2d as sf
import mc_weights as mw

VAR = "pt_vs_msd"
OUT = "sf_2d_{y}/output/sf_2d_{y}_Inclusive_{r}_{s}.coffea"
PT_EDGES = np.array([450, 500, 550, 600, 700, 850, 1000.])
BB_EDGES = np.array([0, .4, .6, .8, .9, 1.0 + 1e-9])


def cols(o):
    """(baseline, pass) column dicts with weights; unit weights for data/ttbar."""
    b, n = o["Baseline"][VAR], o["Numerator"][VAR]
    bx = np.asarray(b["x"], float); px = np.asarray(n["pass_x"], float)
    B = dict(msd=bx, pt=np.asarray(b["y"], float), bb=np.asarray(b["score_bb"], float))
    P = dict(msd=px, pt=np.asarray(n["pass_y"], float), bb=np.asarray(n["pass_score_bb"], float))
    wb, wp = mw.den_weights(b, bx), mw.num_weights(n, px)
    B["w"] = np.ones_like(bx) if wb is None else np.asarray(wb, float)
    P["w"] = np.ones_like(px) if wp is None else np.asarray(wp, float)
    return B, P


def eff(B, P, var, edges):
    """Efficiency and error per bin of `var`, inside the AN (pT, mSD) window."""
    def win(d):
        return ((d["pt"] >= sf.PT_MIN_AN) & (d["pt"] < sf.PT_MAX_AN)
                & (d["msd"] >= sf.MSD_MIN_AN) & (d["msd"] < sf.MSD_MAX_AN))
    mb, mp = win(B), win(P)
    sb = np.histogram(B[var][mb], edges, weights=B["w"][mb])[0]
    s2 = np.histogram(B[var][mb], edges, weights=B["w"][mb] ** 2)[0]
    sp = np.histogram(P[var][mp], edges, weights=P["w"][mp])[0]
    k, n = mw.binomial_inputs(sp, sb, s2)
    e, u = sf.binomial_eff_err(k, n)
    return np.asarray(e, float), np.asarray(u, float), n


def ratio(d, m):
    e1, u1, _ = d; e2, u2, _ = m
    with np.errstate(all="ignore"):
        s = e1 / e2
        return s, s * np.sqrt((u1 / e1) ** 2 + (u2 / e2) ** 2)


SERIES = [("nt", "nd", "nominal: data / $t\\bar{t}$ (AN)", "#1f4e9c", "o"),
          ("nq", "nd", "nominal: data / QCD", "#8fb3e8", "s"),
          ("aq", "ad", "QCD-enriched: data / QCD", "#d62728", "o"),
          ("at", "ad", "QCD-enriched: data / $t\\bar{t}$", "#f2a0a0", "s")]
RLAB = {"fail": "fail", "pass_bb": "pass-bb", "pass_cc": "pass-cc"}


def make_fig(results, out, rows=("pt", "bb"), year="2024"):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    # scale_factor_2d imports mplhep's CMS style (huge fonts); this figure is for slides
    matplotlib.rcdefaults()
    regs = [r for r in RLAB if r in results]
    spec = {"pt": (PT_EDGES, "candidate $p_T$ [GeV]"), "bb": (BB_EDGES, "TX$_{bb}$")}
    fig, axes = plt.subplots(len(rows), len(regs), figsize=(4.4 * len(regs), 3.3 * len(rows)),
                             squeeze=False, gridspec_kw=dict(hspace=0.32, wspace=0.08))
    for j, r in enumerate(regs):
        for i, var in enumerate(rows):
            edges, xl = spec[var]
            ax = axes[i][j]; E = results[r][var]
            x = 0.5 * (edges[1:] + edges[:-1]); xe = 0.5 * np.diff(edges)
            for k, (m, d, lab, c, mk) in enumerate(SERIES):
                s, u = ratio(E[d], E[m])
                ok = (E[d][2] >= 20) & np.isfinite(s)
                off = (k - 1.5) * 0.12 * xe
                ax.errorbar(x[ok] + off[ok], s[ok], yerr=u[ok], xerr=None, fmt=mk, ms=4,
                            color=c, lw=1.1, capsize=0, label=lab if (i == 0 and j == 0) else None)
            ax.axhline(1, color="k", ls="--", lw=0.8)
            ax.set_ylim(0.955, 1.015); ax.grid(alpha=0.3); ax.set_xlabel(xl)
            ax.set_xlim(edges[0], min(edges[-1], 1000 if var == "pt" else 1))
            if j:
                ax.tick_params(labelleft=False)
            else:
                ax.set_ylabel("trigger SF")
            if i == 0:
                ax.set_title(f"{year} {RLAB[r]}", fontsize=11)
    axes[0][0].legend(fontsize=7.5, loc="lower right", framealpha=0.9)
    fig.savefig(out, dpi=170, bbox_inches="tight")
    print(f"-> {out}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", default="2024")
    ap.add_argument("--regions", default="fail,pass_bb,pass_cc")
    ap.add_argument("--fig", default=None)
    ap.add_argument("--rows", default="pt,bb", help="which rows to draw: pt, bb or both")
    a = ap.parse_args()
    results = {}
    for r in a.regions.split(","):
        need = {"nd": "ttbar_mu55_data", "nt": "ttbar_mu55_mc", "nq": "qcd_muenriched_mu55_noPT170_mc",
                "ad": "ttbar_mu55anti_data", "at": "ttbar_mu55anti_mc",
                "aq": "qcd_muenriched_mu55anti_noPT170_mc"}
        paths = {k: OUT.format(y=a.year, r=r, s=v) for k, v in need.items()}
        miss = [p for p in paths.values() if not os.path.exists(p)]
        if miss:
            print(f"[{r}] missing {miss}"); continue
        S = {k: cols(util.load(p)) for k, p in paths.items()}
        results[r] = {"pt": {k: eff(*S[k], "pt", PT_EDGES) for k in S},
                      "bb": {k: eff(*S[k], "bb", BB_EDGES) for k in S}}
        print(f"\n================ {a.year} {r}")
        for var, edges, lab in (("pt", np.array([sf.PT_MIN_AN, sf.PT_MAX_AN]), "integrated"),
                                ("pt", PT_EDGES, "candidate pT"), ("bb", BB_EDGES, "TXbb")):
            E = {k: eff(*S[k], var, edges) for k in S}
            s_nt, u_nt = ratio(E["nd"], E["nt"]); s_nq, u_nq = ratio(E["nd"], E["nq"])
            s_aq, u_aq = ratio(E["ad"], E["aq"]); s_at, u_at = ratio(E["ad"], E["at"])
            print(f"  -- {lab}")
            print(f"  {'bin':>12} {'eff data nom':>13} {'eff data QCD-enr':>17} | "
                  f"{'SF nom (tt)':>14} {'SF nom (QCD)':>14} | {'SF QCD-enr (QCD)':>17} {'(tt)':>14} | pull vs nom(tt)")
            for i in range(len(edges) - 1):
                if E["ad"][2][i] < 20 or E["nd"][2][i] < 20:
                    continue
                pull = (s_aq[i] - s_nt[i]) / np.hypot(u_aq[i], u_nt[i])
                f = lambda s, u: f"{s:.4f}±{u:.4f}"  # noqa: E731
                print(f"  {f'{edges[i]:g}-{min(edges[i + 1], 1000):g}':>12} {E['nd'][0][i]:>13.4f} {E['ad'][0][i]:>17.4f} | "
                      f"{f(s_nt[i], u_nt[i]):>14} {f(s_nq[i], u_nq[i]):>14} | {f(s_aq[i], u_aq[i]):>17} "
                      f"{f(s_at[i], u_at[i]):>14} | {pull:+.1f}")
    if a.fig and results:
        make_fig(results, a.fig, rows=tuple(a.rows.split(",")), year=a.year)


if __name__ == "__main__":
    main()
