"""Re-evaluate lowering the candidate-jet pT threshold (450 -> 350 / 300 GeV)
with the trigger SF measured in the QCD-enriched (anti-isolated muon) region.

Inputs: the _mu55anti_pt300 production (baseline candidate pT > 300), merged:
  data  sf_2d_<Y>_Inclusive_<R>_ttbar_mu55anti_pt300_data.coffea
  QCD   sf_2d_<Y>_Inclusive_<R>_qcd_muenriched_mu55anti_pt300_allbins_mc.coffea
        (all pT-hat bins incl. 120-170 and 170-300: below 450 they are physics,
         not the noise they were at the 450 baseline)
  ttbar sf_2d_<Y>_Inclusive_<R>_ttbar_mu55anti_pt300_mc.coffea
and, for the >=450 consistency check, the 450-baseline _mu55anti outputs.

Per year and region it reports, inside the mSD window:
  * SF = eff(data)/eff(QCD) (and data/ttbar) in leading-jet pT slices
  * the SF above each candidate threshold (300 / 350 / 450)
  * the TXbb flatness of the SF in each slice: max-min over TXbb bins with
    enough events -- the property that ruled out 350 with the top-dominated SF

Usage (coffea apptainer):
    python3 threshold_antiiso.py --years 2024 [--fig out.png]
"""
import argparse, os
import numpy as np
from coffea import util
import scale_factor_2d as sf
import mc_weights as mw

VAR = "pt_vs_msd"
PATH = "sf_2d_{y}/output/sf_2d_{y}_Inclusive_{r}_{s}.coffea"
SAMPLES = {"d": "ttbar_mu55anti_pt300_data", "q": "qcd_muenriched_mu55anti_pt300_allbins_mc",
           "t": "ttbar_mu55anti_pt300_mc"}
REF450 = {"d": "ttbar_mu55anti_data", "q": "qcd_muenriched_mu55anti_noPT170_mc"}
SLICES = [(300, 350), (350, 400), (400, 450), (450, 500), (500, 550), (550, 600), (600, 700), (700, 1000)]
THRESH = [300, 350, 400, 450]
BB = np.array([0, .2, .4, .6, .8, .9, 1.0 + 1e-9])
REGIONS = ("fail", "pass_bb", "pass_cc")
MIN_N = 30


def cols(o):
    b, n = o["Baseline"][VAR], o["Numerator"][VAR]
    bx, px = np.asarray(b["x"], float), np.asarray(n["pass_x"], float)
    B = dict(msd=bx, pt=np.asarray(b["y"], float), bb=np.asarray(b["score_bb"], float))
    P = dict(msd=px, pt=np.asarray(n["pass_y"], float), bb=np.asarray(n["pass_score_bb"], float))
    wb, wp = mw.den_weights(b, bx), mw.num_weights(n, px)
    B["w"] = np.ones_like(bx) if wb is None else np.asarray(wb, float)
    P["w"] = np.ones_like(px) if wp is None else np.asarray(wp, float)
    return B, P


def eff(B, P, lo, hi, var=None, edges=None):
    """(eff, err, n_eff) in lo <= pT < hi and the mSD window; optionally binned in `var`."""
    def m(d):
        return ((d["pt"] >= lo) & (d["pt"] < hi)
                & (d["msd"] >= sf.MSD_MIN_AN) & (d["msd"] < sf.MSD_MAX_AN))
    mb, mp = m(B), m(P)
    if var is None:
        v_b, v_p, e = np.zeros(mb.sum()), np.zeros(mp.sum()), np.array([-1., 1.])
    else:
        v_b, v_p, e = B[var][mb], P[var][mp], edges
    sb = np.histogram(v_b, e, weights=B["w"][mb])[0]
    s2 = np.histogram(v_b, e, weights=B["w"][mb] ** 2)[0]
    sp = np.histogram(v_p, e, weights=P["w"][mp])[0]
    k, n = mw.binomial_inputs(sp, sb, s2)
    ef, u = sf.binomial_eff_err(k, n)
    return np.asarray(ef, float), np.asarray(u, float), np.asarray(n, float)


def ratio(a, b):
    with np.errstate(all="ignore"):
        s = a[0] / b[0]
        return s, s * np.sqrt((a[1] / a[0]) ** 2 + (b[1] / b[0]) ** 2)


def analyse(y, r):
    paths = {k: PATH.format(y=y, r=r, s=v) for k, v in SAMPLES.items()}
    if not all(os.path.exists(p) for p in paths.values()):
        return None
    S = {k: cols(util.load(p)) for k, p in paths.items()}
    res = {"slices": [], "thresh": [], "check": None}
    for lo, hi in SLICES:
        E = {k: eff(*S[k], lo, hi) for k in S}
        s, u = ratio(E["d"], E["q"]); st, ut = ratio(E["d"], E["t"])
        # TXbb flatness of data/QCD inside the slice
        Eb = {k: eff(*S[k], lo, hi, "bb", BB) for k in ("d", "q")}
        sb, ub = ratio(Eb["d"], Eb["q"])
        ok = (Eb["d"][2] >= MIN_N) & (Eb["q"][2] >= MIN_N) & np.isfinite(sb)
        spread = float(sb[ok].max() - sb[ok].min()) if ok.sum() >= 2 else np.nan
        res["slices"].append(dict(lo=lo, hi=hi, eff_d=E["d"][0][0], eff_q=E["q"][0][0],
                                  sf=s[0], sfe=u[0], sf_t=st[0], sf_te=ut[0], n_d=E["d"][2][0],
                                  bb_spread=spread, bb_n=int(ok.sum())))
    for t in THRESH:
        E = {k: eff(*S[k], t, 1000.) for k in ("d", "q", "t")}
        s, u = ratio(E["d"], E["q"])
        res["thresh"].append(dict(thr=t, eff_d=E["d"][0][0], eff_q=E["q"][0][0], sf=s[0], sfe=u[0]))
    ref = {k: PATH.format(y=y, r=r, s=v) for k, v in REF450.items()}
    if all(os.path.exists(p) for p in ref.values()):
        R = {k: cols(util.load(p)) for k, p in ref.items()}
        s, u = ratio(eff(*R["d"], 450., 1000.), eff(*R["q"], 450., 1000.))
        res["check"] = (s[0], u[0])
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--years", default="2022,2022EE,2023,2023BPix,2024")
    ap.add_argument("--fig", default=None)
    a = ap.parse_args()
    allres = {}
    for y in a.years.split(","):
        for r in REGIONS:
            res = analyse(y, r)
            if res is None:
                print(f"[{y} {r}] inputs missing"); continue
            allres[(y, r)] = res
            print(f"\n======== {y} {r}")
            print(f"  {'pT slice':>10} {'eff data':>9} {'eff QCD':>8} {'SF data/QCD':>15} {'SF data/tt':>15} {'TXbb spread':>12}")
            for d in res["slices"]:
                print(f"  {d['lo']:>4}-{d['hi']:<5} {d['eff_d']:9.4f} {d['eff_q']:8.4f} "
                      f"{d['sf']:8.4f}±{d['sfe']:.4f} {d['sf_t']:8.4f}±{d['sf_te']:.4f} "
                      f"{d['bb_spread']:9.3f} ({d['bb_n']})")
            print("  above threshold:  " + "   ".join(
                f">={d['thr']}: {d['sf']:.4f}±{d['sfe']:.4f} (eff data {d['eff_d']:.3f})" for d in res["thresh"]))
            if res["check"]:
                print(f"  check: >=450 from the 450-baseline production {res['check'][0]:.4f}±{res['check'][1]:.4f}")
    if a.fig and allres:
        make_fig(allres, a.fig)


def make_fig(allres, out):
    import matplotlib
    matplotlib.use("Agg")
    matplotlib.rcdefaults()
    import matplotlib.pyplot as plt
    years = sorted({y for y, _ in allres}, key=["2022", "2022EE", "2023", "2023BPix", "2024"].index)
    cmap = dict(zip(["2022", "2022EE", "2023", "2023BPix", "2024"],
                    ["#1f4e9c", "#5b8fd6", "#e8a33d", "#b0701c", "#d62728"]))
    fig, axes = plt.subplots(2, 3, figsize=(13, 6.4), sharex=True,
                             gridspec_kw=dict(height_ratios=[1.4, 1], hspace=0.08, wspace=0.08))
    for j, r in enumerate(REGIONS):
        ax, bx = axes[0][j], axes[1][j]
        for k, y in enumerate(years):
            if (y, r) not in allres:
                continue
            sl = allres[(y, r)]["slices"]
            x = np.array([0.5 * (d["lo"] + d["hi"]) for d in sl]) + (k - 2) * 4
            ax.errorbar(x, [d["sf"] for d in sl], yerr=[d["sfe"] for d in sl], fmt="o-", ms=3.5,
                        lw=1, color=cmap[y], label=y)
            bx.plot(x, [d["bb_spread"] for d in sl], "s-", ms=3.5, lw=1, color=cmap[y])
        for a_ in (ax, bx):
            a_.axvline(450, color="gray", ls=":", lw=1); a_.axvline(350, color="gray", ls=":", lw=1)
            a_.grid(alpha=0.3)
        ax.axhline(1, color="k", ls="--", lw=0.8); ax.set_ylim(0.8, 1.04)
        ax.set_title({"fail": "fail", "pass_bb": "pass-bb", "pass_cc": "pass-cc"}[r])
        bx.set_ylim(0, 0.25); bx.set_xlabel("leading-jet $p_T$ [GeV]")
        if j:
            ax.tick_params(labelleft=False); bx.tick_params(labelleft=False)
    axes[0][0].set_ylabel("SF = data / QCD (QCD-enriched)")
    axes[1][0].set_ylabel("SF spread across TX$_{bb}$")
    axes[0][0].legend(fontsize=8, loc="lower right")
    fig.savefig(out, dpi=170, bbox_inches="tight"); print(f"-> {out}")


if __name__ == "__main__":
    main()
