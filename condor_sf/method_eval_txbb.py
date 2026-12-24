"""Evaluation of the three trigger-SF methods in TXbb categories (< 0.4, 0.4-0.6,
>= 0.6) at the nominal threshold (candidate-jet pT 450-1200, leading-jet mSD in
the AN window): purity, uncertainties and further figures of merit.

Methods (as in threshold_report.py, whose loaders and SF definition are reused):
  ttbar      isolated muon, data / ttbar semilep MC   (ref_trig_study_pt300)
  qcd_mu     non-isolated muon, data / QCD mu-enr. MC (ref_trig_study_anti_pt300);
             nominal = pT-hat 170-300 bin dropped (as the >= 450 anti-iso SF),
             all-bins = variant
  qcd_dijet  dijet tag-and-probe, JetMET data / QCD-HT MC (dijet_tp)

Per (year, category, method):
  SF, data / MC statistical error, n(data), n_eff(MC), efficiencies
  purity      fraction of the MC denominator's process in the full MC mix, MC/data
              (muon regions: comp4_out from composition_txbb.py; dijet: all MC
              samples in dijet_tp normalised to the control-path L_eff)
  flavour     candidate-jet hadron flavour of the full MC mix (muon) / QCD (dijet,
              dijet_tp_flav) and the MC efficiency of b-like vs light probe jets
  systematics |1 - alpha| (reference-trigger correlation, MC)
              contamination: SF change if the MC denominator is the full MC mix
              MC variant: qcd_mu all pT-hat bins vs nominal
              reweighting: MC reweighted to the data (pT slice x TXbb) shape
              kinematic transfer: signal-weighted SF (pT slices weighted by the
              triggered ggF+VBF+VH yield) vs the inclusive SF
  diagnostics flatness (SF spread across TXbb sub-bins), turn-on fraction of the
              probes (450-550 GeV) vs signal
Outputs: <outdir>/method_eval.csv, composition_txbb.csv, *.png, summary.txt

Usage (coffea apptainer):  python3 method_eval_txbb.py [--years ...] [--outdir figures_method_eval]
"""
import argparse, collections, csv, glob, importlib, json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_argv, sys.argv = sys.argv, sys.argv[:1]  # scale_factor_2d has module-level argparse users
import scale_factor_2d as sf  # noqa: E402
import threshold_report as TR  # noqa: E402
import analyze_dijet_tp as AD  # noqa: E402
sys.argv = _argv
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from coffea import util  # noqa: E402

YEARS = TR.YEARS
CATS = TR.SCHEMES["txbb"]
LABEL = TR.LABEL
METHODS = TR.METHODS
MLABEL = {"ttbar": "ttbar (isolated μ)", "qcd_mu": "QCD (non-isolated μ)", "qcd_dijet": "QCD (dijet T&P)"}
COLOR, MARKER = TR.COLOR, TR.MARKER
# upper edge 1200: the analysis fits up to 1200 GeV (was 1000 until 2026-10-09).
# Purity / flavour (comp4) were produced in the 450-1000 window; 1000-1200 adds 1-3% of events.
LO, HI = 450, 1200
COMP_PT_MAX = 1000.0  # leading-jet pT window of the comp4 composition production
PT_SLICES = [(450, 500), (500, 550), (550, HI)]
FLAV = ("bb", "b", "cc", "c", "light")
# analysis luminosity per year (pb^-1), for the year average
AN_LUMI = {"2022": 7990.0, "2022EE": 26680.0, "2023": 17960.0, "2023BPix": 9680.0, "2024": 109950.0}
# MC normalisation of the muon composition: lumi of the SF production's data keys
MU_LUMI = {"2022": 7324.7, "2022EE": 26337.3, "2023": 12257.3, "2023BPix": 9516.3, "2024": 109950.0}
# dijet control path AK8PFJet230_SoftDropMass40 effective (prescaled) lumi, fb^-1
DJ_LEFF = {"2022": 0.1642, "2022EE": 0.2634, "2023": 0.1798, "2023BPix": 0.0952, "2024": 1.0926}
MU_GROUPS = [("ttbar semilep", ("TTtoLNu2Q",)), ("ttbar dilep", ("TTto2L2Nu",)),
             ("ttbar had", ("TTto4Q",)), ("single top", ("TW", "TbarW", "TBbar", "TbarB")),
             ("W+jets", ("WtoLNu",)), ("DY", ("DYto2Mu", "DYto2L")),
             ("VV", ("WW", "WZ", "ZZ")), ("QCD", ("QCD_MuEnriched",))]
DJ_GROUPS = [("QCD", ("QCD_HT",)), ("ttbar", ("TTto",)), ("W+jets", ("Wto2Q",)),
             ("Z+jets", ("Zto2Q",)), ("single top", ("TW", "TbarW", "TBbar", "TbarB")),
             ("VV", ("WW", "WZ", "ZZ"))]
# figure classes (process groups folded for the stacked bars)
PCLASS = [("ttbar", ("ttbar semilep", "ttbar dilep", "ttbar had", "ttbar")),
          ("single top", ("single top",)), ("V+jets", ("W+jets", "Z+jets", "DY")),
          ("VV", ("VV",)), ("QCD", ("QCD",))]
PCOLOR = {"ttbar": "#2a78d6", "single top": "#86b6ef", "V+jets": "#1baf7a", "VV": "#eda100",
          "QCD": "#eb6834"}
FCOLOR = {"bb": "#184f95", "b": "#5598e7", "cc": "#1baf7a", "c": "#8fd8bd", "light": "#bdbdb6"}
TARGET = {"ttbar": "ttbar semilep", "qcd_mu": "QCD", "qcd_dijet": "QCD"}
MODE = {"ttbar": "iso", "qcd_mu": "anti"}
DROP170 = {"PT_170to300"}


def grp(name, groups):
    for g, pre in groups:
        if name.startswith(pre):
            return g
    return None


def pt_mask(c, lo=LO, hi=HI):
    return (c["cand_pt"] >= lo) & (c["cand_pt"] < hi)


# ---------------------------------------------------------------- SF inputs
def load_muon(year, base, jobs, mc, drop=()):
    """threshold_report.load_muon with a choice of dropped QCD pT-hat bins."""
    os.environ.update(RTS_BASE=base, RTS_YEARS=year, RTS_JOBS=jobs)
    import analyze_ref_trigger_study as A
    A = importlib.reload(A)
    A.DROP_QCD_BINS = set(drop)
    Y = A.load_year(year)
    D, M = Y["data_all"], Y[mc]
    if D is None or M is None or not len(D["cand_pt"]) or not len(M["cand_pt"]):
        return None
    nn = len(sf.trigger_dict_periods[year])
    out = {}
    for k, c in (("D", D), ("M", M)):
        TR.add_txbb(c, year)
        out[k] = dict(c=c, w=c["weight"].astype(float),
                      base=(c["mu_pt"] > 55) & (c["lead_msd"] >= sf.MSD_MIN_AN)
                      & (c["lead_msd"] < sf.MSD_MAX_AN) & (c["cand_pt"] < HI),
                      ref=A.ref_any(c), sig=A.or_mask(c, nn))
    return out


def _djrec(c, year):
    TR.add_txbb(c, year)
    return dict(c=c, w=c["weight"].astype(float),
                base=(c["lead_msd"] >= sf.MSD_MIN_AN) & (c["lead_msd"] < sf.MSD_MAX_AN) & (c["cand_pt"] < HI),
                ref=c["ref"].astype(bool), sig=c["sig_bits"].astype(np.int64) > 0)


def load_dijet(year, base="dijet_tp", extra=()):
    """Data (JetMET) and every MC sample of dijet_tp/<year>, MC weight = xsec / sum genWeight
    (as analyze_dijet_tp.load), with a process-group index 'g'. Only events with
    candidate pT LO-HI and leading mSD in the AN window are kept (memory)."""
    cols = AD.COLS + list(extra)
    data, mc, sumw = {k: [] for k in cols}, {}, collections.Counter()
    for f in sorted(glob.glob(os.path.join(HERE, base, year, "*.coffea"))):
        o = util.load(f)
        for ds, c in o.items():
            if ds == "__meta__":
                continue
            cp, lm = np.asarray(c.get("cand_pt", [])), np.asarray(c.get("lead_msd", []))
            keep = (cp >= LO) & (cp < HI) & (lm >= sf.MSD_MIN_AN) & (lm < sf.MSD_MAX_AN)
            if AD.is_data(ds):
                if base == "dijet_tp":
                    for k in cols:
                        data[k].append(np.asarray(c.get(k, []))[keep])
                continue
            if grp(ds, DJ_GROUPS) is None:
                print(f"  [dijet {year}] skipping unknown dataset {ds}")
                continue
            mc.setdefault(ds, {k: [] for k in cols})
            sumw[ds] += float(c.get("_sumw", 0.0))
            for k in cols:
                mc[ds][k].append(np.asarray(c.get(k, []))[keep])
    names = [g for g, _ in DJ_GROUPS]
    parts = []
    for ds, c in mc.items():
        cc = {k: np.concatenate(v).astype(np.float64 if k == "weight" else np.float32) for k, v in c.items()}
        cc["weight"] = cc["weight"] * AD.xsec(ds) / sumw[ds]
        cc["g"] = np.full(len(cc["weight"]), names.index(grp(ds, DJ_GROUPS)), np.int8)
        parts.append(cc)
    M = {k: np.concatenate([p[k] for p in parts]) for k in cols + ["g"]} if parts else None
    D = ({k: np.concatenate(v).astype(np.float64 if k == "weight" else np.float32) for k, v in data.items()}
         if data["cand_pt"] else None)
    return D, M


def subset(c, m):
    return {k: v[m] for k, v in c.items()}


# ---------------------------------------------------------------- measurements
def dmask(R, cat, lo=LO, hi=HI):
    return R["base"] & R["ref"] & TR.category(R["c"], cat) & pt_mask(R["c"], lo, hi)


def measure(R, cat, lo=LO, hi=HI, w_mc=None):
    D, M = R["D"], R["M"]
    md, mm = dmask(D, cat, lo, hi), dmask(M, cat, lo, hi)
    wm = M["w"] if w_mc is None else w_mc
    ed, ede, nd = TR.weff(D["w"], md, D["sig"])
    em, eme, nm = TR.weff(wm, mm, M["sig"])
    ok = nd >= TR.MIN_N and nm >= TR.MIN_N and em > 0
    return dict(sf=ed / em if ok else np.nan, stat_data=ede / ed if ok else np.nan,
                stat_mc=eme / em if ok else np.nan, eff_data=ed, eff_mc=em, n_data=nd, neff_mc=nm)


def reweighted_sf(R, cat):
    """MC reweighted to the data shape in (candidate-pT slice x TXbb sub-bin)."""
    D, M = R["D"], R["M"]
    md, mm = dmask(D, cat), dmask(M, cat)
    e = TR.SUB[cat][1]
    edges = np.unique(np.concatenate([np.linspace(e[0], e[-1], 9), e]))
    w = M["w"].copy()
    nd_tot, sm_tot = md.sum(), w[mm].sum()
    if nd_tot == 0 or sm_tot <= 0:
        return np.nan
    for lo, hi in PT_SLICES:
        for a, b in zip(edges[:-1], edges[1:]):
            cd = md & pt_mask(D["c"], lo, hi) & (D["c"]["txbb"] >= a) & (D["c"]["txbb"] < b)
            cm = mm & pt_mask(M["c"], lo, hi) & (M["c"]["txbb"] >= a) & (M["c"]["txbb"] < b)
            sm = w[cm].sum()
            w[cm] = w[cm] * ((cd.sum() / nd_tot) / (sm / sm_tot)) if sm > 0 else 0.0
    return measure(R, cat, w_mc=w)["sf"]


_SIG = {}


def signal_weights(year, cat):
    """Triggered signal yield per pT slice (ggF, VBF, VH each normalised to its own
    >= 450 total, then summed), plus the signal turn-on fraction (450-550)."""
    sl, turn = collections.Counter(), []
    for s in TR.SAMPLES:
        if (year, s) not in _SIG:
            _SIG[(year, s)] = TR.load_signal(year, s)
        S = _SIG[(year, s)]
        if S is None:
            continue
        T = S["current_OR"]
        sel = (T["lead_msd"] >= sf.MSD_MIN_AN) & (T["lead_msd"] < sf.MSD_MAX_AN)  # TR's "sel" stops at 1000
        m = sel & TR.category(T, cat) & pt_mask(T)
        tot = T["w"][m].sum()
        if tot <= 0:
            continue
        for lo, hi in PT_SLICES:
            sl[(lo, hi)] += T["w"][m & pt_mask(T, lo, hi)].sum() / tot
        turn.append(T["w"][m & pt_mask(T, 450, 550)].sum() / tot)
    return sl, (np.mean(turn) if turn else np.nan)


def flavour_eff(c, w, den, sig, fl):
    """eff(b-like) / eff(all) and eff(light) / eff(all) in MC."""
    e_all = TR.weff(w, den, sig)[0]
    blike = fl["bb"] | fl["b"]
    e_b = TR.weff(w, den & blike, sig)[0]
    e_l = TR.weff(w, den & fl["light"], sig)[0]
    return e_b / e_all if e_all else np.nan, e_l / e_all if e_all else np.nan


def flav_masks(nb, nc):
    return {"bb": nb >= 2, "b": nb == 1, "cc": (nb == 0) & (nc >= 2), "c": (nb == 0) & (nc == 1),
            "light": (nb == 0) & (nc == 0)}


# ---------------------------------------------------------------- composition
def data_counts(year, region):
    """(N, N_pass) of the full SF production (as summarize_composition.py)."""
    o = util.load(os.path.join(HERE, f"sf_2d_{year}/output/sf_2d_{year}_Inclusive_{region}_ttbar_mu55_data.coffea"))

    def n(x, y):
        x, y = np.asarray(x), np.asarray(y)
        # COMP_PT_MAX, not sf.PT_MAX_AN: must match the window comp4 was produced in
        return int(((y >= sf.PT_MIN_AN) & (y < COMP_PT_MAX) & (x >= sf.MSD_MIN_AN) & (x < sf.MSD_MAX_AN)).sum())
    b, nu = o["Baseline"]["pt_vs_msd"], o["Numerator"]["pt_vs_msd"]
    return n(b["x"], b["y"]), n(nu["pass_x"], nu["pass_y"])


def comp_muon(year):
    """{mode: {cat: {"groups": {g: Counter}, "data": N}}} from comp4_out/<year>."""
    files = glob.glob(os.path.join(HERE, "comp4_out", year, "*.json"))
    if not files:
        return None
    samp, dsub = {}, {m: collections.Counter() for m in ("iso", "anti")}
    for f in files:
        d = json.load(open(f))
        if "sumw_all" not in d:
            continue
        if d["name"].startswith("data_"):
            for m in dsub:
                for r, v in d.get(m, {}).items():
                    dsub[m][r] += v["n"]
            continue
        s = samp.setdefault(d["name"], dict(xsec=d["xsec"], sumw_all=0.0,
                                            **{m: collections.defaultdict(collections.Counter) for m in dsub}))
        s["sumw_all"] += d["sumw_all"]
        for m in dsub:
            for r, v in d.get(m, {}).items():
                s[m][r].update(v)
    tag = ("fail", "pass_bb", "pass_cc")
    frac = sum(dsub["iso"][r] for r in tag) / sum(data_counts(year, r)[0] for r in tag)
    out = {}
    for m in dsub:
        out[m] = {}
        for r in CATS + list(tag):
            G = collections.defaultdict(collections.Counter)
            for name, s in samp.items():
                k = s["xsec"] * MU_LUMI[year] / s["sumw_all"]
                g = grp(name, MU_GROUPS)
                for key, v in s[m][r].items():
                    G[g][key] += v * (k * k if key == "sumw2" else 1.0 if key == "n" else k)
            out[m][r] = dict(groups=G, data=dsub[m][r] / frac)
    out["lumi_frac"] = frac
    return out


def comp_dijet(DM, year, cat):
    """Group yields (normalised to L_eff) and OR efficiency of the dijet SF selection."""
    D, M = DM
    md, mm = dmask(D, cat), dmask(M, cat)
    G = collections.defaultdict(collections.Counter)
    k = DJ_LEFF[year] * 1000.0
    for i, (g, _) in enumerate(DJ_GROUPS):
        m = mm & (M["c"]["g"] == i)
        G[g]["sumw"] = M["w"][m].sum() * k
        G[g]["sumw2"] = (M["w"][m] ** 2).sum() * k * k
        G[g]["pass_sumw"] = M["w"][m & M["sig"]].sum() * k
    return dict(groups=G, data=float(md.sum()))


def summarize_comp(C, target):
    G = C["groups"]
    tot = sum(v["sumw"] for v in G.values())
    if tot <= 0:
        return {}
    t = G[target]
    mix_eff = sum(v["pass_sumw"] for v in G.values()) / tot
    t_eff = t["pass_sumw"] / t["sumw"] if t["sumw"] else np.nan
    r = dict(purity=t["sumw"] / tot, mc_over_data=tot / C["data"] if C["data"] else np.nan,
             eff_mix=mix_eff, eff_target=t_eff, contam=t_eff / mix_eff - 1 if mix_eff else np.nan,
             top_frac=sum(G[g]["sumw"] for g in ("ttbar semilep", "ttbar dilep", "ttbar had", "ttbar", "single top")) / tot)
    if any(f"flav:{c}" in v for v in G.values() for c in FLAV):
        for c in FLAV:
            r[f"mixflav_{c}"] = sum(v[f"flav:{c}"] for v in G.values()) / tot
        if t["sumw"]:
            e_all = t["pass_sumw"] / t["sumw"]
            bl = t["flav:bb"] + t["flav:b"]
            r["eff_blike_rel"] = (t["flavpass:bb"] + t["flavpass:b"]) / bl / e_all if bl else np.nan
            r["eff_light_rel"] = t["flavpass:light"] / t["flav:light"] / e_all if t["flav:light"] else np.nan
            for c in FLAV:
                r[f"tgtflav_{c}"] = t[f"flav:{c}"] / t["sumw"]
    return r


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--years", default=",".join(YEARS))
    ap.add_argument("--outdir", default="figures_method_eval")
    ap.add_argument("--replot", action="store_true", help="figures + summary from the outdir csv files only")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    years = a.years.split(",")
    if a.replot:
        def rd(fn):
            out = []
            for r in csv.DictReader(open(os.path.join(a.outdir, fn))):
                for k, v in r.items():
                    try:
                        r[k] = float(v) if k not in ("year", "cat", "method", "group") else v
                    except ValueError:
                        r[k] = np.nan
                out.append(r)
            return out
        rows, crows = rd("method_eval.csv"), rd("composition_txbb.csv")
        for r in rows:
            if not np.isfinite(r.get("sf_mix", np.nan)):
                c = r.get("contam", np.nan)
                r["sf_mix"] = r["sf"] * (1 + c) if np.isfinite(c) else np.nan
        years = [y for y in years if any(r["year"] == y for r in rows)]
        make_figures(rows, crows, years, a.outdir)
        write_summary(rows, years, a.outdir)
        return
    rows, crows = [], []
    for y in years:
        print(f"===== {y}")
        CM = comp_muon(y)
        if CM:
            print(f"  muon composition data subset = {CM['lumi_frac']:.3f} of the SF data")
        DJ = load_dijet(y)
        DJF = load_dijet(y, base="dijet_tp_flav", extra=("nb", "nc"))[1]
        R = {"ttbar": load_muon(y, "ref_trig_study_pt300", "ref_trigger_study_jobs_iso_pt300.txt", "ttbar"),
             "qcd_mu": load_muon(y, "ref_trig_study_anti_pt300", "ref_trigger_study_jobs_anti_pt300_all.txt",
                                 "qcd", drop=DROP170)}
        Rv = {"qcd_mu": load_muon(y, "ref_trig_study_anti_pt300", "ref_trigger_study_jobs_anti_pt300_all.txt", "qcd")}
        if DJ[0] is not None and DJ[1] is not None:
            Dj, Mj = _djrec(DJ[0], y), _djrec(DJ[1], y)
            q = Mj["c"]["g"] == 0
            R["qcd_dijet"] = {"D": Dj, "M": {k: (v[q] if isinstance(v, np.ndarray) else subset(v, q))
                                             for k, v in Mj.items()}}
            Rv["qcd_dijet_all"] = {"D": Dj, "M": Mj}
        for m, v in R.items():
            print(f"  {m}: " + ("MISSING" if v is None else
                  f"data {int((v['D']['base'] & v['D']['ref']).sum())} / MC {int((v['M']['base'] & v['M']['ref']).sum())}"))
        for cat in CATS:
            sigsl, sig_turn = signal_weights(y, cat)
            for m in METHODS:
                Rm = R.get(m)
                if Rm is None:
                    continue
                x = measure(Rm, cat)
                row = dict(year=y, cat=cat, method=m, **x)
                row["alpha"] = TR.alpha(Rm, cat, LO, HI)
                row["flat"] = TR.flatness(Rm, cat, LO, HI)
                row["sf_rw"] = reweighted_sf(Rm, cat)
                sl = {s: measure(Rm, cat, *s) for s in PT_SLICES}
                for s, v in sl.items():
                    row[f"sf_{s[0]}"] = v["sf"]
                ks = [s for s in PT_SLICES if np.isfinite(sl[s]["sf"]) and sigsl.get(s, 0) > 0]
                ws = sum(sigsl[s] for s in ks)
                row["sf_sigw"] = sum(sigsl[s] * sl[s]["sf"] for s in ks) / ws if ws > 0 else np.nan
                row["turn_data"] = (dmask(Rm["D"], cat, 450, 550).sum() / max(dmask(Rm["D"], cat).sum(), 1))
                row["turn_signal"] = sig_turn
                # MC variants
                row["sf_variant"] = np.nan
                if m == "qcd_mu" and Rv["qcd_mu"] is not None:
                    row["sf_variant"] = measure(Rv["qcd_mu"], cat)["sf"]
                # composition / purity / flavour
                comp = {}
                if m in MODE and CM:
                    C = CM[MODE[m]][cat]
                    comp = summarize_comp(C, TARGET[m])
                    for g, v in C["groups"].items():
                        crows.append(dict(year=y, method=m, cat=cat, group=g, sumw=v["sumw"],
                                          err=np.sqrt(v["sumw2"]), pass_sumw=v["pass_sumw"], data=C["data"]))
                elif m == "qcd_dijet":
                    C = comp_dijet((Dj, Mj), y, cat)
                    comp = summarize_comp(C, "QCD")
                    comp["contam"] = measure(Rv["qcd_dijet_all"], cat)["sf"] / x["sf"] - 1 if x["sf"] > 0 else np.nan
                    for g, v in C["groups"].items():
                        crows.append(dict(year=y, method=m, cat=cat, group=g, sumw=v["sumw"],
                                          err=np.sqrt(v["sumw2"]), pass_sumw=v["pass_sumw"], data=C["data"]))
                    if DJF is not None:
                        F = _djrec(DJF, y)
                        den = dmask(F, cat)
                        fl = flav_masks(F["c"]["nb"], F["c"]["nc"])
                        tw = F["w"][den].sum()
                        for c in FLAV:
                            comp[f"tgtflav_{c}"] = F["w"][den & fl[c]].sum() / tw if tw > 0 else np.nan
                        comp["eff_blike_rel"], comp["eff_light_rel"] = flavour_eff(F["c"], F["w"], den, F["sig"], fl)
                row.update(comp)
                rows.append(row)
                print(f"  {cat:12s} {m:10s} SF {x['sf']:.4f}  stat {np.hypot(x['stat_data'], x['stat_mc']):.4f}"
                      f"  alpha {row['alpha']:.4f}  purity {comp.get('purity', np.nan):.3f}"
                      f"  contam {comp.get('contam', np.nan):+.4f}  rw {row['sf_rw']:.4f}  sigw {row['sf_sigw']:.4f}")
    # systematic components (relative)
    for r in rows:
        s = r["sf"]
        r["u_stat"] = np.hypot(r["stat_data"], r["stat_mc"])
        r["u_alpha"] = abs(1 - r["alpha"]) if np.isfinite(r["alpha"]) else np.nan
        r["u_contam"] = abs(r.get("contam", np.nan))
        r["u_variant"] = abs(r["sf_variant"] / s - 1) if np.isfinite(r["sf_variant"]) else 0.0
        r["u_rw"] = abs(r["sf_rw"] / s - 1)
        r["u_kin"] = abs(r["sf_sigw"] / s - 1)
        comps = [r[k] for k in ("u_stat", "u_alpha", "u_contam", "u_variant", "u_rw", "u_kin")]
        r["u_total"] = float(np.sqrt(np.nansum(np.square(comps))))
        # SF with the full MC mix as denominator: eff_data / eff_mix = SF * eff_target / eff_mix
        c = r.get("contam", np.nan)
        r["sf_mix"] = s * (1 + c) if c is not None and np.isfinite(c) else np.nan
    keys = sorted({k for r in rows for k in r}, key=lambda k: (list(rows[0]).index(k) if k in rows[0] else 999, k))
    with open(os.path.join(a.outdir, "method_eval.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(rows)
    if crows:
        with open(os.path.join(a.outdir, "composition_txbb.csv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(crows[0])); w.writeheader(); w.writerows(crows)
    make_figures(rows, crows, years, a.outdir)
    write_summary(rows, years, a.outdir)
    print(f"-> {a.outdir}/")


# ---------------------------------------------------------------- year average
UCOMP = [("u_stat", "statistical"), ("u_alpha", "|1-α| (ref. correlation)"),
         ("u_contam", "contamination"), ("u_variant", "MC variant"),
         ("u_rw", "TXbb/pT reweighting"), ("u_kin", "kinematic transfer"), ("u_total", "total")]


def lumi_avg(rows, years, cat, m, key):
    v = [(AN_LUMI[r["year"]], r.get(key, np.nan)) for r in rows
         if r["cat"] == cat and r["method"] == m and r["year"] in years]
    v = [(l, x) for l, x in v if x is not None and np.isfinite(x)]
    return sum(l * x for l, x in v) / sum(l for l, _ in v) if v else np.nan


def write_summary(rows, years, outdir):
    L = []
    for cat in CATS:
        L.append(f"\n=== {LABEL[cat]}  (lumi-weighted over {', '.join(years)})")
        L.append(f"{'metric':32s}" + "".join(f"{MLABEL[m]:>24s}" for m in METHODS))
        for key, lab in [("sf", "SF"), ("sf_mix", "SF, full-MC-mix denominator"), ("n_data", "data events (sum)"), ("purity", "purity (MC denom. process)"),
                         ("top_frac", "top fraction"), ("mc_over_data", "MC/data"),
                         ("tgtflav_bb", "target MC: bb frac"), ("tgtflav_b", "target MC: b frac"),
                         ("tgtflav_light", "target MC: light frac"), ("eff_blike_rel", "eff(b-like)/eff(all)"),
                         ("eff_light_rel", "eff(light)/eff(all)"), ("eff_data", "data OR eff"),
                         ("sf_450", "SF 450-500"), ("sf_550", f"SF 550-{HI}"),
                         ("flat", "flatness (TXbb sub-bins)"), ("turn_data", "probes in 450-550"),
                         ("turn_signal", "signal in 450-550")] + UCOMP:
            vals = []
            for m in METHODS:
                if key == "n_data":
                    vals.append(sum(r["n_data"] for r in rows if r["cat"] == cat and r["method"] == m))
                else:
                    vals.append(lumi_avg(rows, years, cat, m, key))
            fmt = (lambda v: f"{v:24.0f}") if key == "n_data" else (
                (lambda v: f"{100 * v:23.2f}%") if key.startswith("u_") else (lambda v: f"{v:24.4f}"))
            L.append(f"{lab:32s}" + "".join(fmt(v) for v in vals))
        L.append("per year: SF ± total (rel.)")
        for y in years:
            L.append(f"  {y:9s}" + "".join(
                f"{r['sf']:>14.4f} ± {100 * r['u_total']:4.1f}%" for m in METHODS for r in rows
                if r["year"] == y and r["cat"] == cat and r["method"] == m))
    open(os.path.join(outdir, "summary.txt"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


# ---------------------------------------------------------------- figures
def _style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", alpha=0.25)


def make_figures(rows, crows, years, outdir):
    matplotlib.rcdefaults()  # scale_factor_2d installs the mplhep CMS style globally
    plt.rcParams.update({"font.size": 10, "axes.titleweight": "bold"})
    ny = f"{len(years)} years" if len(years) > 1 else years[0]
    # 1. purity: stacked process fractions, years summed
    fig, axs = plt.subplots(1, 3, figsize=(13, 4.2), sharey=True)
    for j, m in enumerate(METHODS):
        ax = axs[j]
        for i, cat in enumerate(CATS):
            G = collections.Counter()
            for r in crows:
                if r["method"] == m and r["cat"] == cat and r["year"] in years:
                    for pc, members in PCLASS:
                        if r["group"] in members:
                            G[pc] += r["sumw"]
            tot = sum(G.values())
            bottom = 0.0
            for pc, _ in PCLASS:
                f = G[pc] / tot if tot else 0
                ax.bar(i, f, bottom=bottom, color=PCOLOR[pc], width=0.62, edgecolor="white", linewidth=1.5,
                       label=pc if (j == 0 and i == 0) else None)
                if f > 0.06:
                    ax.text(i, bottom + f / 2, f"{f:.0%}", ha="center", va="center", fontsize=8,
                            color="white" if pc in ("ttbar", "QCD") else "#222")
                bottom += f
        ax.set_xticks(range(3)); ax.set_xticklabels([LABEL[c] for c in CATS], fontsize=9)
        ax.set_title(MLABEL[m], fontsize=11); ax.set_ylim(0, 1); _style(ax)
    axs[0].set_ylabel(f"fraction of MC yield\n({ny}, AN window, pT < 1000)")
    fig.legend(loc="upper center", ncol=5, fontsize=9, frameon=False, bbox_to_anchor=(0.5, 1.02))
    fig.tight_layout(rect=(0, 0, 1, 0.93)); fig.savefig(os.path.join(outdir, "purity_txbb.png"), dpi=150); plt.close(fig)

    # 2. flavour of the MC denominator's probe jets (+ the full mix for the muon methods)
    fig, axs = plt.subplots(1, 3, figsize=(13, 4.2), sharey=True)
    for j, m in enumerate(METHODS):
        ax = axs[j]
        for i, cat in enumerate(CATS):
            bottom = 0.0
            for c in FLAV:
                f = lumi_avg(rows, years, cat, m, f"tgtflav_{c}")
                f = 0 if not np.isfinite(f) else f
                ax.bar(i, f, bottom=bottom, color=FCOLOR[c], width=0.62, edgecolor="white", linewidth=1.5,
                       label=c if (j == 0 and i == 0) else None)
                if f > 0.06:
                    ax.text(i, bottom + f / 2, f"{f:.0%}", ha="center", va="center", fontsize=8,
                            color="white" if c in ("bb", "b") else "#222")
                bottom += f
        ax.set_xticks(range(3)); ax.set_xticklabels([LABEL[c] for c in CATS], fontsize=9)
        ax.set_title(f"{MLABEL[m]}: {TARGET[m]} MC", fontsize=10); ax.set_ylim(0, 1); _style(ax)
    axs[0].set_ylabel(f"candidate-jet flavour fraction\n(lumi-weighted, {ny})")
    fig.legend(loc="upper center", ncol=5, fontsize=9, frameon=False, bbox_to_anchor=(0.5, 1.02))
    fig.tight_layout(rect=(0, 0, 1, 0.93)); fig.savefig(os.path.join(outdir, "flavour_txbb.png"), dpi=150); plt.close(fig)

    # 3. SF per year: thick = stat, thin = total
    fig, axs = plt.subplots(1, 3, figsize=(13, 4.2), sharey=True)
    for j, cat in enumerate(CATS):
        ax = axs[j]
        for k, m in enumerate(METHODS):
            sel = [r for y in years for r in rows if r["year"] == y and r["cat"] == cat and r["method"] == m]
            xs = np.array([years.index(r["year"]) for r in sel]) + (k - 1) * 0.2
            s = np.array([r["sf"] for r in sel])
            ax.errorbar(xs, s, yerr=s * np.array([r["u_total"] for r in sel]), fmt="none",
                        ecolor=COLOR[m], elinewidth=1, capsize=3)
            ax.errorbar(xs, s, yerr=s * np.array([r["u_stat"] for r in sel]), fmt=MARKER[m], color=COLOR[m],
                        ms=6, elinewidth=2.5, capsize=0, label=MLABEL[m])
            ax.plot(xs, [r.get("sf_mix", np.nan) for r in sel], MARKER[m], mfc="none", mec=COLOR[m], ms=7, mew=1.3,
                    label=f"{MLABEL[m]}, full-MC-mix denom." if j == 0 and m != "qcd_dijet" else None)
        ax.axhline(1, color="#888", lw=0.8, ls="--")
        ax.set_xticks(range(len(years))); ax.set_xticklabels(years, fontsize=9)
        ax.set_title(LABEL[cat], fontsize=11); _style(ax)
    axs[0].set_ylabel(f"trigger SF (cand. pT {LO}-{HI})\nthick: stat., thin: total")
    axs[0].legend(fontsize=8, loc="lower right")
    fig.tight_layout(); fig.savefig(os.path.join(outdir, "sf_years_txbb.png"), dpi=150); plt.close(fig)

    # 4. uncertainty breakdown, lumi-weighted
    fig, axs = plt.subplots(1, 3, figsize=(13, 4.4), sharey=True)
    for j, cat in enumerate(CATS):
        ax = axs[j]
        for k, m in enumerate(METHODS):
            v = [100 * lumi_avg(rows, years, cat, m, key) for key, _ in UCOMP]
            ax.bar(np.arange(len(UCOMP)) + (k - 1) * 0.27, v, width=0.25, color=COLOR[m],
                   label=MLABEL[m] if j == 0 else None)
        ax.set_xticks(range(len(UCOMP))); ax.set_xticklabels([lab for _, lab in UCOMP], rotation=35, ha="right", fontsize=8)
        ax.set_title(LABEL[cat], fontsize=11); ax.set_yscale("log"); ax.set_ylim(0.01, 30); _style(ax)
    axs[0].set_ylabel(f"relative uncertainty on SF [%]\n(lumi-weighted, {ny})")
    axs[0].legend(fontsize=8, loc="upper left")
    fig.tight_layout(); fig.savefig(os.path.join(outdir, "uncertainties_txbb.png"), dpi=150); plt.close(fig)


if __name__ == "__main__":
    main()
