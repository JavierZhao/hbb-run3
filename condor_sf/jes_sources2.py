"""Nominal (QCD mu-enriched) trigger SF with the simulated jet pT shifted by each regrouped JES source of the analysis.
jes_sources.py <year> lo|hi -> figures_jec/jes_sources_<year>_<lo|hi>.csv ; SF(source up) = eff_data / eff_MC(pT x (1 + unc)).
The records have no jet eta: it is drawn per event from the 2024 QCD skim (figures_jec/candidate_eta_qcd2024.npz).
350-450: candidate-jet pT (lowbin_maps.py). 450-1200: AN selection (candidate pT > 450, leading-jet pT and mSD, no PT_170to300)."""
import csv, sys, numpy as np, correctionlib
year, part = sys.argv[1:3]; sys.argv = sys.argv[:1]
import threshold_report as T, lowbin_maps as LM, analyze_ref_trigger_study as A0, scale_factor_2d as sf
J = "/cvmfs/cms-griddata.cern.ch/cat/metadata/JME/"
F, TAG = {"2022": ("Run3-22CDSep23-Summer22-NanoAODv12", "Summer22_22Sep2023_V4"), "2022EE": ("Run3-22EFGSep23-Summer22EE-NanoAODv12", "Summer22EE_22Sep2023_V4"),
          "2023": ("Run3-23CSep23-Summer23-NanoAODv12", "Summer23Prompt23_V4"), "2023BPix": ("Run3-23DSep23-Summer23BPix-NanoAODv12", "Summer23BPixPrompt23_V4"),
          "2024": ("Run3-24CDEReprocessingFGHIPrompt-Summer24-NanoAODv15", "Summer24Prompt24_V5")}[year]
cs = correctionlib.CorrectionSet.from_file(J + F + "/latest/fatJet_jerc.json.gz"); y4 = year[:4]
SRC = {f"JESRegrouped{s}": f"Regrouped_{s}" for s in ("FlavorQCD", "RelativeBal", "Absolute", "BBEC1", "EC2", "HF")}
SRC.update({f"JESRegrouped{s}{y4}": f"Regrouped_{s}_{year}" for s in ("RelativeSample", "Absolute", "BBEC1", "EC2", "HF")}); SRC["JES"] = "Total"
q = list(T.MUON_INPUTS["qcd_mu"])
if year == "2024": q[0], q[1] = "ref_trig_study_anti_pt300_jec", "jobs_jec2024_anti_all.txt"
else: T.V14 = True; q[4], q[5] = "ref_trigger_study_jobs_anti_pt300_v14_all.txt", True
T.MUON_INPUTS["qcd_mu"] = tuple(q)
if part == "hi":
    def _load(y, base, jobs, extra_cols=()):  # as T._load_rts, without PT_170to300
        import importlib, os
        os.environ.update(RTS_BASE=base, RTS_YEARS=y, RTS_JOBS=jobs); A = importlib.reload(A0); A.COLS += [x for x in extra_cols if x not in A.COLS]
        A.DROP_QCD_BINS = {"PT_170to300"}; return A, A.load_year(y)
    T._load_rts = _load
R = LM.load(year, "qcd_mu"); nn = len(sf.trigger_dict_periods[year]); rng = np.random.default_rng(20261223); E = np.load("figures_jec/candidate_eta_qcd2024.npz")
c = R["M"]["c"]; pt0, lp0 = c["cand_pt"].astype(float), c["lead_pt"].astype(float); n = len(pt0)
eta = np.where(pt0 < 450, rng.choice(E["lo"], n), rng.choice(E["hi"], n)).astype(float)
lowb = {k: R[k]["base"] for k in R}
hib = {k: (X["c"]["mu_pt"] > 55) & (X["c"]["cand_msd"] > 40) & (X["c"]["lead_msd"] >= 40) & (X["c"]["lead_msd"] < 300) for k, X in R.items()}
CATS = ("txbb_lt04", "txbb_04to06", "txbb_ge06"); i = ("lo", "hi").index(part); lo, hi = ((350, 450), (450, 1200))[i]; b = (lowb, hib)[i]
def eff(X, sel, cp, lp):  # sel: everything that does not depend on pT, as indices
    m = ((cp[sel] >= 350) & (cp[sel] < 450)) if i == 0 else ((cp[sel] > 450) & (lp[sel] >= 450) & (lp[sel] < 1200))
    return T.weff(X["w"][sel], m, X["sig"][sel])[0]
SEL = {(k, cat): np.flatnonzero(b[k] & X["ref"] & T.category(X["c"], cat)) for k, X in R.items() for cat in CATS}
SHIFT = {s + l: 1 + d * cs[f"{TAG}_MC_{k}_AK8PFPuppi"].evaluate(*[{"JetPt": pt0, "JetEta": eta}[v.name] for v in cs[f"{TAG}_MC_{k}_AK8PFPuppi"].inputs]) for s, k in SRC.items() for d, l in ((1, "Up"), (-1, "Down"))}
rows = []
for cat in CATS:
    D, M = R["D"], R["M"]; ed = eff(D, SEL["D", cat], D["c"]["cand_pt"], D["c"]["lead_pt"]); e0 = eff(M, SEL["M", cat], pt0, lp0); r = dict(year=year, cat=cat, lo=lo, hi=hi, sf=ed / e0)
    for k, f in SHIFT.items(): r[k] = e0 / eff(M, SEL["M", cat], pt0 * f, lp0 * f) - 1
    qs = lambda l: np.sqrt(sum(r[s + l] ** 2 for s in SRC if s != "JES")); rows.append(r)
    print(year, cat, lo, "SF %.4f" % r["sf"], "total %+.4f %+.4f | sources in quadrature %.4f %.4f" % (r["JESUp"], r["JESDown"], qs("Up"), qs("Down")), flush=True)
w = csv.DictWriter(open(f"figures_jec/jes_sources_{year}_{part}.csv", "w", newline=""), fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
