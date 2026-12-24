"""2024 trigger SF against the jet energy scale, and the 450-1200 SFs with the AN selection (leading-jet pT and mSD).
jec2024_jes_unc.py qcd_mu|tight [old].  The records have no eta: coherent MC pT shifts of 0.6% (|eta|<1.3) and 1.8% (outside),
the size of Summer24Prompt24_V5_MC_Total_AK8PFPuppi at 350-450 GeV. SF(shift) = eff_data / eff_MC(shifted pT)."""
import sys, csv
which, old = sys.argv[1], len(sys.argv) > 2; sys.argv = sys.argv[:1]
import threshold_report as T, lowbin_maps as LM
key, base, jobs = ("qcd_mu", "ref_trig_study_anti_pt300", "jobs_jec2024_anti_all.txt") if which == "qcd_mu" else ("ttbar", "ref_trig_study_pt300_tt", "jobs_jec2024_iso_all.txt")
x = list(T.MUON_INPUTS[key]); x[0], x[1] = base + ("" if old else "_jec"), jobs; T.MUON_INPUTS[key] = tuple(x)
f = T.load_muon_method
T.load_muon_method = lambda y, m, extra_cols=(): f(y, m, extra_cols=("cand_msd",) + (("tt_lepveto", "tt_btag") if which == "tight" else ()))
R = LM.load("2024", key); CATS = ("txbb_lt04", "txbb_04to06", "txbb_ge06"); tag = which + (" old" if old else " new")
for k in R:
    c = R[k]["c"]
    if which == "tight": R[k]["base"] = R[k]["base"] & c["tt_lepveto"].astype(bool) & c["tt_btag"].astype(bool)
    R[k]["pt0"] = c["cand_pt"]
rows = []
for cat in CATS:
    s0 = LM.cell(R, cat, 350, 450)["sf"]; r = dict(method=which, cat=cat, sf=s0); 
    for d in (.006, -.006, .018, -.018):
        R["M"]["c"]["cand_pt"] = R["M"]["pt0"] * (1 + d); r[f"mc{d:+.3f}"] = LM.cell(R, cat, 350, 450)["sf"] - s0
    R["M"]["c"]["cand_pt"] = R["M"]["pt0"]; rows.append(r)
    print(f"[{tag}] JES {cat} 350-450 SF {s0:.4f} " + " ".join(f"{k}:{v:+.4f}" for k, v in r.items() if k.startswith("mc")))
for k in R:
    c = R[k]["c"]; c["cand_pt"] = c["lead_pt"]
    R[k]["base"] = (c["mu_pt"] > 55) & (c["lead_msd"] >= T.sf.MSD_MIN_AN) & (c["lead_msd"] < T.sf.MSD_MAX_AN) & (c["lead_pt"] < 1200)
    if which == "tight": R[k]["base"] &= c["tt_lepveto"].astype(bool) & c["tt_btag"].astype(bool)
for cat in CATS:
    y = LM.cell(R, cat, 450, 1200); print(f"[{tag}] leading jet {cat} 450-1200 SF {y['sf']:.4f} +- {y['sf_err']:.4f} alpha {LM.flat_alpha(R, cat, 450, 1200)[1]:.5f}")
if not old: w = csv.DictWriter(open(f"figures_jec/jes_unc_2024_{which}.csv", "w", newline=""), fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
