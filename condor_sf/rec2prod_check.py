"""Do the per-event records reproduce the production (sf_2d) SFs above 450 GeV? rec2prod_check.py anti|iso  (stored-pT records vs the _annom per-trigger CSVs)"""
import sys, csv, numpy as np
which = sys.argv[1]; sys.argv = sys.argv[:1]
import threshold_report as T, scale_factor_2d as sf
key, base, jobs, mc = {"anti": ("qcd_mu", "ref_trig_study_anti_pt300", "jobs_jec2024_anti_all.txt", "qcd_muenriched"), "iso": ("ttbar", "ref_trig_study_pt300_tt", "jobs_jec2024_iso_all.txt", "ttbar")}[which]
x = list(T.MUON_INPUTS[key]); x[0], x[1] = base, jobs; T.MUON_INPUTS[key] = tuple(x)
A, D, M, _, _ = T.load_muon_method("2024", key, extra_cols=("cand_msd", "run") + (("tt_lepveto", "tt_btag") if which == "iso" else ()))
nn = len(sf.trigger_dict_periods["2024"]); T.add_txbb(D, "2024", None); T.add_txbb(M, "2024", None)
print({k: (v.dtype, len(v)) for k, v in D.items() if hasattr(v, "dtype")}.keys(), "legs", nn)
def base_(c):
    m = (c["mu_pt"] > 55) & A.ref_any(c) & (c["cand_pt"] > 450) & (c["cand_msd"] > 40) & (c["lead_pt"] >= 450) & (c["lead_pt"] < 1200) & (c["lead_msd"] >= 40) & (c["lead_msd"] < 300)
    if which == "iso": m &= c["tt_lepveto"].astype(bool) & c["tt_btag"].astype(bool)
    return m
for r in ("txbb_lt04", "txbb_04to06", "txbb_ge06"):
    d, m = base_(D) & T.category(D, r), base_(M) & T.category(M, r); s = A.or_mask(D, nn), A.or_mask(M, nn); w = M["weight"].astype(float)
    ed, em = s[0][d].mean(), w[m & s[1]].sum() / w[m].sum()
    p = f"sf_2d_2024/output/2024/Inclusive/{r}/{mc}_annom/"; row = next(q for q in csv.DictReader(open(f"{p}per_trigger_efficiency_2024_Inclusive_{r}_{mc}_annom.csv")) if q["Trigger"] == "Combined (OR)")
    n = sum(int(l.split(",")[1]) for l in open(f"{p}per_era_counts_2024_Inclusive_{r}_{mc}_annom.csv") if not l.startswith("era"))
    print(which, r, f"records: N {d.sum()} eff {ed:.5f} mc {em:.5f} SF {ed/em:.5f} | production: N {n}", {k: v for k, v in row.items() if k != "Trigger"}, flush=True)
