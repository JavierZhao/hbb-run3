"""Write the 2024 per-event records as sf_2d production files, so the AN chain (an_regen_annom.py, an_refresh_txbb.sh) runs on them.
Usage: rec2prod.py anti|iso stored|jec.  Selection of scale_factor_2d.py with --muon-pt-min 55 (candidate pT > 450, mSD > 40), QCD without PT_170to300.
Outputs sf_2d_2024/output/sf_2d_2024_Inclusive_txbb_*_<key>_{data,per_era,mc}.coffea with key
  anti: qcd_muenriched_rec_<v> (mc: ..._noPT170)    iso: ttbar_rec_<v> (tight ttbar)"""
import sys, os, numpy as np
which, ver = sys.argv[1:3]; sys.argv = sys.argv[:1]
os.environ.update(RTS_BASE={"anti": "ref_trig_study_anti_pt300", "iso": "ref_trig_study_pt300_tt"}[which] + ("_jec" if ver == "jec" else ""), RTS_YEARS="2024", RTS_JOBS=f"jobs_jec2024_{which}_all.txt")
import analyze_ref_trigger_study as A, scale_factor_2d as sf, threshold_report as T
from coffea import util
A.COLS += ["cand_msd"] + (["tt_lepveto", "tt_btag"] if which == "iso" else []); A.DROP_QCD_BINS = {"PT_170to300"}
Y = A.load_year("2024"); TR = sf.trigger_dict_periods["2024"]; assert [t.replace("HLT_", "") for t in TR] == list(Y["legs"][:len(TR)]), Y["legs"]
BINS = {"txbb_lt04": (-np.inf, .4), "txbb_04to06": (.4, .6), "txbb_ge06": (.6, np.inf)}
def leaf(c, m, p, mc):
    d = {p + "x": c["lead_msd"][m], p + "y": c["lead_pt"][m], p + "score": c["score"][m], p + "score_bb": c["_bb"][m], p + "score_cc": c["_cc"][m]}
    if mc: d[p + "w"] = c["weight"][m].astype(float)
    return {"pt_vs_msd": d}
def conv(c, r, mc):
    T.add_txbb(c, "2024", None); q = (c["xbb"] + c["xcc"]) * (1 / np.clip(c["score"], 1e-9, None) - 1)
    c["_bb"] = c["txbb"]; c["_cc"] = np.nan_to_num(c["xcc"] / np.where(c["xcc"] + q > 0, c["xcc"] + q, np.nan), nan=-1.0)
    lo, hi = BINS[r]
    b = (c["mu_pt"] > 55) & A.ref_any(c) & (c["cand_pt"] > 450) & (c["cand_msd"] > 40) & (c["_bb"] >= lo) & (c["_bb"] < hi)
    if which == "iso": b &= c["tt_lepveto"].astype(bool) & c["tt_btag"].astype(bool)
    p = b & A.or_mask(c, len(TR))
    return {"Baseline": leaf(c, b, "", mc), "Numerator": leaf(c, p, "pass_", mc), "AugmentedNumerator": leaf(c, p, "pass_", mc),
            "PerTrigger": {t: leaf(c, b & ((c["sig_bits"] >> i) & 1).astype(bool), "pass_", mc) for i, t in enumerate(TR)}}
key = {"anti": "qcd_muenriched", "iso": "ttbar"}[which] + f"_rec_{ver}"; mc = Y["qcd" if which == "anti" else "ttbar"]
for r in BINS:
    pre = f"sf_2d_2024/output/sf_2d_2024_Inclusive_{r}_{key}"
    util.save(conv(Y["data_all"], r, False), pre + "_data.coffea"); util.save({e: conv(c, r, False) for e, c in sorted(Y["data"].items())}, pre + "_per_era.coffea")
    util.save(conv(mc, r, True), pre + ("_noPT170" if which == "anti" else "") + "_mc.coffea"); print(pre, sorted(Y["data"]), flush=True)
