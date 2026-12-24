"""Pilot check of the 2024 records with POG JEC/JER: same file slice as an existing record file. (1) event match and pT shift,
(2) trigger efficiency in 350-450 GeV per TXbb bin: new records vs old records with the median pT rescaling of sf_jec_estimate_2024.py."""
import csv, sys, numpy as np
from coffea import util
sys.argv = sys.argv[:1]
import threshold_report as T, lowbin_maps as L
nn = len(T.sf.trigger_dict_periods["2024"])
def ratio(s):
    r = [(.5*(float(x["pt_lo"])+float(x["pt_hi"])), float(x["ratio_med"])) for x in csv.DictReader(open(f"figures_jec/jec_ratio_2024_{s}_v15.csv"))]; return np.array(sorted(r)).T
def load(f):
    o = util.load(f); C = [c for d, c in o.items() if d != "__meta__"]
    c = {k: np.concatenate([np.asarray(x[k]) for x in C]) for k in C[0] if not k.startswith("_") and all(k in x for x in C)}
    T.add_txbb(c, "2024", None); return c, sum(x["_n_input"] for x in C), o["__meta__"].get("jec")
def eff(c, r, pt):
    m = (c["mu_pt"] > 55) & (c["cand_msd"] >= L.MSD[0]) & (c["cand_msd"] < L.MSD[-1]) & (c["ref_bits"] > 0) & T.category(c, r) & (pt >= 350) & (pt < 450)
    if TIGHT: m &= c["tt_lepveto"].astype(bool) & c["tt_btag"].astype(bool)
    return T.weff(c["weight"].astype(float), m, (c["sig_bits"] & ((1 << nn) - 1)) > 0)
ok = True
for old, new, s in (("ref_trig_study_anti_pt300/2024/data_050of101", "ref_trig_study_anti_pt300_jec/2024/data_050of101", "data"), ("ref_trig_study_anti_pt300/2024/qcd_PT_470to600_000of015", "ref_trig_study_anti_pt300_jec/2024/qcd_PT_470to600_000of015", "QCDmu"),
                    ("ref_trig_study_pt300_tt/2024/data_050of101", "ref_trig_study_pt300_tt_jec/2024/data_050of101", "data"), ("ref_trig_study_pt300_tt/2024/ttbar_005of020", "ref_trig_study_pt300_tt_jec/2024/ttbar_005of020", "ttbar")):
    TIGHT = "_tt" in old and False
    (a, na, _), (b, nb, jec) = load(old + ".coffea"), load(new + ".coffea"); x, y = ratio(s)
    key = lambda c, p: {(int(r), int(l), round(float(m), 3), round(float(q), 1)) for r, l, m, q in zip(c["run"], c["lumi"], c["cand_msd"], c[p])}
    A, B = key(a, "cand_pt"), key(b, "cand_pt_orig"); r = b["cand_pt"] / b["cand_pt_orig"]; w = (b["cand_pt_orig"] >= 350) & (b["cand_pt_orig"] < 450)
    print(f"== {new.split('/')[0]} {new.split('/')[-1]} [{jec}] input events {na} -> {nb}; records {len(a['run'])} -> {len(b['run'])}, new ones found in old {len(A & B)/max(len(B),1):.3f}; pT ratio at 350-450: median {np.median(r[w]):.3f} (expected {np.interp(400, x, y):.3f})")
    ok &= na == nb and abs(np.median(r[w]) - np.interp(400, x, y)) < .006
    for c in ("txbb_lt04", "txbb_04to06", "txbb_ge06"):
        e0, e1, e2 = eff(a, c, a["cand_pt"]), eff(a, c, a["cand_pt"] * np.interp(a["cand_pt"], x, y)), eff(b, c, b["cand_pt"]); d = e2[0] - e1[0]; sg = e2[1]
        print(f"   {c[5:]}: efficiency stored pT {e0[0]:.3f} | estimate {e1[0]:.3f} | new {e2[0]:.3f} +- {e2[1]:.3f} (N {e2[2]:.0f}) | new - estimate {d:+.3f}"); ok &= abs(d) < max(.015, 2 * sg)
print("AGREE" if ok else "CHECK")
