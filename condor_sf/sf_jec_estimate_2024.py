"""2024 jet-trigger SFs in TXbb bins if the candidate pT were the analysis-corrected one: rescale cand_pt in the existing records by the
median corrected/stored ratio (figures_jec/jec_ratio_2024_*.csv; confirmed 2026-12-22 with Summer24Prompt24_V5 AK8). An estimate: medians only,
no JER smearing. Prints the unscaled result too, which must reproduce the AN numbers.  Usage: python3 sf_jec_estimate_2024.py qcd_mu|tight"""
import csv, gc, sys
import numpy as np
which = sys.argv[1]; sys.argv = sys.argv[:1]
import threshold_report as T
def ratio(s):
    r = [(.5 * (float(x["pt_lo"]) + float(x["pt_hi"])), float(x["ratio_med"])) for x in csv.DictReader(open(f"figures_jec/jec_ratio_2024_{s}_v15.csv"))]
    return np.array(sorted(r)).T
orig = T.load_muon_method; SCALE = {"on": False}
def patched(year, method, extra_cols=()):
    A, D, M, gd, gm = orig(year, method, extra_cols)
    if SCALE["on"]:
        for c, s in ((D, "data"), (M, "ttbar" if method == "ttbar" else "QCDmu")):
            x, y = ratio(s); c["cand_pt"] = c["cand_pt"] * np.interp(c["cand_pt"], x, y)
    return A, D, M, gd, gm
T.load_muon_method = patched
CATS = ("txbb_lt04", "txbb_04to06", "txbb_ge06")
for on in (False, True):
    SCALE["on"] = on
    if which == "qcd_mu":
        import lowbin_maps as L; R = L.load("2024", "qcd_mu"); f = lambda c, lo, hi: L.cell(R, c, lo, hi)
    else:
        import lowbin_tight as L; T.V14 = True; R = L.load("2024"); R = {k: {**v, "base": v["base"] & v["tight"]} for k, v in R.items()}; f = lambda c, lo, hi: T.sf_in(R, c, lo, hi)
    for lo, hi in ((350, 450), (450, 1200)):
        print(which, "corrected pT" if on else "stored pT   ", f"{lo}-{hi}", " | ".join(f"{c[5:]}: {x['sf']:.3f}+-{x['sf_err']:.3f} (eff {x['eff_data']:.3f}/{x['eff_mc']:.3f}, N {int(x['n_data'])})" for c in CATS for x in [f(c, lo, hi)]), flush=True)
    del R; gc.collect()
