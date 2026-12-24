"""Effect on the Combined-OR SF of dropping the PT-170to300 bin.

Each pT bin enters the merged MC with a distinct per-event weight, so the bin's
events can be identified exactly by their weight value -- no need to re-run the
merge. Dropping a bin needs no renormalisation: n_eff = (sumw)^2/sumw2 and the
efficiency ratio are both invariant under a global rescale of the weights.
"""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from coffea import util
import mc_weights
from scale_factor_2d import binomial_eff_err, sf_err_from_counts

VAR = "pt_vs_msd"
PT_MIN, PT_MAX, MSD_MIN, MSD_MAX = 450.0, 1000.0, 40.0, 300.0

def window(x, y):
    return (y >= PT_MIN) & (y < PT_MAX) & (x >= MSD_MIN) & (x < MSD_MAX)

def sf_for(out_data, out_mc, drop_w=None):
    bd, nd = out_data["Baseline"][VAR], out_data["Numerator"][VAR]
    bm, nm = out_mc["Baseline"][VAR], out_mc["Numerator"][VAR]
    bxd, byd = np.asarray(bd["x"]), np.asarray(bd["y"])
    pxd, pyd = np.asarray(nd["pass_x"]), np.asarray(nd["pass_y"])
    bxm, bym = np.asarray(bm["x"]), np.asarray(bm["y"])
    pxm, pym = np.asarray(nm["pass_x"]), np.asarray(nm["pass_y"])
    wbm = mc_weights.den_weights(bm, bxm)
    wpm = mc_weights.num_weights(nm, pxm)

    keep_b = np.ones(len(bxm), bool); keep_p = np.ones(len(pxm), bool)
    if drop_w is not None and wbm is not None:
        keep_b = ~np.isclose(wbm, drop_w, rtol=1e-9)
        keep_p = ~np.isclose(wpm, drop_w, rtol=1e-9)

    kd, kd2 = mc_weights.sum_in_mask(pxd, window(pxd, pyd), None)
    nd_, nd2 = mc_weights.sum_in_mask(bxd, window(bxd, byd), None)
    km, km2 = mc_weights.sum_in_mask(pxm[keep_p], window(pxm[keep_p], pym[keep_p]), wpm[keep_p] if wpm is not None else None)
    nm_, nm2 = mc_weights.sum_in_mask(bxm[keep_b], window(bxm[keep_b], bym[keep_b]), wbm[keep_b] if wbm is not None else None)

    kdb, ndb = mc_weights.binomial_inputs(np.array([kd]), np.array([nd_]), np.array([nd2]))
    kmb, nmb = mc_weights.binomial_inputs(np.array([km]), np.array([nm_]), np.array([nm2]))
    ed, _ = binomial_eff_err(kdb, ndb); em, _ = binomial_eff_err(kmb, nmb)
    _, err = sf_err_from_counts(kdb, ndb, kmb, nmb)
    sf = float(ed[0]) / float(em[0]) if em[0] > 0 else float("nan")
    return sf, float(err[0]), float(nmb[0])

print(f"{'period':10s} {'region':9s} {'SF(keep)':>18s} {'SF(drop 170to300)':>20s} {'d(err)':>8s}")
for y in ["2022", "2022EE", "2023", "2023BPix", "2024"]:
    for r in ["fail", "pass_bb", "pass_cc"]:
        base = f"sf_2d_{y}/output/sf_2d_{y}_Inclusive_{r}_qcd_muenriched"
        if not os.path.exists(base + "_mc.coffea"): continue
        od = util.load(base + "_data.coffea"); om = util.load(base + "_mc.coffea")
        meta = om.get(mc_weights.META_KEY)
        rec = (meta or {}).get("bins", {}).get("PT_170to300")
        if rec is None:
            print(f"{y:10s} {r:9s} {'(bin absent)':>18s}")
            continue
        s1, e1, neff1 = sf_for(od, om)
        s2, e2, neff2 = sf_for(od, om, drop_w=rec["weight_applied"])
        print(f"{y:10s} {r:9s} {s1:9.4f}+/-{e1:.4f} {s2:11.4f}+/-{e2:.4f} "
              f"{e2/e1:7.2f}x   (n_eff {neff1:.0f} -> {neff2:.0f}, {rec['baseline_entries']} evts, "
              f"{rec['weighted_share']:.1%})")
