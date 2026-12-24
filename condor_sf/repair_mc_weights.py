"""Find MC batch outputs of the --require-complete productions whose per-event
weight lists ('w' / 'pass_w') were dropped by the first-node merge in run_complete
(fixed 2026-10-09), and repair the QCD mu-enriched ones (genWeight == 1.0 for all
but 1 of ~4M events). ttbar (genWeight = +-337.047) cannot be repaired: listed for
a rerun. Repaired files are rewritten in place; originals kept as *.noW.coffea.

Usage (coffea apptainer):  python3 repair_mc_weights.py [--fix]
"""
import argparse, glob, os, shutil
import numpy as np
from coffea import util

PATS = ["sf_2d_2024/output/*_ttbar_mu55tt_mc_b*_mc.coffea",
        "sf_2d_20*/output/*_ttbar_mu55tt_v14_mc_b*_mc.coffea",
        "sf_2d_2024/output/*_qcd_muenriched_mu55antic_PT_*_b[0-9]*_mc.coffea"]


def missing_leaves(o):
    out = []
    for key in ("Baseline", "Numerator"):
        for v, leaf in o.get(key, {}).items():
            xk, wk = ("x", "w") if key == "Baseline" else ("pass_x", "pass_w")
            if len(leaf.get(xk, [])) and wk not in leaf:
                out.append((leaf, xk, wk))
    for t, d in o.get("PerTrigger", {}).items():
        for v, leaf in d.items():
            if len(leaf.get("pass_x", [])) and "pass_w" not in leaf:
                out.append((leaf, "pass_x", "pass_w"))
    return out


ap = argparse.ArgumentParser()
ap.add_argument("--fix", action="store_true")
a = ap.parse_args()
rerun, fixed = [], 0
for p in PATS:
    for f in sorted(glob.glob(p)):
        o = util.load(f)
        miss = missing_leaves(o)
        if not miss:
            continue
        if "qcd_muenriched" in f:
            if a.fix:
                for leaf, xk, wk in miss:
                    leaf[wk] = np.ones(len(leaf[xk]), dtype=float)
                shutil.copy(f, f.replace(".coffea", ".noW.coffea"))
                util.save(o, f)
            fixed += 1
        else:
            rerun.append(os.path.basename(f))
print(f"QCD batches {'repaired' if a.fix else 'to repair'}: {fixed}")
print(f"ttbar batches to rerun: {len(rerun)}")
for f in rerun:
    print("  ", f)
