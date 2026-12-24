"""Trigger-leg firing fractions in the dijet tag-and-probe sample, candidate pT
350-450 (and >= 450), per category of both schemes, data / MC. Companion of the
leg table in the 350-450 category deck; run on a large-memory node for 2024.

Usage (coffea apptainer): python3 dijet_legs.py --year 2024 --out dijet_legs_2024.csv
"""
import argparse, csv
import numpy as np
import scale_factor_2d as sf
import threshold_report as T

ap = argparse.ArgumentParser(); ap.add_argument("--year", default="2024"); ap.add_argument("--out", required=True)
a = ap.parse_args()
legs = [t.replace("HLT_", "") for t in sf.trigger_dict_periods[a.year]]
ak8 = [i for i, l in enumerate(legs) if l.startswith("AK8PFJet") and "PNet" not in l and "Particle" not in l]
R = T.load_dijet(a.year)
rows = []
for cat in ("fail", "pass_bb", "pass_cc", "txbb_lt04", "txbb_04to06", "txbb_ge06"):
    for lo, hi in ((350, 450), (450, 1200)):
        row = dict(year=a.year, method="dijet", cat=cat, pt_lo=lo, pt_hi=hi)
        for k in ("D", "M"):
            X = R[k]; c = X["c"]
            s = X["base"] & X["ref"] & T.category(c, cat) & (c["cand_pt"] >= lo) & (c["cand_pt"] < hi)
            w = X["w"][s]; b = c["sig_bits"][s].astype(np.int64)
            for i, l in enumerate(legs):
                row[f"{k}_{l}"] = np.sum(w * ((b >> i) & 1)) / w.sum()
            row[f"{k}_OR_without_jetmass"] = np.sum(w * (((b & sum(1 << i for i in ak8)) == 0) & (b > 0))) / w.sum()
            row[f"{k}_n"] = int(s.sum())
        rows.append(row)
        print(f"{cat:12s}{lo}-{hi}: " + " ".join(f"{l[:12]} {row['D_' + l]:.2f}/{row['M_' + l]:.2f}" for l in legs)
              + f" | OR w/o jet-mass leg {row['D_OR_without_jetmass']:.2f}/{row['M_OR_without_jetmass']:.2f}", flush=True)
with open(a.out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print("->", a.out)
