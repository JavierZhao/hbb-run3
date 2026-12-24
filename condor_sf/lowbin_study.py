"""Separate low-pT category (candidate pT 350-450, and 400-450) as an add-on to the
>= 450 analysis: SF per method, method spread, alpha, flatness, per year and
category in both schemes. Reuses threshold_report.py loaders/selection.

Usage (coffea apptainer): python3 lowbin_study.py --years 2024 --out figures_threshold/lowbin_<Y>.csv
"""
import argparse, csv, gc
import threshold_report as T

BINS = [(350, 450), (400, 450), (350, 400)]

ap = argparse.ArgumentParser(); ap.add_argument("--years", default="2024"); ap.add_argument("--out", required=True)
ap.add_argument("--v14", action="store_true", help="2022-2023 from private-v14 (GloParT) records")
a = ap.parse_args()
T.V14 = a.v14
rows = []
for y in a.years.split(","):
    loaders = {"ttbar": lambda: T.load_muon(y, "ref_trig_study_pt300", "ref_trigger_study_jobs_iso_pt300.txt", "ttbar"),
               "qcd_mu": lambda: T.load_muon(y, "ref_trig_study_anti_pt300", "ref_trigger_study_jobs_anti_pt300_all.txt", "qcd"),
               "qcd_dijet": lambda: T.load_dijet(y)}
    for m, ld in loaders.items():
        R = ld()
        for scheme, cats in T.SCHEMES.items():
            for c in cats:
                for lo, hi in BINS:
                    x = T.sf_in(R, c, lo, hi)
                    rows.append(dict(year=y, scheme=scheme, cat=c, method=m, lo=lo, hi=hi, **x,
                                     flat=T.flatness(R, c, lo, hi), alpha=T.alpha(R, c, lo, hi)))
        del R; gc.collect()
with open(a.out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print("->", a.out)
