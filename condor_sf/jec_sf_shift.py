"""Estimate how much the trigger SF moves if the candidate pT were the analysis's
re-corrected pT instead of the stored NanoAOD pT.

Rescales cand_pt in the per-event records by the median corrected/stored ratio
measured by jec_check.py for the matching sample (interpolated in stored pT),
then recomputes the SF (threshold_report.sf_in) above 450 and in 350-450, per
category, for the ttbar and QCD-mu methods. A median rescaling: the extra JER
smearing in MC is not modelled, so this estimates the shift, it is not a
replacement for running the corrections in the processors.

Usage (coffea apptainer): python3 jec_sf_shift.py [--ratios figures_jec/jec_ratio.csv] [--years 2022EE,2023BPix,2024]
"""
import argparse, csv
import numpy as np
import threshold_report as T

# (method, year, records version) -> (data ratio sample, MC ratio sample)
def ratio_samples(method, year, v14):
    tag = "v15" if year == "2024" else ("v14" if v14 else "v12")
    data = f"{year} data {tag}"
    if method == "ttbar":
        mc = f"{year} ttbar {tag}"
    else:  # QCD mu-enriched MC is always the central sample (v12 for 2022-23)
        mc = f"{year} QCDmu {'v15' if year == '2024' else 'v12'}"
    return data, mc


def load_ratios(path):
    R = {}
    for r in csv.DictReader(open(path)):
        R.setdefault(r["sample"], []).append((0.5 * (float(r["pt_lo"]) + float(r["pt_hi"])), float(r["ratio_med"])))
    return {k: (np.array([x for x, _ in sorted(v)]), np.array([y for _, y in sorted(v)])) for k, v in R.items()}


def rescale(c, ratio):
    x, y = ratio
    c["cand_pt"] = c["cand_pt"] * np.interp(c["cand_pt"], x, y)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ratios", default="figures_jec/jec_ratio.csv")
    ap.add_argument("--years", default="2022EE,2023BPix,2024")
    a = ap.parse_args()
    R = load_ratios(a.ratios)
    cats = ["fail", "pass_bb", "pass_cc", "txbb_lt04", "txbb_04to06", "txbb_ge06"]
    for y in a.years.split(","):
        for v14 in ((False, True) if y != "2024" else (False,)):
            T.V14 = v14
            for m in ("ttbar", "qcd_mu"):
                sd, sm = ratio_samples(m, y, v14)
                if sd not in R or sm not in R:
                    print(f"[{y} {m}] no ratios for {sd} / {sm}"); continue
                base = T.load_muon(y, method=m)
                corr = T.load_muon(y, method=m)
                rescale(corr["D"]["c"], R[sd]); rescale(corr["M"]["c"], R[sm])
                cells = []
                for lo, hi in ((450, 1200), (350, 450)):
                    for r in cats:
                        b, c = T.sf_in(base, r, lo, hi), T.sf_in(corr, r, lo, hi)
                        cells.append(f"{r}:{(c['sf'] / b['sf'] - 1) * 100:+.1f}")
                print(f"{y:9}{'v14' if v14 else 'v12':4}{m:7} >=450 [" + " ".join(cells[:6]) + "]  350-450 [" + " ".join(cells[6:]) + "]  (%, SF corrected/stored - 1)")


if __name__ == "__main__":
    main()
