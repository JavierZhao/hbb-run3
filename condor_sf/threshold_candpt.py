"""Candidate-jet pT threshold scan (450 -> 350 / 300 GeV) with the trigger SF
from the QCD-enriched (anti-isolated muon) region.

Why this and not the SF production: the analysis threshold and the SF baseline
are on the CANDIDATE jet, but the SF production stores only the LEADING jet's
(pT, mSD). With a lowered baseline, "leading pT >= 450" admits 47% more events
(candidate = sub-leading jet) than the 450-baseline sample, so a threshold
cannot be reproduced from it. The reference-trigger study stores both per event.

Inputs: ref_trig_study_anti_pt300/<year> (data + ttbar + QCD MC, candidate
pT > 300 baseline, anti-isolated muon, IsoMu24 bit cleared).

Per year and region (SF = eff(data)/eff(QCD MC), jet-trigger OR given the
reference OR, muon pT > 55, leading-jet mSD in the AN window):
  * SF in candidate-pT slices 300-350, 350-400, 400-450, 450-550, >=550
  * SF above each threshold 300 / 350 / 400 / 450
  * TXbbcc flatness of the SF in each slice (max-min over score bins)
  * alpha of the combined OR (QCD MC) per slice
QCD pT-hat bins 170+ are all kept: below 450 GeV they are physics, not noise.
The ref study has no 120-170 bin (1-2% effect on the 300-350 slice only).

Usage (coffea apptainer):  python3 threshold_candpt.py [--years 2024] [--csv out.csv]
"""
import argparse, csv, importlib, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import scale_factor_2d as sf  # noqa: E402

YEARS = ["2022", "2022EE", "2023", "2023BPix", "2024"]
REGIONS = ("fail", "pass_bb", "pass_cc")
SLICES = [(300, 350), (350, 400), (400, 450), (450, 550), (550, 1000)]
THRESH = [300, 350, 400, 450]
SCORE = {"fail": np.array([0, .2, .4, .6, .82]), "pass_bb": np.array([.82, .9, .95, 1.0001]),
         "pass_cc": np.array([.82, .9, .95, 1.0001])}
MIN_N = 30


def load(year):
    os.environ.update(RTS_BASE="ref_trig_study_anti_pt300", RTS_YEARS=year,
                      RTS_JOBS="ref_trigger_study_jobs_anti_pt300_all.txt")
    import analyze_ref_trigger_study as A
    A = importlib.reload(A)
    A.DROP_QCD_BINS = set()          # keep 170-300: physics below 450 GeV
    return A, A.load_year(year)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--years", default=",".join(YEARS))
    ap.add_argument("--csv", default="figures_txbb_study/threshold_candpt.csv")
    a = ap.parse_args()
    rows = []
    for y in a.years.split(","):
        A, Y = load(y)
        D, Q = Y["data_all"], Y["qcd"]
        if D is None or Q is None:
            print(f"[{y}] missing data or QCD"); continue
        nn = len(sf.trigger_dict_periods[y])

        def base(c, r):
            return (A.region_mask(c, r) & (c["mu_pt"] > 55) & (c["lead_msd"] >= sf.MSD_MIN_AN)
                    & (c["lead_msd"] < sf.MSD_MAX_AN) & (c["cand_pt"] < 1000))

        for r in REGIONS:
            bd, bq = base(D, r), base(Q, r)
            print(f"\n======== {y} {r}")
            print(f"  {'cand pT':>10} {'eff data':>9} {'eff QCD':>8} {'SF data/QCD':>16} {'N data':>8} "
                  f"{'score spread':>13} {'alpha(QCD)':>13}")

            def one(lo, hi, label, kind):
                md = bd & (D["cand_pt"] >= lo) & (D["cand_pt"] < hi) & A.ref_any(D)
                mq = bq & (Q["cand_pt"] >= lo) & (Q["cand_pt"] < hi) & A.ref_any(Q)
                s, se, ed, _, eq, _, nd, _ = A.sf_of(D, Q, md, mq, A.or_mask(D, nn), A.or_mask(Q, nn))
                # score flatness
                vals = []
                E = SCORE[r]
                for k in range(len(E) - 1):
                    sd = md & (D["score"] >= E[k]) & (D["score"] < E[k + 1])
                    sq = mq & (Q["score"] >= E[k]) & (Q["score"] < E[k + 1])
                    if sd.sum() >= MIN_N and sq.sum() >= MIN_N:
                        vals.append(A.sf_of(D, Q, sd, sq, A.or_mask(D, nn), A.or_mask(Q, nn))[0])
                spread = max(vals) - min(vals) if len(vals) >= 2 else np.nan
                den_a = bq & (Q["cand_pt"] >= lo) & (Q["cand_pt"] < hi)
                al, ale, _ = A.alpha(Q, den_a, A.or_mask(Q, nn), A.ref_any(Q))
                print(f"  {label:>10} {ed:9.4f} {eq:8.4f} {s:8.4f}±{se:.4f} {nd:8.0f} "
                      f"{spread:9.3f} ({len(vals)}) {al:8.4f}±{ale:.4f}")
                rows.append(dict(year=y, region=r, kind=kind, lo=lo, hi=hi, eff_data=ed, eff_qcd=eq,
                                 sf=s, sf_err=se, n_data=nd, score_spread=spread, alpha=al, alpha_err=ale))
            for lo, hi in SLICES:
                one(lo, hi, f"{lo}-{hi}", "slice")
            for t in THRESH:
                one(t, 1000, f">={t}", "cumulative")
    if rows:
        with open(a.csv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
        print(f"\nCSV -> {a.csv}")


if __name__ == "__main__":
    main()
