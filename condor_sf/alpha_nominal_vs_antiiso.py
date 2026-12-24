"""Reference/probe correlation alpha, nominal vs QCD-enriched (anti-isolated muon) region.

alpha = eff(leg) * eff(ref) / eff(leg AND ref), in MC without the reference
requirement, muon pT > 55 -- the same definition and code as the AN's alpha
(analyze_ref_trigger_study.alpha). Reported:
  * every leg and the combined OR over the AN window
  * the jet-pT (AK8PFJet*_SoftDropMass*) leg in the threshold bins 450-500 and
    500-550 GeV, where the leg is not ~100% efficient and alpha is not forced to 1

Inputs: ref_trig_study/<year> (nominal) and ref_trig_study_anti/<year>.
Usage (coffea apptainer):  python3 alpha_nominal_vs_antiiso.py --year 2024
"""
import argparse, importlib, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import scale_factor_2d as sf  # noqa: E402

REGIONS = ("fail", "pass_bb", "pass_cc")
RUNS = (("nominal", "ref_trig_study", "ref_trigger_study_jobs_all.txt"),
        ("QCD-enr", "ref_trig_study_anti", "ref_trigger_study_jobs_anti_all.txt"))
THRESH_LEG = {"2024": "AK8PFJet380_SoftDropMass30"}   # others: AK8PFJet425_SoftDropMass40


def load(base, jobs, year):
    os.environ.update(RTS_BASE=base, RTS_YEARS=year, RTS_JOBS=jobs)
    import analyze_ref_trigger_study as A
    A = importlib.reload(A)
    return A, A.load_year(year)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--year", default="2024")
    y = ap.parse_args().year
    nn = len(sf.trigger_dict_periods[y])
    tleg = THRESH_LEG.get(y, "AK8PFJet425_SoftDropMass40")
    for tag, base, jobs in RUNS:
        A, Y = load(base, jobs, y)
        legs = Y["legs"]
        print(f"\n######## {y} {tag}   (legs stored: {legs})")
        for mc in ("ttbar", "qcd"):
            M = Y[mc]
            if M is None:
                continue
            print(f"  --- {mc} MC, full window, muon pT>55")
            names = ["combined OR"] + [l for l in legs[:nn]]
            for i, n in enumerate(names):
                cells = []
                for r in REGIONS:
                    den = A.window(M) & A.region_mask(M, r) & (M["mu_pt"] > 55)
                    sig = A.or_mask(M, nn) if i == 0 else A.leg_mask(M, i - 1)
                    a, e = A.alpha(M, den, sig, A.ref_any(M))[:2]
                    cells.append(f"{a:.4f}({round(e * 1e4):d})")
                print(f"    {n[:40]:40s} " + "  ".join(f"{r}={c:>13s}" for r, c in zip(REGIONS, cells)))
            if tleg not in legs:
                print(f"    ({tleg} not stored)"); continue
            it = legs.index(tleg)
            for lo, hi in ((450, 500), (500, 550)):
                thr = (M["lead_pt"] >= lo) & (M["lead_pt"] < hi)
                cells = []
                for r in REGIONS:
                    den = A.window(M) & A.region_mask(M, r) & (M["mu_pt"] > 55) & thr
                    w = M["weight"][den]
                    e_leg = (w * A.leg_mask(M, it)[den]).sum() / w.sum() if w.sum() else float("nan")
                    a, e = A.alpha(M, den, A.leg_mask(M, it), A.ref_any(M))[:2]
                    cells.append(f"{r}: eff={e_leg:.3f} alpha={a:.4f}({round(e * 1e4):d})")
                print(f"    {tleg} pT {lo}-{hi}:  " + " | ".join(cells))


if __name__ == "__main__":
    main()
