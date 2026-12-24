"""Why is the 2022 dijet trigger SF low?  Diagnostics on dijet_tp/<year> outputs.

Inside the dijet tag-and-probe selection (control path fired + matched tag,
leading-jet mSD in the AN window), for one year:
  1. per-leg and OR efficiency, data vs QCD MC, in leading-jet pT slices
  2. data efficiency of the OR and of each leg per era / run block, at
     450-550 GeV and 600-1000 GeV (a leg stuck at 0 over a block means the
     path was absent from the menu there: _bits stores 0 for a missing branch)
  3. OR efficiency vs leading-jet mSD at 450-550 and >=600 GeV (data vs MC)
Region: all TXbbcc (fail+pass) unless --region is given.

Usage (coffea apptainer):  python3 dijet_2022_study.py --year 2022 [--region fail]
"""
import argparse
import numpy as np
import scale_factor_2d as sf
import analyze_dijet_tp as A
from analyze_dijet_tp import load, region

A.COLS = A.COLS + ["run"]  # run blocks need the run number

ERAS = {
    "2022": [("C", 355800, 357482), ("D", 357538, 357900)],
    "2022EE": [("E", 359022, 360331), ("F", 360390, 362167), ("G", 362433, 362760)],
    "2023": [("C", 367080, 370000)],
    "2023BPix": [("D", 369800, 370800)],
    "2024": [("C-I", 378900, 387000)],
}
PT = [450, 475, 500, 525, 550, 600, 700, 1000]
MSD = [40, 60, 80, 100, 130, 170, 300]


def weff(w, num):
    t = w.sum()
    return (w * num).sum() / t if t > 0 else np.nan


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", default="2022")
    ap.add_argument("--region", default="all", choices=["all", "fail", "pass_bb", "pass_cc"])
    ap.add_argument("--run-block", type=int, default=0,
                    help="if >0, also split data into blocks of this many runs")
    a = ap.parse_args()
    D, Q, _ = load(a.year)
    legs = [t.replace("HLT_", "") for t in sf.trigger_dict_periods[a.year]]
    nn = len(legs)

    def base(c):
        m = c["ref"] & (c["lead_msd"] >= sf.MSD_MIN_AN) & (c["lead_msd"] < sf.MSD_MAX_AN) & (c["lead_pt"] < 1000)
        return m if a.region == "all" else m & region(c, a.region)

    bd, bq = base(D), base(Q)
    bit = lambda c, i: (c["sig_bits"] >> i) & 1 == 1  # noqa: E731
    OR = lambda c: (c["sig_bits"] & ((1 << nn) - 1)) > 0  # noqa: E731
    short = [l.split("_")[0] + ("_SDM40" if "SoftDropMass40" in l and "PNet" not in l and "Particle" not in l else
                                 "_PNetBB" if ("PNet" in l or "Particle" in l) and "AK8" in l else
                                 "_quad" if "Quad" in l else "") for l in legs]
    print(f"{a.year} region={a.region}: data {bd.sum()} tagged, QCD MC {bq.sum()} tagged; legs: {short}")

    print("\n[1] efficiency vs leading-jet pT   (data / MC)")
    print(f"{'pT':>9} {'N data':>7} " + " ".join(f"{s:>19}" for s in short + ['OR']))
    for lo, hi in zip(PT[:-1], PT[1:]):
        md = bd & (D["lead_pt"] >= lo) & (D["lead_pt"] < hi)
        mq = bq & (Q["lead_pt"] >= lo) & (Q["lead_pt"] < hi)
        if md.sum() < 30:
            continue
        cells = []
        for i in range(nn):
            cells.append(f"{weff(D['weight'][md], bit(D, i)[md]):.3f}/{weff(Q['weight'][mq], bit(Q, i)[mq]):.3f}")
        cells.append(f"{weff(D['weight'][md], OR(D)[md]):.3f}/{weff(Q['weight'][mq], OR(Q)[mq]):.3f}")
        print(f"{lo:>4}-{hi:<4} {md.sum():7d} " + " ".join(f"{c:>19}" for c in cells))

    print("\n[2] data efficiency per era / run block  (450-550 | 600-1000 GeV)")
    blocks = list(ERAS.get(a.year, []))
    if a.run_block > 0:
        runs = np.unique(D["run"][bd])
        for k in range(0, len(runs), a.run_block):
            r = runs[k:k + a.run_block]
            blocks.append((f"{r[0]}-{r[-1]}", r[0], r[-1]))
    print(f"{'block':>14} {'N':>7} " + " ".join(f"{s:>15}" for s in short + ['OR']))
    for name, r0, r1 in blocks:
        mr = bd & (D["run"] >= r0) & (D["run"] <= r1)
        lo_m = mr & (D["lead_pt"] >= 450) & (D["lead_pt"] < 550)
        hi_m = mr & (D["lead_pt"] >= 600)
        if lo_m.sum() < 20:
            continue
        cells = []
        for i in range(nn):
            cells.append(f"{bit(D, i)[lo_m].mean():.3f}|{bit(D, i)[hi_m].mean() if hi_m.any() else np.nan:.3f}")
        cells.append(f"{OR(D)[lo_m].mean():.3f}|{OR(D)[hi_m].mean() if hi_m.any() else np.nan:.3f}")
        print(f"{name:>14} {lo_m.sum():7d} " + " ".join(f"{c:>15}" for c in cells))
    mq_lo = bq & (Q["lead_pt"] >= 450) & (Q["lead_pt"] < 550)
    mq_hi = bq & (Q["lead_pt"] >= 600)
    cells = [f"{weff(Q['weight'][mq_lo], bit(Q, i)[mq_lo]):.3f}|{weff(Q['weight'][mq_hi], bit(Q, i)[mq_hi]):.3f}" for i in range(nn)]
    cells.append(f"{weff(Q['weight'][mq_lo], OR(Q)[mq_lo]):.3f}|{weff(Q['weight'][mq_hi], OR(Q)[mq_hi]):.3f}")
    print(f"{'QCD MC':>14} {mq_lo.sum():7d} " + " ".join(f"{c:>15}" for c in cells))

    i425 = next(i for i, l in enumerate(legs) if l.startswith("AK8PFJet425"))
    print(f"\n[3] {short[i425]} and OR efficiency vs leading-jet mSD  (data / MC)")
    for lo, hi in ((450, 550), (600, 1000)):
        print(f"  lead pT {lo}-{hi}")
        for m0, m1 in zip(MSD[:-1], MSD[1:]):
            md = bd & (D["lead_pt"] >= lo) & (D["lead_pt"] < hi) & (D["lead_msd"] >= m0) & (D["lead_msd"] < m1)
            mq = bq & (Q["lead_pt"] >= lo) & (Q["lead_pt"] < hi) & (Q["lead_msd"] >= m0) & (Q["lead_msd"] < m1)
            if md.sum() < 30:
                continue
            print(f"    mSD {m0:>3}-{m1:<3} N={md.sum():6d}  425: {bit(D, i425)[md].mean():.3f}/"
                  f"{weff(Q['weight'][mq], bit(Q, i425)[mq]):.3f}   OR: {OR(D)[md].mean():.3f}/"
                  f"{weff(Q['weight'][mq], OR(Q)[mq]):.3f}")


if __name__ == "__main__":
    main()
