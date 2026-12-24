"""Why is the fail-region SF low?  Per-HLT-leg efficiency in data vs ttbar,
fail region split at TXbb = 0.4, from the inclusive _txbb production.

Usage (coffea apptainer): python3 fail_leg_study.py [--years 2022,2024]
"""
import argparse, glob, os, contextlib, io
import numpy as np
from coffea import util
import txbb_study as t
import scale_factor_2d as sfm

VAR = t.VAR
PTS = [(350, 400), (400, 450), (450, 500), (500, 600), (450, 1000)]


def files(year):
    pre = os.path.join(t.HERE, f"sf_2d_{year}", "output", f"sf_2d_{year}_Inclusive_inclusive_")
    d = sorted(p for k in t.MUON_KEYS[year]
               for p in glob.glob(f"{pre}ttbar{t.TAG}_{k}_b[0-9][0-9]_data.coffea"))
    m = sorted(glob.glob(f"{pre}ttbar{t.TAG}_mc_b[0-9][0-9]_mc.coffea"))
    return d, m


def collect(paths, trigs):
    B = {k: [] for k in ("pt", "msd", "bb", "bbcc")}
    P = {tr: {k: [] for k in ("pt", "msd", "bb", "bbcc")} for tr in trigs + ["OR"]}
    for p in paths:
        o = util.load(p)
        b = o["Baseline"][VAR]
        for k, s in (("pt", "y"), ("msd", "x"), ("bb", "score_bb"), ("bbcc", "score")):
            B[k].append(np.asarray(b[s], float))
        srcs = [(tr, o["PerTrigger"][tr][VAR]) for tr in trigs] + [("OR", o["Numerator"][VAR])]
        for tr, n in srcs:
            for k, s in (("pt", "pass_y"), ("msd", "pass_x"), ("bb", "pass_score_bb"),
                         ("bbcc", "pass_score")):
                P[tr][k].append(np.asarray(n[s], float))
    cat = lambda d: {k: np.concatenate(v) for k, v in d.items()}  # noqa: E731
    return cat(B), {tr: cat(v) for tr, v in P.items()}


def count(d, lo, hi, bbsel):
    m = ((d["bbcc"] < sfm.TXBB_WP) & (d["pt"] >= lo) & (d["pt"] < hi)
         & (d["msd"] >= t.MSD_LO) & (d["msd"] < t.MSD_HI))
    m &= (d["bb"] < 0.4) if bbsel == "lt" else (d["bb"] >= 0.4)
    return m.sum()


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--years", default=",".join(t.YEARS))
    a = ap.parse_args()
    for year in a.years.split(","):
        fd, fm = files(year)
        # the _txbb production predates the 2024 380-leg swap: use what it stored
        stored = list(util.load(fm[0])["PerTrigger"].keys())
        trigs = [tr for tr in stored]
        with contextlib.redirect_stdout(io.StringIO()):
            Bd, Pd = collect(fd, trigs)
            Bm, Pm = collect(fm, trigs)
        short = {tr: tr.replace("_PFAK8ParticleNet", "_PNet").replace("SoftDropMass", "SDM")[:34]
                 for tr in trigs + ["OR"]}
        print(f"\n===== {year}   fail region   (eff data / eff ttbar)")
        for bbsel, lab in (("lt", "TXbb<0.4"), ("ge", "TXbb>=0.4")):
            print(f"  --- {lab}")
            print(f"    {'leg':<35}" + "".join(f"{f'{lo}-{hi}':>16}" for lo, hi in PTS))
            nd = [count(Bd, lo, hi, bbsel) for lo, hi in PTS]
            nm = [count(Bm, lo, hi, bbsel) for lo, hi in PTS]
            print(f"    {'N (data / ttbar)':<35}" + "".join(f"{f'{x}/{y}':>16}" for x, y in zip(nd, nm)))
            for tr in trigs + ["OR"]:
                row = []
                for (lo, hi), n1, n2 in zip(PTS, nd, nm):
                    e1 = count(Pd[tr], lo, hi, bbsel) / max(n1, 1)
                    e2 = count(Pm[tr], lo, hi, bbsel) / max(n2, 1)
                    row.append(f"{e1:.2f}/{e2:.2f}")
                print(f"    {short[tr]:<35}" + "".join(f"{r:>16}" for r in row))


if __name__ == "__main__":
    main()
