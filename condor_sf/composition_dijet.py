"""Process composition of the dijet tag-and-probe (HH4b QCD) control region.

Reads dijet_tp/<year>/*.coffea (dijet_tp_study.py; data + all MC samples), keeps
tagged events (control path fired + matched tag), and per region and leading-jet
pT window (inside the mSD window) reports lumi-normalised MC yields by process,
their fractions, and MC/data. The control path is prescaled, so MC is scaled to
its effective (prescale-weighted) luminosity, --lumi-fb (from brilcalc).

Usage (coffea apptainer):  python3 composition_dijet.py --year 2024 --lumi-fb <L_eff>
"""
import argparse, glob, json, os
import numpy as np
from coffea import util
import scale_factor_2d as sf

HERE = os.path.dirname(os.path.abspath(__file__))
XS = json.load(open(os.path.join(HERE, "..", "xsec.json")))
GROUPS = [("QCD multijet", ("QCD_HT",)), ("ttbar", ("TTto",)), ("W(qq)+jets", ("Wto2Q",)),
          ("Z(qq)+jets", ("Zto2Q",)), ("single top", ("TW", "TbarW", "TBbar", "TbarB")), ("VV", ("WW", "WZ", "ZZ"))]
WINDOWS = [(300, 1000, "lead pT >= 300"), (450, 1000, "lead pT >= 450")]
COLS = ["lead_pt", "lead_msd", "score", "xbb", "xcc", "ref", "weight"]


def group(ds):
    for g, pre in GROUPS:
        if ds.startswith(pre):
            return g
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", default="2024")
    ap.add_argument("--lumi-fb", type=float, required=True, help="effective lumi of the control path")
    a = ap.parse_args()
    data = {c: [] for c in COLS}; mc = {}; sumw = {}
    for f in sorted(glob.glob(os.path.join(HERE, "dijet_tp", a.year, "*.coffea"))):
        o = util.load(f)
        for ds, c in o.items():
            if ds == "__meta__":
                continue
            if group(ds) is None:
                for k in COLS:
                    data[k].append(np.asarray(c.get(k, [])))
                continue
            mc.setdefault(ds, {k: [] for k in COLS})
            sumw[ds] = sumw.get(ds, 0.0) + float(c.get("_sumw", 0.0))
            for k in COLS:
                mc[ds][k].append(np.asarray(c.get(k, [])))
    D = {k: np.concatenate(v) for k, v in data.items()}
    M = {}
    for ds, c in mc.items():
        cc = {k: np.concatenate(v) for k, v in c.items()}
        cc["weight"] = cc["weight"] * XS[ds.replace("toInf", "")] * 1000.0 * a.lumi_fb / sumw[ds]
        M[ds] = cc
    missing = [g for g, _ in GROUPS if not any(group(ds) == g for ds in M)]
    print(f"{a.year}: data {len(D['lead_pt'])} tagged events, MC samples {len(M)}; "
          f"L_eff = {a.lumi_fb:.4f} fb^-1; groups missing: {missing or 'none'}")

    def mask(c, r, lo, hi):
        wp = sf.TXBB_WP
        reg = {"fail": c["score"] < wp, "pass_bb": (c["score"] >= wp) & (c["xbb"] > c["xcc"]),
               "pass_cc": (c["score"] >= wp) & (c["xcc"] > c["xbb"])}[r]
        return (reg & c["ref"].astype(bool) & (c["lead_pt"] >= lo) & (c["lead_pt"] < hi)
                & (c["lead_msd"] >= sf.MSD_MIN_AN) & (c["lead_msd"] < sf.MSD_MAX_AN))

    for lo, hi, lab in WINDOWS:
        for r in ("fail", "pass_bb", "pass_cc"):
            nd = int(mask(D, r, lo, hi).sum())
            y = {g: 0.0 for g, _ in GROUPS}; y2 = {g: 0.0 for g, _ in GROUPS}
            for ds, c in M.items():
                m = mask(c, r, lo, hi); g = group(ds)
                y[g] += c["weight"][m].sum(); y2[g] += (c["weight"][m] ** 2).sum()
            tot = sum(y.values())
            print(f"\n== {lab}, {r}: data {nd}   MC {tot:.0f}   MC/data {tot / max(nd, 1):.3f}")
            for g, _ in GROUPS:
                print(f"   {g:14s} {y[g]:12.1f} ± {np.sqrt(y2[g]):8.1f}   {y[g] / tot:7.2%}")


if __name__ == "__main__":
    main()
