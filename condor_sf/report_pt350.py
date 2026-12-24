"""Efficiency and SF at a lowered pT threshold, plus candidate-trigger gains.

Reports, per region and per trigger leg:
  - the CUMULATIVE efficiency/SF above a threshold (what a lowered analysis cut
    would actually see), and
  - the DIFFERENTIAL efficiency/SF inside an interval such as 350-450, which is
    the region newly admitted by lowering the cut and where the turn-on lives.
    The cumulative number above 450 is dominated by the high-pT plateau, so it
    hides how bad the newly-added slice is; both are needed to judge the change.

If the input was produced with --extra-triggers, it also reports each candidate
leg's standalone efficiency, its MARGINAL gain (events it adds that the nominal
OR misses), and the augmented-OR efficiency and SF.

A candidate whose standalone efficiency stays far below its kinematic
expectation at high pT is almost certainly PRESCALED and unusable in the
analysis OR; the high-pT column is printed so that shows up.

Usage:
    python3 report_pt350.py --year 2024 --tag _pt350 --coffea-dir sf_2d_2024/output
    python3 report_pt350.py --year 2024 --tag _trigstudy --coffea-dir sf_2d_2024/output
"""
from __future__ import annotations
import argparse
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from coffea import util  # noqa: E402
import scale_factor_2d as sf  # noqa: E402

VAR = "pt_vs_msd"
WINDOWS = [
    ("pT>=350 (cumulative)", 350.0, 1e9),
    ("350-450 (new slice)", 350.0, 450.0),
    ("pT>=450 (nominal)", 450.0, 1e9),
    ("pT>=550 (plateau)", 550.0, 1e9),
]


def _base(out):
    b = out["Baseline"][VAR]
    return np.asarray(b["y"], float), np.asarray(b["x"], float)


def _pass(out, key, trigger=None):
    if key == "PerTrigger":
        node = out["PerTrigger"][trigger][VAR]
    else:
        node = out[key][VAR]
    return np.asarray(node["pass_y"], float), np.asarray(node["pass_x"], float)


def _count(pt, msd, lo, hi, msd_min, msd_max):
    return int(np.sum((pt >= lo) & (pt < hi) & (msd >= msd_min) & (msd < msd_max)))


def eff_sf(out_d, out_m, key, lo, hi, trigger=None,
           msd_min=None, msd_max=None):
    msd_min = sf.MSD_MIN_AN if msd_min is None else msd_min
    msd_max = sf.MSD_MAX_AN if msd_max is None else msd_max
    bd_pt, bd_msd = _base(out_d)
    bm_pt, bm_msd = _base(out_m)
    nd = _count(bd_pt, bd_msd, lo, hi, msd_min, msd_max)
    nm = _count(bm_pt, bm_msd, lo, hi, msd_min, msd_max)
    pd_pt, pd_msd = _pass(out_d, key, trigger)
    pm_pt, pm_msd = _pass(out_m, key, trigger)
    kd = _count(pd_pt, pd_msd, lo, hi, msd_min, msd_max)
    km = _count(pm_pt, pm_msd, lo, hi, msd_min, msd_max)
    ed, red = sf.binomial_eff_err(np.array([kd], float), np.array([nd], float))
    em, rem = sf.binomial_eff_err(np.array([km], float), np.array([nm], float))
    s, se = sf.sf_err_from_counts(np.array([kd], float), np.array([nd], float),
                                  np.array([km], float), np.array([nm], float))
    return dict(k_data=kd, n_data=nd, k_mc=km, n_mc=nm,
                eff_data=float(ed[0]), err_data=float(red[0]),
                eff_mc=float(em[0]), err_mc=float(rem[0]),
                sf=float(s[0]), sf_err=float(se[0]))


def report(year, region, mc_sample, tag, coffea_dir, writer=None):
    """Print the efficiency/SF tables for one (year, region).

    Note on candidate gains: the per-trigger arrays are unordered per-event
    dumps, so a per-leg *exclusive* gain (events only this leg catches) would
    need per-event bookkeeping the processor does not store. What is reported
    instead is each candidate's standalone efficiency plus the single
    (augmented OR - nominal OR) difference for the candidate set as a whole.
    """
    pre = os.path.join(coffea_dir, f"sf_2d_{year}_Inclusive_{region}_{mc_sample}{tag}_")
    f_d, f_m = pre + "data.coffea", pre + "mc.coffea"
    if not (os.path.exists(f_d) and os.path.exists(f_m)):
        print(f"[{year}/{region}] missing {os.path.basename(f_d)} or _mc — skip")
        return False
    out_d, out_m = util.load(f_d), util.load(f_m)

    nominal = list(sf.trigger_dict_periods[year])
    present = list(out_d.get("PerTrigger", {}).keys())
    extras = [t for t in present if t not in nominal]
    has_aug = ("AugmentedNumerator" in out_d
               and len(out_d["AugmentedNumerator"][VAR]["pass_y"]) > 0)

    print(f"\n{'='*100}")
    print(f"{year}  {region}  ({mc_sample}{tag})")
    print(f"{'='*100}")

    for wname, lo, hi in WINDOWS:
        r = eff_sf(out_d, out_m, "Numerator", lo, hi)
        if r["n_data"] == 0:
            continue
        print(f"\n--- {wname}   [N_data={r['n_data']:,}  N_MC={r['n_mc']:,}]")
        print(f"    {'leg':<62} {'eff data':>16} {'eff MC':>16} {'SF':>16}")
        rows = [("Combined OR (nominal)", r)]
        for t in nominal:
            if t in present:
                rows.append((t, eff_sf(out_d, out_m, "PerTrigger", lo, hi, trigger=t)))
        if has_aug:
            rows.append(("Augmented OR (+candidates)",
                         eff_sf(out_d, out_m, "AugmentedNumerator", lo, hi)))
        for t in extras:
            rows.append(("  cand: " + t,
                         eff_sf(out_d, out_m, "PerTrigger", lo, hi, trigger=t)))
        for name, x in rows:
            print(f"    {name[:62]:<62} "
                  f"{x['eff_data']:>8.4f}±{x['err_data']:<7.4f} "
                  f"{x['eff_mc']:>8.4f}±{x['err_mc']:<7.4f} "
                  f"{x['sf']:>8.4f}±{x['sf_err']:<7.4f}")
            if writer:
                writer.writerow(dict(year=year, region=region, window=wname,
                                     leg=name.strip(), **x))
        if has_aug:
            nom = rows[0][1]
            aug = next(x for n, x in rows if n.startswith("Augmented"))
            d_eff = aug["eff_data"] - nom["eff_data"]
            print(f"    {'>>> augmented OR gain (data)':<62} {d_eff:>+8.4f} "
                  f"({100*d_eff/max(nom['eff_data'],1e-9):>+.1f}% relative)")
    return True


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", required=True)
    ap.add_argument("--regions", default="fail,pass_bb,pass_cc")
    ap.add_argument("--mc-sample", default="ttbar")
    ap.add_argument("--tag", default="_pt350")
    ap.add_argument("--coffea-dir", required=True)
    ap.add_argument("--csv", default=None)
    args = ap.parse_args()

    fh = writer = None
    if args.csv:
        fh = open(args.csv, "w", newline="")
        writer = csv.DictWriter(fh, fieldnames=[
            "year", "region", "window", "leg", "k_data", "n_data", "k_mc", "n_mc",
            "eff_data", "err_data", "eff_mc", "err_mc", "sf", "sf_err"])
        writer.writeheader()

    n = 0
    for r in [x.strip() for x in args.regions.split(",") if x.strip()]:
        n += bool(report(args.year, r, args.mc_sample, args.tag, args.coffea_dir, writer))
    if fh:
        fh.close()
        print(f"\nCSV -> {args.csv}")
    if not n:
        sys.exit("nothing reported")


if __name__ == "__main__":
    main()
