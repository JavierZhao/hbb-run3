"""Before/after comparison of the 2D trigger scale factors, all years.

"Before" = the production the AN numbers came from: data with no golden-JSON
certification. "After" = the same MC paired with data re-run through the
lumimask (corrections.get_lumimask). The MC side is deliberately identical --
the lumimask touches data only, and the QCD MC already carries the per-event
xsec weights from mc_weights.py -- so any shift here is the data-quality fix
alone, not a mixture of changes.

Produces, per (year, region, denominator):
  - integrated combined-OR SF before and after, via the same code path that
    generated the AN table (generate_per_trigger_efficiency_csv)
  - the 2D (mSD, pT) SF map before, after, and the difference

Usage:
    python3 compare_sf_lumimask.py --outdir figures_lumimask_compare
"""
from __future__ import annotations
import argparse
import csv
import io
import os
import sys
import contextlib

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from coffea import util  # noqa: E402
import scale_factor_2d as sf  # noqa: E402
import mc_weights  # noqa: E402
from plot_style import use_compact  # noqa: E402

use_compact()

VAR = "pt_vs_msd"
YEARS = ["2022", "2022EE", "2023", "2023BPix", "2024"]
REGIONS = ["fail", "pass_bb", "pass_cc"]
DENOMS = ["ttbar", "qcd_muenriched"]

# What the AN currently quotes (tab:trig_sf), keyed (year, region) -> (ttbar, qcd)
AN = {
    ("2022", "fail"): (0.910, 0.906), ("2022", "pass_bb"): (0.949, 0.950),
    ("2022", "pass_cc"): (0.940, 0.937),
    ("2022EE", "fail"): (0.974, 0.943), ("2022EE", "pass_bb"): (0.966, 0.969),
    ("2022EE", "pass_cc"): (0.968, 0.962),
    ("2023", "fail"): (0.987, 0.978), ("2023", "pass_bb"): (0.956, 0.955),
    ("2023", "pass_cc"): (0.979, 0.973),
    ("2023BPix", "fail"): (0.988, 0.979), ("2023BPix", "pass_bb"): (0.974, 0.974),
    ("2023BPix", "pass_cc"): (0.972, 0.966),
    ("2024", "fail"): (0.965, 0.961), ("2024", "pass_bb"): (0.981, 0.981),
    ("2024", "pass_cc"): (0.973, 0.969),
}


def paths(year, region, mc, tag):
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), f"sf_2d_{year}", "output")
    pre = f"sf_2d_{year}_Inclusive_{region}_{mc}"
    # the lumimask re-run stores one data set per (year, region), under ttbar
    data = os.path.join(d, f"sf_2d_{year}_Inclusive_{region}_ttbar{tag}_data.coffea") \
        if tag else os.path.join(d, f"{pre}_data.coffea")
    return data, os.path.join(d, f"{pre}_mc.coffea")


def integrated_sf(out_d, out_m, year, tmpdir):
    """Combined-OR SF over the analysis region, via the AN's own code path."""
    os.makedirs(tmpdir, exist_ok=True)
    with contextlib.redirect_stdout(io.StringIO()):
        sf.generate_per_trigger_efficiency_csv(
            out_d, out_m, sf.trig_vars_2d,
            triggers=sf.trigger_dict_periods[year], save_dir=tmpdir, year="cmp",
            pt_min=sf.PT_MIN_AN, pt_max=sf.PT_MAX_AN,
            msd_min=sf.MSD_MIN_AN, msd_max=sf.MSD_MAX_AN)
    with open(os.path.join(tmpdir, "per_trigger_efficiency_cmp.csv")) as fh:
        for row in csv.reader(fh):
            if row and row[0].startswith("Combined"):
                return float(row[-2]), float(row[-1])
    return float("nan"), float("nan")


def sf_map(out_d, out_m):
    """Weighted 2D SF map on the AN binning."""
    ex = np.asarray(sf.trig_vars_2d[VAR]["axis_x"].edges, float)
    ey = np.asarray(sf.trig_vars_2d[VAR]["axis_y"].edges, float)
    res = []
    for out in (out_d, out_m):
        b, n = out["Baseline"][VAR], out["Numerator"][VAR]
        bx, by = np.asarray(b["x"], float), np.asarray(b["y"], float)
        px, py = np.asarray(n["pass_x"], float), np.asarray(n["pass_y"], float)
        wb = mc_weights.den_weights(b, bx)
        wp = mc_weights.num_weights(n, px)
        hb, _, _, _ = mc_weights.hist2d(bx, by, [ex, ey], wb)
        hp, _, _, _ = mc_weights.hist2d(px, py, [ex, ey], wp)
        with np.errstate(divide="ignore", invalid="ignore"):
            res.append(np.where(hb > 0, hp / hb, np.nan))
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where((res[1] > 0) & np.isfinite(res[0]), res[0] / res[1], np.nan), ex, ey


def fig_compare(before, after, ex, ey, title, out_png):
    diff = after - before
    ix, iy = np.arange(len(ex)), np.arange(len(ey))
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    for a, M, ttl, vmin, vmax, cm in (
            (axes[0], before, "before (no lumimask)", 0.80, 1.05, "RdYlBu_r"),
            (axes[1], after, "after (lumimask)", 0.80, 1.05, "RdYlBu_r"),
            (axes[2], diff, "after − before", -0.05, 0.05, "coolwarm")):
        mesh = a.pcolormesh(ix, iy, np.ma.masked_invalid(M).T, cmap=cm, vmin=vmin, vmax=vmax)
        fig.colorbar(mesh, ax=a)
        for i in range(M.shape[0]):
            for j in range(M.shape[1]):
                if np.isfinite(M[i, j]):
                    a.text(i + .5, j + .5, f"{M[i,j]:+.3f}" if ttl.startswith("after −")
                           else f"{M[i,j]:.3f}", ha="center", va="center", fontsize=6)
        a.set_xticks(ix); a.set_xticklabels([f"{v:.0f}" for v in ex], fontsize=6, rotation=45)
        a.set_yticks(iy); a.set_yticklabels([f"{v:.0f}" for v in ey], fontsize=6)
        a.set_xlabel(r"$m_{SD}$ [GeV]"); a.set_title(ttl, fontsize=10)
    axes[0].set_ylabel(r"$p_T$ [GeV]")
    fig.suptitle(title, y=1.03)
    fig.savefig(out_png, dpi=170, bbox_inches="tight")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default="figures_lumimask_compare")
    ap.add_argument("--tag", default="_lumi")
    ap.add_argument("--years", nargs="+", default=YEARS)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    tmp = os.path.join(a.outdir, ".tmp")
    rows = []

    # Three states, so the two fixes stay separable:
    #   AN      = published: unweighted QCD MC, uncertified data
    #   wMC     = today's MC (QCD xsec-weighted) with the same uncertified data
    #   +lumi   = same MC, data re-run through the golden-JSON lumimask
    print(f"{'year':>9} {'region':>8} {'denom':>15} {'AN':>7} {'wMC':>16} "
          f"{'+lumi':>16} {'d(wgt)':>8} {'d(lumi)':>8}")
    for y in a.years:
        for r in REGIONS:
            for m in DENOMS:
                d_old, f_mc = paths(y, r, m, "")
                d_new, _ = paths(y, r, m, a.tag)
                if not (os.path.exists(d_old) and os.path.exists(f_mc)):
                    print(f"{y:>9} {r:>8} {m:>15}   missing inputs"); continue
                out_m = util.load(f_mc)
                o_old = util.load(d_old)
                s_b, e_b = integrated_sf(o_old, out_m, y, tmp)
                an = AN.get((y, r), (np.nan, np.nan))[0 if m == "ttbar" else 1]
                if os.path.exists(d_new):
                    o_new = util.load(d_new)
                    s_a, e_a = integrated_sf(o_new, out_m, y, tmp)
                    mb, ex, ey = sf_map(o_old, out_m)
                    ma, _, _ = sf_map(o_new, out_m)
                    fig_compare(mb, ma, ex, ey,
                                f"{y} {r} ({m}) — 2D SF, lumimask before/after",
                                os.path.join(a.outdir, f"sfmap_cmp_{y}_{r}_{m}.png"))
                else:
                    s_a = e_a = float("nan")
                print(f"{y:>9} {r:>8} {m:>15} {an:>7.3f} {s_b:>9.4f}±{e_b:<6.4f} "
                      f"{s_a:>9.4f}±{e_a:<6.4f} {s_b-an:>+8.4f} {s_a-s_b:>+8.4f}")
                rows.append(dict(year=y, region=r, denom=m, an_published=an,
                                 weighted_mc=s_b, weighted_mc_err=e_b,
                                 plus_lumimask=s_a, plus_lumimask_err=e_a,
                                 shift_from_weighting=s_b - an,
                                 shift_from_lumimask=s_a - s_b))
    cp = os.path.join(a.outdir, "sf_lumimask_comparison.csv")
    with open(cp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    print(f"\nCSV -> {cp}")


if __name__ == "__main__":
    main()
