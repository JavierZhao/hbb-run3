"""Apply the 2D (mSD, pT) trigger scale factors to MC bin-wise and test closure.

The 2D SF map is derived as SF(i,j) = eff_data(i,j) / eff_mc(i,j), so applying it
back in the *same* 2D binning reproduces the data efficiency exactly and tests
nothing. The physically meaningful check is whether the 2D map also corrects the
MC in projections it was NOT fit to:

  - efficiency vs leading-jet pT
  - efficiency vs leading-jet mSD
  - efficiency vs TXbbcc tagger score

For each MC event that passes the trigger OR, we look up SF(mSD_i, pT_i) from the
2D map and use it as a weight on the numerator:

    eff_mc_scaled(bin) = sum_{pass events in bin} SF(mSD_i, pT_i) / N_baseline(bin)

Closure means eff_mc_scaled / eff_data ~ 1 in every projection bin.

Inputs are the canonical merged coffea files written by scale_factor_2d.py /
merge_sf_2d_batches.py:
    sf_2d_<Y>/output/sf_2d_<Y>_Inclusive_<region>_<mc>_{data,mc}.coffea

Usage:
    python3 apply_sf_closure.py --year 2024 --region fail --mc-sample ttbar
    python3 apply_sf_closure.py --year 2024 --region all --mc-sample ttbar
    python3 apply_sf_closure.py --all-years --region fail --mc-sample ttbar
"""
from __future__ import annotations
import argparse
import json
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from coffea import util  # noqa: E402
import scale_factor_2d as sf  # noqa: E402
from plot_style import use_compact  # noqa: E402

use_compact()  # scale_factor_2d applies hep.style.ROOT at import — too big for these panels

VAR = "pt_vs_msd"

# Projection binnings (independent of the 2D SF binning — that's the point).
PROJ = {
    "pt":    dict(bins=np.array([450, 500, 550, 600, 700, 850, 1000]),
                  label=r"Leading jet $p_{T}$ [GeV]", src="y"),
    "msd":   dict(bins=np.array([40, 60, 80, 100, 120, 160, 220, 300]),
                  label=r"Leading jet $m_{SD}$ [GeV]", src="x"),
    "score": dict(bins=np.linspace(0.0, 1.0, 11),
                  label=r"Leading jet $TX_{bbcc}$ score", src="score"),
}


def _arrays(out):
    """Pull baseline + numerator (msd, pt, score) arrays from a coffea output."""
    b = out["Baseline"][VAR]
    n = out["Numerator"][VAR]
    return (
        dict(x=np.asarray(b["x"], float), y=np.asarray(b["y"], float),
             score=np.asarray(b["score"], float)),
        dict(x=np.asarray(n["pass_x"], float), y=np.asarray(n["pass_y"], float),
             score=np.asarray(n["pass_score"], float)),
    )


def build_sf_map(base_d, pass_d, base_m, pass_m, edges_x, edges_y):
    """2D SF map + per-bin efficiencies. Returns (sf, eff_data, eff_mc, n_d, n_m)."""
    hb_d, _, _ = np.histogram2d(base_d["x"], base_d["y"], bins=[edges_x, edges_y])
    hp_d, _, _ = np.histogram2d(pass_d["x"], pass_d["y"], bins=[edges_x, edges_y])
    hb_m, _, _ = np.histogram2d(base_m["x"], base_m["y"], bins=[edges_x, edges_y])
    hp_m, _, _ = np.histogram2d(pass_m["x"], pass_m["y"], bins=[edges_x, edges_y])
    with np.errstate(divide="ignore", invalid="ignore"):
        eff_d = np.where(hb_d > 0, hp_d / hb_d, np.nan)
        eff_m = np.where(hb_m > 0, hp_m / hb_m, np.nan)
        sf_map = np.where((eff_m > 0) & np.isfinite(eff_d), eff_d / eff_m, np.nan)
    return sf_map, eff_d, eff_m, hb_d, hb_m


def lookup_sf(sf_map, edges_x, edges_y, xs, ys, fill=1.0):
    """Per-event SF weight from the 2D map (events outside the map get `fill`)."""
    ix = np.digitize(xs, edges_x) - 1
    iy = np.digitize(ys, edges_y) - 1
    ok = (ix >= 0) & (ix < len(edges_x) - 1) & (iy >= 0) & (iy < len(edges_y) - 1)
    w = np.full(len(xs), fill, dtype=float)
    vals = sf_map[ix[ok], iy[ok]]
    vals = np.where(np.isfinite(vals), vals, fill)
    w[ok] = vals
    return w


def _binom_err(k, n):
    with np.errstate(divide="ignore", invalid="ignore"):
        eff = np.where(n > 0, k / n, np.nan)
        err = np.where(n > 0, np.sqrt(np.clip(eff * (1 - eff), 0, None) / n), np.nan)
    return eff, err


def closure_for_projection(proj, base_d, pass_d, base_m, pass_m, w_pass_m):
    """Efficiencies in one 1D projection: data, raw MC, SF-scaled MC."""
    key, bins = proj["src"], proj["bins"]
    nb_d, _ = np.histogram(base_d[key], bins=bins)
    np_d, _ = np.histogram(pass_d[key], bins=bins)
    nb_m, _ = np.histogram(base_m[key], bins=bins)
    np_m, _ = np.histogram(pass_m[key], bins=bins)
    # SF-weighted numerator for MC
    np_m_w, _ = np.histogram(pass_m[key], bins=bins, weights=w_pass_m)

    eff_d, err_d = _binom_err(np_d, nb_d)
    eff_m, err_m = _binom_err(np_m, nb_m)
    with np.errstate(divide="ignore", invalid="ignore"):
        eff_m_s = np.where(nb_m > 0, np_m_w / nb_m, np.nan)
        # scale the raw MC stat error by the same factor
        err_m_s = np.where(eff_m > 0, err_m * (eff_m_s / eff_m), np.nan)
    return dict(bins=bins, eff_d=eff_d, err_d=err_d, eff_m=eff_m, err_m=err_m,
                eff_m_s=eff_m_s, err_m_s=err_m_s, n_d=nb_d, n_m=nb_m)


def plot_closure(res, proj, title, out_png):
    bins = res["bins"]
    ctr = 0.5 * (bins[1:] + bins[:-1])
    xerr = 0.5 * np.diff(bins)

    fig, (ax, rax) = plt.subplots(
        2, 1, figsize=(8, 7), sharex=True,
        gridspec_kw=dict(height_ratios=[3, 1], hspace=0.08))

    ax.errorbar(ctr, res["eff_d"], yerr=res["err_d"], xerr=xerr, fmt="o",
                color="k", label="Data", zorder=3)
    ax.errorbar(ctr, res["eff_m"], yerr=res["err_m"], xerr=xerr, fmt="s",
                color="tab:blue", alpha=0.75, label="MC (raw)")
    ax.errorbar(ctr, res["eff_m_s"], yerr=res["err_m_s"], xerr=xerr, fmt="^",
                color="tab:red", label=r"MC $\times$ SF(2D)")
    ax.set_ylabel("Trigger efficiency")
    ax.set_title(title, fontsize=11)
    ax.legend(fontsize=10, loc="lower right")
    ax.grid(alpha=0.3)
    lo = np.nanmin([np.nanmin(res["eff_d"]), np.nanmin(res["eff_m"])])
    ax.set_ylim(max(0.0, lo - 0.08), 1.02)

    with np.errstate(divide="ignore", invalid="ignore"):
        r_raw = np.where(res["eff_d"] > 0, res["eff_m"] / res["eff_d"], np.nan)
        r_scl = np.where(res["eff_d"] > 0, res["eff_m_s"] / res["eff_d"], np.nan)
        r_err = np.where(res["eff_d"] > 0, res["err_m_s"] / res["eff_d"], np.nan)
    rax.axhline(1.0, color="k", ls="--", lw=1)
    rax.errorbar(ctr, r_raw, xerr=xerr, fmt="s", color="tab:blue", alpha=0.75)
    rax.errorbar(ctr, r_scl, yerr=r_err, xerr=xerr, fmt="^", color="tab:red")
    rax.set_ylabel("MC / Data", fontsize=10)
    rax.set_xlabel(proj["label"])
    rax.set_ylim(0.88, 1.12)
    rax.grid(alpha=0.3)

    fig.savefig(out_png, dpi=180, bbox_inches="tight")
    plt.close(fig)
    return r_scl, r_raw


def run(year, region, mc_sample, sf_dir, outdir, coffea_dir=None):
    out_dir_y = coffea_dir or os.path.join(sf_dir, f"sf_2d_{year}", "output")
    pre = f"sf_2d_{year}_Inclusive_{region}_{mc_sample}_"
    f_d = os.path.join(out_dir_y, pre + "data.coffea")
    f_m = os.path.join(out_dir_y, pre + "mc.coffea")
    if not (os.path.exists(f_d) and os.path.exists(f_m)):
        print(f"[{year}/{region}/{mc_sample}] missing coffea — skip")
        return None

    out_d, out_m = util.load(f_d), util.load(f_m)
    base_d, pass_d = _arrays(out_d)
    base_m, pass_m = _arrays(out_m)

    ex = np.asarray(sf.trig_vars_2d[VAR]["axis_x"].edges, float)
    ey = np.asarray(sf.trig_vars_2d[VAR]["axis_y"].edges, float)
    sf_map, eff_d2, eff_m2, nb_d2, nb_m2 = build_sf_map(
        base_d, pass_d, base_m, pass_m, ex, ey)

    # Per-event SF weight for MC numerator events
    w_pass_m = lookup_sf(sf_map, ex, ey, pass_m["x"], pass_m["y"])

    tag = f"{year}_{region}_{mc_sample}"
    os.makedirs(outdir, exist_ok=True)
    summary = {"year": year, "region": region, "mc_sample": mc_sample,
               "n_data_baseline": int(len(base_d["x"])),
               "n_mc_baseline": int(len(base_m["x"])),
               "sf_map_min": float(np.nanmin(sf_map)),
               "sf_map_max": float(np.nanmax(sf_map)),
               "projections": {}}

    for pname, proj in PROJ.items():
        res = closure_for_projection(proj, base_d, pass_d, base_m, pass_m, w_pass_m)
        png = os.path.join(outdir, f"closure_{tag}_{pname}.png")
        r_scl, r_raw = plot_closure(
            res, proj, f"{year} {region} ({mc_sample}) — closure vs {pname}", png)
        # closure quality: max |ratio-1| over bins with data
        good = np.isfinite(r_scl)
        summary["projections"][pname] = {
            "max_dev_scaled": float(np.nanmax(np.abs(r_scl[good] - 1))) if good.any() else None,
            "max_dev_raw": float(np.nanmax(np.abs(r_raw[good] - 1))) if good.any() else None,
            "mean_dev_scaled": float(np.nanmean(np.abs(r_scl[good] - 1))) if good.any() else None,
            "mean_dev_raw": float(np.nanmean(np.abs(r_raw[good] - 1))) if good.any() else None,
            "png": os.path.basename(png),
        }
        print(f"  [{tag}/{pname}] max|MC/Data-1|: raw={summary['projections'][pname]['max_dev_raw']:.4f} "
              f"-> scaled={summary['projections'][pname]['max_dev_scaled']:.4f}")

    # 2D SF map figure (the input to the closure)
    fig, ax = plt.subplots(figsize=(7, 5))
    m = ax.pcolormesh(ex, ey, np.ma.masked_invalid(sf_map).T, cmap="RdBu_r",
                      vmin=0.85, vmax=1.15)
    fig.colorbar(m, ax=ax, label="SF = $\\varepsilon_{data}/\\varepsilon_{MC}$")
    for i in range(len(ex) - 1):
        for j in range(len(ey) - 1):
            if np.isfinite(sf_map[i, j]):
                ax.text(0.5 * (ex[i] + ex[i + 1]), 0.5 * (ey[j] + ey[j + 1]),
                        f"{sf_map[i,j]:.3f}", ha="center", va="center", fontsize=7)
    ax.set_xlabel(r"Leading jet $m_{SD}$ [GeV]")
    ax.set_ylabel(r"Leading jet $p_{T}$ [GeV]")
    ax.set_title(f"{year} {region} ({mc_sample}) — 2D SF map applied", fontsize=11)
    p2d = os.path.join(outdir, f"sfmap_{tag}.png")
    fig.savefig(p2d, dpi=180, bbox_inches="tight")
    plt.close(fig)
    summary["sfmap_png"] = os.path.basename(p2d)
    return summary


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", default="2024")
    ap.add_argument("--all-years", action="store_true")
    ap.add_argument("--region", default="fail", help="fail|pass_bb|pass_cc|all")
    ap.add_argument("--mc-sample", default="ttbar")
    ap.add_argument("--sf-dir", default=os.path.dirname(os.path.abspath(__file__)))
    ap.add_argument("--coffea-dir", default=None,
                    help="Directory holding the canonical *_data/_mc.coffea files. "
                         "Overrides <sf-dir>/sf_2d_<year>/output (used on condor, "
                         "where the transferred dir lands as ./output).")
    ap.add_argument("--outdir", default=None)
    args = ap.parse_args()

    years = ["2022", "2022EE", "2023", "2023BPix", "2024"] if args.all_years else [args.year]
    regions = ["fail", "pass_bb", "pass_cc"] if args.region == "all" else [args.region]
    outdir = args.outdir or os.path.join(args.sf_dir, "figures_sf_closure")

    all_summaries = []
    for y in years:
        for r in regions:
            s = run(y, r, args.mc_sample, args.sf_dir, outdir, args.coffea_dir)
            if s:
                all_summaries.append(s)

    if all_summaries:
        jp = os.path.join(outdir, "closure_summary.json")
        with open(jp, "w") as f:
            json.dump(all_summaries, f, indent=2)
        print(f"\nWrote {len(all_summaries)} closure summaries -> {jp}")
        print(f"Figures under {outdir}")


if __name__ == "__main__":
    main()
