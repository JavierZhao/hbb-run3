"""Three MC treatments of the pT-binned QCD denominator, side by side.

  unw      raw counts, every pT bin unweighted          (what the AN table used)
  wall     each bin scaled by xsec / sum-of-genWeights
  noPT170  the same, dropping PT_170to300

The data side is the golden-JSON lumimask re-run in all three, so the only thing
varying is the MC weighting. ttbar is shown for reference: it is a single dataset,
so weighting cancels and it is identical in all three by construction.

Usage:
    python3 compare_qcd_weighting.py --outdir figures_qcd_weighting
"""
from __future__ import annotations
import argparse, contextlib, csv, io, os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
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
VARIANTS = [("unw", "unweighted"), ("wall", "weighted"), ("noPT170", "weighted, no 170-300")]


def d(year):
    return os.path.join(os.path.dirname(os.path.abspath(__file__)), f"sf_2d_{year}", "output")


def integrated(out_d, out_m, year, tmp):
    os.makedirs(tmp, exist_ok=True)
    with contextlib.redirect_stdout(io.StringIO()):
        sf.generate_per_trigger_efficiency_csv(
            out_d, out_m, sf.trig_vars_2d, triggers=sf.trigger_dict_periods[year],
            save_dir=tmp, year="cmp", pt_min=sf.PT_MIN_AN, pt_max=sf.PT_MAX_AN,
            msd_min=sf.MSD_MIN_AN, msd_max=sf.MSD_MAX_AN)
    with open(os.path.join(tmp, "per_trigger_efficiency_cmp.csv")) as fh:
        for row in csv.reader(fh):
            if row and row[0].startswith("Combined"):
                return float(row[-2]), float(row[-1])
    return float("nan"), float("nan")


def sfmap(out_d, out_m):
    ex = np.asarray(sf.trig_vars_2d[VAR]["axis_x"].edges, float)
    ey = np.asarray(sf.trig_vars_2d[VAR]["axis_y"].edges, float)
    eff = []
    for o in (out_d, out_m):
        b, n = o["Baseline"][VAR], o["Numerator"][VAR]
        bx, by = np.asarray(b["x"], float), np.asarray(b["y"], float)
        px, py = np.asarray(n["pass_x"], float), np.asarray(n["pass_y"], float)
        hb, _, _, _ = mc_weights.hist2d(bx, by, [ex, ey], mc_weights.den_weights(b, bx))
        hp, _, _, _ = mc_weights.hist2d(px, py, [ex, ey], mc_weights.num_weights(n, px))
        with np.errstate(divide="ignore", invalid="ignore"):
            eff.append(np.where(hb > 0, hp / hb, np.nan))
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where((eff[1] > 0) & np.isfinite(eff[0]), eff[0] / eff[1], np.nan), ex, ey


def fig_three(maps, ex, ey, title, out_png):
    ix, iy = np.arange(len(ex)), np.arange(len(ey))
    # 2x2 rather than 1x4: four panels in a row are so wide that each one is tiny
    # once the figure is scaled onto a slide.
    fig, axes2 = plt.subplots(2, 2, figsize=(9.4, 7.4))
    axes = axes2.ravel()
    panels = [(maps[0], "unweighted", 0.80, 1.10, "RdYlBu_r"),
              (maps[1], "weighted (all bins)", 0.80, 1.10, "RdYlBu_r"),
              (maps[2], "weighted, no PT_170to300", 0.80, 1.10, "RdYlBu_r"),
              (maps[2] - maps[1], "difference: (no 170-300) − (all bins)",
               -0.05, 0.05, "coolwarm")]
    for a, (M, ttl, vmin, vmax, cm) in zip(axes, panels):
        mesh = a.pcolormesh(ix, iy, np.ma.masked_invalid(M).T, cmap=cm, vmin=vmin, vmax=vmax)
        fig.colorbar(mesh, ax=a)
        for i in range(M.shape[0]):
            for j in range(M.shape[1]):
                if np.isfinite(M[i, j]):
                    a.text(i + .5, j + .5, f"{M[i,j]:+.3f}" if "difference" in ttl else f"{M[i,j]:.3f}",
                           ha="center", va="center", fontsize=7)
        a.set_xticks(ix); a.set_yticks(iy)
        a.set_yticklabels([f"{v:.0f}" for v in ey])
        a.set_title(ttl)
        if "difference" in ttl:
            big = np.nanmax(np.abs(M))
            if big > vmax:
                a.set_title(f"{ttl}\n(colour saturates at ±{vmax:g}; "
                            f"largest cell {np.nanmin(M):+.3f})", fontsize=8)
    # only the bottom row carries x labels; on the top row the rotated ticks
    # would run into the titles of the row beneath.
    for a in axes2[0]:
        a.set_xticklabels([])
    for a in axes2[1]:
        a.set_xticklabels([f"{v:.0f}" for v in ex], rotation=45)
        a.set_xlabel(r"$m_{SD}$ [GeV]")
    for a in axes2[:, 0]:
        a.set_ylabel(r"$p_T$ [GeV]")
    fig.suptitle(title, y=1.03)
    fig.savefig(out_png, dpi=170, bbox_inches="tight"); plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default="figures_qcd_weighting")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    tmp = os.path.join(a.outdir, ".tmp")
    rows = []
    hdr = f"{'year':>9} {'region':>8} {'ttbar':>16} " + "".join(f"{lab:>22}" for _, lab in VARIANTS)
    print(hdr)
    for y in YEARS:
        for r in REGIONS:
            dat = os.path.join(d(y), f"sf_2d_{y}_Inclusive_{r}_ttbar_lumi_data.coffea")
            if not os.path.exists(dat):
                print(f"{y:>9} {r:>8}   no lumimask data"); continue
            od = util.load(dat)
            tt = os.path.join(d(y), f"sf_2d_{y}_Inclusive_{r}_ttbar_mc.coffea")
            s_tt, e_tt = integrated(od, util.load(tt), y, tmp) if os.path.exists(tt) else (np.nan, np.nan)
            cells, maps, vals = [], [], {}
            for tag, _ in VARIANTS:
                p = os.path.join(d(y), f"sf_2d_{y}_Inclusive_{r}_qcd_muenriched_{tag}_mc.coffea")
                if not os.path.exists(p):
                    cells.append(f"{'--':>22}"); maps.append(None); continue
                om = util.load(p)
                s, e = integrated(od, om, y, tmp)
                vals[tag] = (s, e)
                cells.append(f"{s:>13.4f}±{e:<8.4f}")
                m, ex, ey = sfmap(od, om); maps.append(m)
            print(f"{y:>9} {r:>8} {s_tt:>9.4f}±{e_tt:<6.4f} " + "".join(cells))
            if all(m is not None for m in maps):
                fig_three(maps, ex, ey, f"{y} {r} — QCD denominator, three MC treatments",
                          os.path.join(a.outdir, f"qcdw_{y}_{r}.png"))
            rows.append(dict(year=y, region=r, ttbar=s_tt, ttbar_err=e_tt,
                             **{f"qcd_{t}": vals.get(t, (np.nan, np.nan))[0] for t, _ in VARIANTS},
                             **{f"qcd_{t}_err": vals.get(t, (np.nan, np.nan))[1] for t, _ in VARIANTS}))
    cp = os.path.join(a.outdir, "qcd_weighting_comparison.csv")
    with open(cp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    print(f"\nCSV -> {cp}")


if __name__ == "__main__":
    main()
