"""Regenerate the standard SF figures from already-saved coffea files.

Companion to regenerate_csv_from_coffea.py. The batch fan-out + merge path
(submit_sf_2d_batch.sh -> merge_sf_2d_batches.py / merge_sf_2d_qcd_ptbin.py)
rebuilds the merged coffea and the CSVs, but never re-enters the plotting
branch of scale_factor_2d.main(), so figures_sf_2d/<year>/Inclusive/<region>/
<mc_sample>/ is left empty for anything produced that way. That is why the 2024
QCD muon-enriched figures were missing while every other (year, region,
denominator) combination had them.

Produces, per (year, region, mc_sample):
    scale_factor_pt_vs_msd_2d.png       2D SF map
    scale_factor_pt_vs_msd_2d_unc.png   its statistical uncertainty
    efficiency_vs_pt.png                per-trigger efficiency vs pT
    efficiency_vs_msd.png               per-trigger efficiency vs mSD
    efficiency_vs_score.png             per-trigger efficiency vs TXbbcc

Usage:
    python3 regenerate_figures_from_coffea.py --year 2024 --region all \
        --mc-sample qcd_muenriched \
        --coffea-dir sf_2d_2024/output --fig-dir sf_2d_2024/figures_sf_2d
"""
from __future__ import annotations
import argparse
import os
import sys

import matplotlib
matplotlib.use("Agg")

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import scale_factor_2d as sf  # noqa: E402
from coffea import util  # noqa: E402

REGIONS = ["fail", "pass_bb", "pass_cc"]


def regen(year, region, mc_sample, coffea_dir, fig_dir,
          data_key=None, mc_key=None):
    """Draw the standard figure set for one (year, region, denominator).

    `data_key` / `mc_key` name the coffea files to read, which are not always
    "<mc_sample>": the golden-JSON data re-run is tagged `ttbar_lumi` for every
    denominator (data is denominator-agnostic), and the analysis QCD
    denominator is the `qcd_muenriched_noPT170` merge. `mc_sample` still
    selects the output directory, so the downstream appendix builder is
    unchanged.
    """
    data_key = data_key or mc_sample
    mc_key = mc_key or mc_sample
    pre = os.path.join(coffea_dir, f"sf_2d_{year}_Inclusive_{region}_")
    f_d, f_m = f"{pre}{data_key}_data.coffea", f"{pre}{mc_key}_mc.coffea"
    if not (os.path.exists(f_d) and os.path.exists(f_m)):
        missing = [os.path.basename(f) for f in (f_d, f_m) if not os.path.exists(f)]
        print(f"[{year}/{region}/{mc_sample}] missing {missing} -- skip")
        return False

    out_d, out_m = util.load(f_d), util.load(f_m)
    save_dir = os.path.join(fig_dir, year, "Inclusive", region, mc_sample)
    os.makedirs(save_dir, exist_ok=True)

    # Same calls, same arguments, as the plotting branch of scale_factor_2d.main().
    sf.plot_2d_scale_factors(
        out_d, out_m, sf.trig_vars_2d,
        save_dir=save_dir, year=year, show_img=False)
    # the MC panel title must name the denominator actually drawn; it used to be
    # hardcoded to "QCD MC" even on the ttbar figures
    mc_label = {"ttbar": r"$t\bar{t}$ MC",
                "qcd_muenriched": "QCD MC"}.get(mc_sample, f"{mc_sample} MC")
    sf.plot_1d_efficiency_projections(
        out_d, out_m, sf.trig_vars_2d,
        triggers=sf.trigger_dict_periods[year],
        save_dir=save_dir, year=year, show_img=False,
        pt_min_plateau=sf.PT_MIN_AN, msd_min_plot=sf.MSD_MIN_AN,
        mc_label=mc_label)
    sf.plot_efficiency_vs_score(
        out_d, out_m, sf.trig_vars_2d,
        triggers=sf.trigger_dict_periods[year],
        save_dir=save_dir, year=year, show_img=False,
        pt_min_plateau=sf.PT_MIN_AN, msd_min_plateau=sf.MSD_MIN_AN)

    n = len([f for f in os.listdir(save_dir) if f.endswith(".png")])
    print(f"[{year}/{region}/{mc_sample}] wrote {n} figures -> {save_dir}")
    return True


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", required=True)
    ap.add_argument("--region", default="all", help="fail|pass_bb|pass_cc|all")
    ap.add_argument("--mc-sample", default="qcd_muenriched")
    ap.add_argument("--coffea-dir", required=True)
    ap.add_argument("--fig-dir", required=True)
    ap.add_argument("--data-key", default=None,
                    help="coffea key for the data side (default: --mc-sample). "
                         "Use ttbar_lumi for the golden-JSON re-run.")
    ap.add_argument("--mc-key", default=None,
                    help="coffea key for the MC side (default: --mc-sample). "
                         "Use qcd_muenriched_noPT170 for the analysis QCD merge.")
    args = ap.parse_args()

    regions = REGIONS if args.region == "all" else [args.region]
    ok = sum(regen(args.year, r, args.mc_sample, args.coffea_dir, args.fig_dir,
                   data_key=args.data_key, mc_key=args.mc_key)
             for r in regions)
    print(f"\nRegenerated {ok}/{len(regions)} region(s).")


if __name__ == "__main__":
    main()
