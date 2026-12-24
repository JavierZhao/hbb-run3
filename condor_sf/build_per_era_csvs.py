"""Regenerate the per-era-efficiency CSVs that make_per_trigger_tables.py reads.

Prior to this, the CSVs under sf_2d_<year>/output/<year>/Inclusive/<region>/<mc>/
dated from an early, pre-correction production (no golden-JSON lumimask, partial
data, unweighted/no-PT170-drop QCD) and carried no uncertainty companion file for
the QCD side. This regenerates both per_era_efficiency_*.csv (values) and the
_err.csv companion (already supported by scale_factor_2d.generate_per_era_efficiency_csv,
just never called against the corrected files) from the same canonical, verified
inputs that produce Table tab:trig_sf and tab:trig_sf_era in the AN:

    per-era data : sf_2d_<year>/output/sf_2d_<year>_Inclusive_<region>_ttbar_lumi_per_era.coffea
    ttbar MC     : sf_2d_<year>/output/sf_2d_<year>_Inclusive_<region>_ttbar_mc.coffea
    QCD MC       : sf_2d_<year>/output/sf_2d_<year>_Inclusive_<region>_qcd_muenriched_noPT170_mc.coffea

Usage (inside the coffea apptainer):
    python3 build_per_era_csvs.py
"""
from __future__ import annotations
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from coffea import util  # noqa: E402
import scale_factor_2d as sf  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
YEARS = ["2022", "2022EE", "2023", "2023BPix", "2024"]
REGIONS = ["fail", "pass_bb", "pass_cc"]
MC_FILE = {"ttbar": "ttbar_mc.coffea", "qcd_muenriched": "qcd_muenriched_noPT170_mc.coffea"}


def main():
    written, missing = [], []
    for year in YEARS:
        for region in REGIONS:
            pre = os.path.join(HERE, f"sf_2d_{year}", "output", f"sf_2d_{year}_Inclusive_{region}_")
            f_era = pre + "ttbar_lumi_per_era.coffea"
            if not os.path.exists(f_era):
                missing.append((year, region, "per_era", f_era))
                continue
            per_era_data = util.load(f_era)
            for mc, fname in MC_FILE.items():
                f_mc = pre + fname
                if not os.path.exists(f_mc):
                    missing.append((year, region, mc, f_mc))
                    continue
                output_mc = util.load(f_mc)
                save_dir = os.path.join(HERE, f"sf_2d_{year}", "output", year, "Inclusive", region, mc)
                os.makedirs(save_dir, exist_ok=True)
                sf.generate_per_era_efficiency_csv(
                    per_era_data, output_mc, sf.trig_vars_2d,
                    triggers=sf.trigger_dict_periods[year],
                    save_dir=save_dir,
                    year=f"{year}_Inclusive_{region}_{mc}",
                    pt_min=sf.PT_MIN_AN, pt_max=sf.PT_MAX_AN,
                    msd_min=sf.MSD_MIN_AN, msd_max=sf.MSD_MAX_AN,
                )
                written.append((year, region, mc))

    print(f"\nWrote {len(written)} / {len(YEARS) * len(REGIONS) * len(MC_FILE)} CSV pairs")
    if missing:
        print(f"{len(missing)} missing input(s):")
        for y, r, m, f in missing:
            print(f"  {y}/{r}/{m}: {f}")


if __name__ == "__main__":
    main()
