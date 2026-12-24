"""Regenerate the AN trigger-SF inputs with the 1200 GeV upper pT edge (2026-10-09)
and the private-NanoAODv14 (GloParT) productions for 2022-2023.

Per (year, region) and denominator, writes the per-trigger and per-era CSVs that
tab:trig_sf, tab:trig_sf_era and make_per_trigger_tables.py read, under the tag
`_an1200` (sf_2d_<Y>/output/<Y>/Inclusive/<region>/<mc>_an1200/), so the
previous `_mu55` CSVs stay untouched.

Inputs (sf_2d_<Y>/output/sf_2d_<Y>_Inclusive_<region>_<key>_{data,per_era,mc}.coffea):
    2024        data + ttbar MC : ttbar_mu55        (central v15, GloParT)
    2022-2023   data + ttbar MC : ttbar_mu55_v14    (private v14, GloParT)
    QCD MC (all years)          : qcd_muenriched_mu55_noPT170
        -> for 2022-2023 this is central v12 MC (ParticleNet categories) against
           v14 data: no QCD mu-enriched sample exists in v14.

Window: PT_MIN_AN <= leading-jet pT < PT_MAX_AN (1200), MSD_MIN_AN <= mSD < MSD_MAX_AN.

Usage (coffea container, one process per year/region keeps memory bounded):
    python3 an_regen_1200.py --year 2024 --region fail [--figures]
"""
import argparse, os, shutil, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import scale_factor_2d as sf  # noqa: E402
from coffea import util  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
TAG = "_an1200"
V14_YEARS = ("2022", "2022EE", "2023", "2023BPix")
QCD_KEY = "qcd_muenriched_mu55_noPT170"


def data_key(year):
    return "ttbar_mu55_v14" if year in V14_YEARS else "ttbar_mu55"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", required=True); ap.add_argument("--region", required=True)
    ap.add_argument("--figures", action="store_true",
                    help="also redraw figures_sf_2d/<Y>/Inclusive/<region>/<mc>/ (old ones kept as <mc>_prev_mu55)")
    a = ap.parse_args()
    y, r = a.year, a.region
    pre = os.path.join(HERE, f"sf_2d_{y}", "output", f"sf_2d_{y}_Inclusive_{r}_")
    dk = data_key(y)
    D = util.load(pre + dk + "_data.coffea")
    E = util.load(pre + dk + "_per_era.coffea")
    for mc, mk in (("ttbar", dk), ("qcd_muenriched", QCD_KEY)):
        M = util.load(pre + mk + "_mc.coffea")
        label = f"{mc}{TAG}"
        save = os.path.join(HERE, f"sf_2d_{y}", "output", y, "Inclusive", r, label)
        os.makedirs(save, exist_ok=True)
        kw = dict(pt_min=sf.PT_MIN_AN, pt_max=sf.PT_MAX_AN, msd_min=sf.MSD_MIN_AN, msd_max=sf.MSD_MAX_AN)
        sf.generate_per_trigger_efficiency_csv(D, M, sf.trig_vars_2d, triggers=sf.trigger_dict_periods[y],
                                               save_dir=save, year=f"{y}_Inclusive_{r}_{label}", **kw)
        sf.generate_per_era_efficiency_csv(E, M, sf.trig_vars_2d, triggers=sf.trigger_dict_periods[y],
                                           save_dir=save, year=f"{y}_Inclusive_{r}_{label}", **kw)
        if a.figures:
            import regenerate_figures_from_coffea as RF
            fig_dir = os.path.join(HERE, f"sf_2d_{y}", "figures_sf_2d")
            d = os.path.join(fig_dir, y, "Inclusive", r, mc)
            bak = d + "_prev_mu55"
            if os.path.isdir(d) and not os.path.isdir(bak):
                shutil.copytree(d, bak)
            RF.regen(y, r, mc, os.path.dirname(pre), fig_dir, data_key=dk, mc_key=mk)
        del M
    print(f"[{y}/{r}] done (data {dk}, QCD {QCD_KEY}, pT < {sf.PT_MAX_AN:g})")


if __name__ == "__main__":
    main()
