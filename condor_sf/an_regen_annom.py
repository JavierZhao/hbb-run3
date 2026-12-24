"""AN trigger-SF inputs after the 2026-10-23 decision: the QCD muon-enriched control
region (non-isolated reference muon) is the nominal measurement; the tight ttbar
region (isolated muon + extra-lepton veto + b-tagged AK4) is the alternative whose
difference to the nominal is the sample-dependence systematic.

Per (year, region) writes the per-trigger and per-era CSVs (tab:trig_sf,
tab:trig_sf_era, make_per_trigger_tables.py) under the tag `_annom`:
    sf_2d_<Y>/output/<Y>/Inclusive/<region>/qcd_muenriched_annom/   nominal
    sf_2d_<Y>/output/<Y>/Inclusive/<region>/ttbar_annom/            tight ttbar
and with --figures the figure set under sf_2d_<Y>/figures_sf_2d_annom/<Y>/Inclusive/<region>/<mc>/.

Inputs (sf_2d_<Y>/output/sf_2d_<Y>_Inclusive_<region>_<key>_{data,per_era,mc}.coffea):
                 nominal data                    nominal MC (stitched, no PT-170to300)    tight ttbar
    2024         qcd_muenriched_mu55antic        qcd_muenriched_mu55antic_noPT170         ttbar_mu55tt
    2022-2023    QCD_DATA_V14 (below)            QCD_MC_V14 (below)                       ttbar_mu55tt_v14

Usage (coffea container): python3 an_regen_annom.py --year 2024 --region fail [--figures]
"""
import argparse, os, sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import scale_factor_2d as sf  # noqa: E402
from coffea import util  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
TAG = "_annom"
V14_YEARS = ("2022", "2022EE", "2023", "2023BPix")
# 2022-2023: v14 data; MC is the NanoAODv12 sample until the v14 QCD mu-enriched production
# is merged (then: data qcd_muenriched_mu55antic_v14, MC qcd_muenriched_mu55antic_v14_noPT170)
QCD_DATA_V14 = os.environ.get("QCD_DATA_V14", "qcd_muenriched_mu55anti_v14")
QCD_MC_V14 = os.environ.get("QCD_MC_V14", "qcd_muenriched_mu55anti_noPT170")


REC = None  # --rec stored|jec: 2024 inputs built from the per-event records by rec2prod.py


def keys(year):
    """{label: (data_key, mc_key)}"""
    if REC and year == "2024":
        return {"qcd_muenriched": (f"qcd_muenriched_rec_{REC}", f"qcd_muenriched_rec_{REC}_noPT170"), "ttbar": (f"ttbar_rec_{REC}", f"ttbar_rec_{REC}")}
    if year in V14_YEARS:
        return {"qcd_muenriched": (QCD_DATA_V14, QCD_MC_V14), "ttbar": ("ttbar_mu55tt_v14", "ttbar_mu55tt_v14")}
    return {"qcd_muenriched": ("qcd_muenriched_mu55antic", "qcd_muenriched_mu55antic_noPT170"),
            "ttbar": ("ttbar_mu55tt", "ttbar_mu55tt")}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", required=True); ap.add_argument("--region", required=True)
    ap.add_argument("--figures", action="store_true")
    ap.add_argument("--rec", choices=["stored", "jec"]); ap.add_argument("--tag", default=TAG)
    a = ap.parse_args()
    globals().update(REC=a.rec, TAG=a.tag)
    y, r = a.year, a.region
    pre = os.path.join(HERE, f"sf_2d_{y}", "output", f"sf_2d_{y}_Inclusive_{r}_")
    for mc, (dk, mk) in keys(y).items():
        D = util.load(pre + dk + "_data.coffea")
        E = util.load(pre + dk + "_per_era.coffea")
        M = util.load(pre + mk + "_mc.coffea")
        label = f"{mc}{TAG}"
        save = os.path.join(HERE, f"sf_2d_{y}", "output", y, "Inclusive", r, label)
        os.makedirs(save, exist_ok=True)
        kw = dict(pt_min=sf.PT_MIN_AN, pt_max=sf.PT_MAX_AN, msd_min=sf.MSD_MIN_AN, msd_max=sf.MSD_MAX_AN)
        sf.generate_per_trigger_efficiency_csv(D, M, sf.trig_vars_2d, triggers=sf.trigger_dict_periods[y],
                                               save_dir=save, year=f"{y}_Inclusive_{r}_{label}", **kw)
        sf.generate_per_era_efficiency_csv(E, M, sf.trig_vars_2d, triggers=sf.trigger_dict_periods[y],
                                           save_dir=save, year=f"{y}_Inclusive_{r}_{label}", **kw)
        # data events per era in the window: tab:trig_sf_era uses 1/N where every event passes
        with open(os.path.join(save, f"per_era_counts_{y}_Inclusive_{r}_{label}.csv"), "w") as fh:
            fh.write("era,n_base\n")
            for era, out in sorted(E.items()):
                b = out["Baseline"]["pt_vs_msd"]
                bx, by = np.asarray(b["x"]), np.asarray(b["y"])
                n = int(((by >= sf.PT_MIN_AN) & (by < sf.PT_MAX_AN) & (bx >= sf.MSD_MIN_AN) & (bx < sf.MSD_MAX_AN)).sum())
                fh.write(f"{era},{n}\n")
        del D, E, M
        if a.figures:
            import regenerate_figures_from_coffea as RF
            RF.regen(y, r, mc, os.path.dirname(pre), os.path.join(HERE, f"sf_2d_{y}", f"figures_sf_2d{TAG}"),
                     data_key=dk, mc_key=mk)
        print(f"[{y}/{r}/{mc}] data {dk}, MC {mk}, pT < {sf.PT_MAX_AN:g}")


if __name__ == "__main__":
    main()
