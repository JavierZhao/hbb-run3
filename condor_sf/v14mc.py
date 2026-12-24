"""Run threshold_report.py / lowbin_maps.py with the private-NanoAODv14 QCD mu-enriched MC
records (ref_trig_study_anti_pt300_v14/<Y>/qcd_*, 2026-10-25) instead of the v12 MC
("option 1" hybrid) for 2022-2023, without editing those scripts:

    python3 v14mc.py threshold_report.py --v14 --years 2022 --outdir figures_threshold_v14mc
    python3 v14mc.py lowbin_maps.py --v14 --years 2022 --outdir figures_lowbin_v14mc
"""
import os, runpy, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
script, sys.argv = sys.argv[1], sys.argv[1:]
_argv, sys.argv = sys.argv, sys.argv[:1]
import threshold_report as T  # noqa: E402
sys.argv = _argv
b12, j12, mc, b14, _, _ = T.MUON_INPUTS["qcd_mu"]
# the v14 base now holds data_* and qcd_* records; the job list is only used for coverage
T.MUON_INPUTS["qcd_mu"] = (b12, j12, mc, b14, "ref_trigger_study_jobs_anti_pt300_v14_all.txt", True)
if os.path.basename(script) == "threshold_report.py":
    T.main()
else:
    runpy.run_path(script, run_name="__main__")
