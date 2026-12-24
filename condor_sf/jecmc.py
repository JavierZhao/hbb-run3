"""Run threshold_report.py for 2024 on the records with the analysis JEC: python3 jecmc.py --years 2024 --outdir figures_threshold_v14mc_jec"""
import sys
_a, sys.argv = sys.argv, sys.argv[:1]
import threshold_report as T
sys.argv = _a
for k, b, j in (("qcd_mu", "ref_trig_study_anti_pt300_jec", "jobs_jec2024_anti_all.txt"), ("ttbar", "ref_trig_study_pt300_tt_jec", "jobs_jec2024_iso_all.txt")):
    q = list(T.MUON_INPUTS[k]); q[0], q[1] = b, j; T.MUON_INPUTS[k] = tuple(q)
T.load_dijet = lambda y: None  # cross-check only, not affected by the correction
T.load_signal = lambda *a, **k: None
T.main()
