#!/bin/bash
# local validation of ref_trigger_study.py --jec (run inside the coffea image from condor_sf)
export HBB_SRC=$PWD/hbb_b93c8de/src MPLBACKEND=Agg
run() { name=$1; shift; echo "== $name"; /usr/bin/time -f "   %e s %M KB" python3 ref_trigger_study.py "$@" --max-files 1 --workers 1 --out jectest_out/$name.coffea 2>&1 | grep -E "saved|Error|error|Traceback|s .*KB" | tail -3; }
run orig_2024data_anti_noJEC_ --year 2024 --sample data --keys Muon0_Run2024G --muon-iso anti --baseline-pt-min 300
python3 _rts_orig_test.py --year 2024 --sample data --keys Muon0_Run2024G --muon-iso anti --baseline-pt-min 300 --max-files 1 --workers 1 --out jectest_out/ORIGCODE_2024data_anti.coffea 2>&1 | grep -E "saved|Traceback" 
run 2024data_anti_jec --year 2024 --sample data --keys Muon0_Run2024G --muon-iso anti --baseline-pt-min 300 --jec
run 2024qcd_anti_nojec --year 2024 --sample qcd --keys QCD_MuEnriched_PT_470to600 --muon-iso anti --baseline-pt-min 300
run 2024qcd_anti_jec --year 2024 --sample qcd --keys QCD_MuEnriched_PT_470to600 --muon-iso anti --baseline-pt-min 300 --jec
run 2023data_iso_nojec --year 2023 --sample data --keys Muon0_Run2023C-v4 --baseline-pt-min 300 --infiles-dir infiles_v14
run 2023data_iso_jec --year 2023 --sample data --keys Muon0_Run2023C-v4 --baseline-pt-min 300 --infiles-dir infiles_v14 --jec
run 2022EEtt_iso_nojec --year 2022EE --sample ttbar --keys TTtoLNu2Q --baseline-pt-min 300 --infiles-dir infiles_v14
run 2022EEtt_iso_jec --year 2022EE --sample ttbar --keys TTtoLNu2Q --baseline-pt-min 300 --infiles-dir infiles_v14 --jec
