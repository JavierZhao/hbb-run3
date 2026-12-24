#!/bin/bash
# rho study for 2022-2023: skim histograms (all triggers + jet/HT only) and plots
source /cvmfs/sft.cern.ch/lcg/views/LCG_106/x86_64-el9-gcc13-opt/setup.sh
for y in 2022 2022EE 2023 2023BPix; do
  python fill_rho_hists.py --year $y > fill_${y}.log 2>&1 || echo "FAIL fill $y"
  python fill_rho_hists.py --year $y --trig-mode nobb --outdir hists_nobb --procs ggFbb Zjets Jetdata QCD > fill_${y}_nobb.log 2>&1 || echo "FAIL nobb $y"
  python plot_rho_hists.py --year $y > plot_${y}.log 2>&1 || echo "FAIL plot $y"
  python plot_rho_hists.py --year $y --indir hists_nobb --outdir figures_nobb > plot_${y}_nobb.log 2>&1 || echo "FAIL plot nobb $y"
  echo "done $y"
done
