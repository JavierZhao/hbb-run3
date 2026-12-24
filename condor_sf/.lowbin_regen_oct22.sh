set -x
cd condor_sf
for Y in 2022 2022EE 2023 2023BPix 2024; do
  python3 threshold_report.py --v14 --years $Y --outdir figures_threshold_v14_oct22 > figures_threshold_v14_oct22/run_$Y.log 2>&1 || echo "TR $Y FAILED"
  python3 lowbin_study.py --v14 --years $Y --out figures_lowbin_v14_oct22/lowbin_$Y.csv > figures_lowbin_v14_oct22/study_$Y.log 2>&1 || echo "LS $Y FAILED"
  python3 lowbin_maps.py --v14 --years $Y --outdir figures_lowbin_v14_oct22 > figures_lowbin_v14_oct22/maps_$Y.log 2>&1 || echo "LM $Y FAILED"
done
python3 threshold_report.py --v14 --combine --outdir figures_threshold_v14_oct22 > figures_threshold_v14_oct22/run_combine.log 2>&1 || echo "TR combine FAILED"
python3 lowbin_maps.py --v14 --combine --outdir figures_lowbin_v14_oct22 > figures_lowbin_v14_oct22/maps_combine.log 2>&1 || echo "LM combine FAILED"
python3 plot_lowbin_signal.py --csv figures_threshold_v14_oct22/threshold_signal.csv --out figures_lowbin_v14_oct22/signal_eff_bin.png || echo "SIG FAILED"
echo ALLDONE
