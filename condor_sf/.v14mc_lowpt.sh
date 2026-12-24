cd condor_sf
for Y in "$@"; do
  python3 v14mc.py threshold_report.py --v14 --years $Y --outdir figures_threshold_v14mc > figures_threshold_v14mc/run_$Y.log 2>&1 || echo "TR $Y FAILED"
  python3 v14mc.py lowbin_maps.py --v14 --years $Y --outdir figures_lowbin_v14mc > figures_lowbin_v14mc/maps_$Y.log 2>&1 || echo "LM $Y FAILED"
  echo "$Y done"
done
