#!/usr/bin/env bash
# Merge the _mu55antic_v14 production (submit_v14_qcdmu.sh) and regenerate the AN inputs.
# Run inside the coffea container from condor_sf. Stops if any batch is missing.
set -euo pipefail
cd "$(dirname "$0")"
T=_mu55antic_v14
Y="2022 2022EE 2023 2023BPix"
for y in $Y; do
  for sb in data:200 qcd:40; do
    out=$(python3 check_sf_batches.py --year $y --tag $T --batch ${sb#*:} --samples ${sb%%:*} --infiles infiles_v14)
    if grep -q MISSING <<< "$out"; then echo "$out" | grep -c MISSING | sed "s/^/$y ${sb%%:*}: missing /"; miss=1; fi
  done
done
[[ "${miss:-0}" == 1 ]] && { echo "batches missing -- not merging"; exit 1; }
python3 merge_qcd_ptbin_batches.py --tag $T --years $Y
QCD_SUMW_SUFFIX=_v14 python3 merge_qcd_mc_variants.py --in-tag $T --variant mu55antic_v14_noPT170 --exclude PT_170to300 --years $Y
for y in $Y; do
  python3 merge_sf_2d_batches.py --year $y --mc-sample qcd_muenriched --data-mc-sample ttbar --tag $T \
      --mc-from qcd_muenriched_mu55antic_v14_noPT170
done
for y in $Y; do for r in fail pass_bb pass_cc; do
  QCD_DATA_V14=qcd_muenriched_mu55antic_v14 QCD_MC_V14=qcd_muenriched_mu55antic_v14_noPT170 \
    python3 an_regen_annom.py --year $y --region $r --figures > an_regen_annom_logs/${y}_${r}.log 2>&1
done; done
echo "[merge_v14_qcdmu] done"
