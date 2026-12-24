#!/usr/bin/env bash
# Re-run the DATA side of the SF measurement for every year and region with the
# golden-JSON lumimask applied (corrections.get_lumimask, added 2026-08-20).
#
# Why data only: the lumimask touches data alone, so the existing merged MC
# coffea stay valid -- including the QCD ones, which already carry the per-event
# xsec weights from mc_weights.py. Re-running MC as well would triple the job
# count for an identical result.
#
# Outputs are tagged _lumi so nothing overwrites the current (pre-fix) files
# that the AN numbers came from; the comparison needs both side by side.
#
# Usage:  bash submit_lumimask_rerun.sh [years...]        (default: all five)
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

YEARS=("$@"); [[ ${#YEARS[@]} -eq 0 ]] && YEARS=(2022 2022EE 2023 2023BPix 2024)
REGIONS=(fail pass_bb pass_cc)

command -v voms-proxy-info >/dev/null && voms-proxy-info -exists -valid 0:20 2>/dev/null || {
  echo "ERROR: no valid grid proxy (need >20 min)."
  echo "  voms-proxy-init -voms cms -valid 192:00"; exit 1; }

total=0
for y in "${YEARS[@]}"; do
  for r in "${REGIONS[@]}"; do
    echo "=== $y / $r"
    # tag _lumi: without it the batch filenames collide with the existing
    # pre-fix ones and the old (unmasked) production is destroyed.
    n=$(DATA_ONLY=1 bash submit_sf_2d_batch.sh "$y" "$r" 100 ttbar "" _lumi 2>&1 | grep -c 'data/' || true)
    echo "    submitted $n data batches"
    total=$(( total + n ))
  done
done
echo
echo "[done] $total data-batch jobs submitted, tagged for the lumimask re-run."
echo "Merge when they land:"
echo "  python3 merge_data_batches.py --years ${YEARS[*]}"
