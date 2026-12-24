#!/usr/bin/env bash
# submit_sf_2d_batch.sh — batch fan-out for the trigger-SF pipeline.
#
# Why this exists: the 2024 SF failures were diagnosed (2026-07-23) as TRANSIENT
# per-chunk xrootd read-timeouts. coffea's FuturesExecutor with recoverable=True
# silently drops each failed chunk; in a big job (thousands of chunks) enough
# drop that the whole dataset returns empty → "No chunks returned results". The
# failure probability scales with the number of chunks per job, so the fix is to
# keep every job small (~100 files) and merge afterward.
#
# This script splits BOTH sides into ~BATCH-file jobs:
#   - MC (ttbar TTtoLNu2Q): --process-only mc --mc-file-slice a:b, suffix _mc_bNN
#   - each Muon data era:    --process-only data --muon-keys-filter ^KEY$
#                            --muon-file-slice a:b, suffix _KEY_bNN
# Each job saves a suffixed coffea; merge_sf_2d_batches.py combines them.
#
# Usage:
#   bash submit_sf_2d_batch.sh <year> <region> [batch=100] [mc_sample=ttbar] [baseline_pt_min] [tag]
#   bash submit_sf_2d_batch.sh 2024 fail
#   bash submit_sf_2d_batch.sh 2024 pass_bb 100 ttbar
#   bash submit_sf_2d_batch.sh 2024 fail 100 ttbar 350 _pt350   # lowered-threshold study
#
# baseline_pt_min + tag go together: the tag is inserted after <mc_sample> in
# every batch filename so the merge (merge_sf_2d_batches.py --tag) writes to a
# separate merged file. WITHOUT a tag, merging an alternative production would
# overwrite the canonical 450 GeV coffea that the AN numbers come from.
#
set -euo pipefail

YEAR="${1:?usage: $0 <year> <region> [batch] [mc_sample] [baseline_pt_min] [tag]}"
REGION="${2:?need region: fail|pass_bb|pass_cc}"
BATCH="${3:-100}"
MCSAMPLE="${4:-ttbar}"
BASELINE_PT="${5:-}"
TAG="${6:-}"

if [[ -n "$BASELINE_PT" && -z "$TAG" ]]; then
  echo "ERROR: a non-default baseline_pt_min requires a tag, otherwise the merge"
  echo "       would overwrite the canonical 450 GeV files. e.g. 350 _pt350"; exit 2
fi
BASE_FLAG=""
[[ -n "$BASELINE_PT" ]] && BASE_FLAG="--baseline-pt-min ${BASELINE_PT}"

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" &>/dev/null && pwd)"
cd "$SCRIPT_DIR"

# --- Resolve MC file count + data era keys/counts from the infiles JSONs ---
if [[ "$MCSAMPLE" == "ttbar" ]]; then
  MC_JSON="infiles/${YEAR}/${YEAR}_ttbar.json"
  MC_KEY="TTtoLNu2Q"
else
  echo "batch fan-out currently wired for mc_sample=ttbar only"; exit 2
fi
MUON_JSON="infiles/${YEAR}/${YEAR}_MuonData.json"

mc_nfiles=$(python3 -c "import json,sys; d=json.load(open('$MC_JSON')); print(len(d['$MC_KEY']))")
# muon keys + counts as "KEY NFILES" lines
mapfile -t MUON_LINES < <(python3 -c "
import json
d=json.load(open('$MUON_JSON'))
for k in sorted(d):
    print(k, len(d[k]))
")

echo "=========================================="
echo "Batch fan-out: YEAR=$YEAR REGION=$REGION BATCH=$BATCH MC=$MCSAMPLE"
echo "  MC $MC_KEY: $mc_nfiles files -> $(( (mc_nfiles + BATCH - 1) / BATCH )) batches"
echo "  data eras: ${#MUON_LINES[@]}"
echo "=========================================="

SUBMITTED=()

# --- MC batches (--process-only mc) ---
# DATA_ONLY=1 skips them. The golden-JSON lumimask applies to data only, so a
# re-run for that fix needs no new MC: pair the fresh data with the existing
# merged MC coffea (which for QCD already carries the per-event xsec weights).
b=0
start=0
while [[ -z "${DATA_ONLY:-}" ]] && (( start < mc_nfiles )); do
  stop=$(( start + BATCH ))
  suffix="${TAG}_mc_b$(printf '%02d' $b)"
  CL=$(condor_submit sf_2d-condor.jdl \
       YEAR="$YEAR" MC_SAMPLE="$MCSAMPLE" TXBB_REGION="$REGION" \
       EXTRA_FLAGS="--process-only mc --mc-file-slice ${start}:${stop} --mc-output-suffix ${suffix} ${BASE_FLAG}" \
       2>&1 | grep -oE 'submitted to cluster [0-9]+' | grep -oE '[0-9]+')
  SUBMITTED+=("MC/${MC_KEY}[${start}:${stop}] -> $CL")
  b=$(( b + 1 )); start=$stop
done

# --- Data batches (--process-only data), one set per era key ---
for line in "${MUON_LINES[@]}"; do
  key=$(awk '{print $1}' <<< "$line")
  n=$(awk '{print $2}' <<< "$line")
  b=0; start=0
  while (( start < n )); do
    stop=$(( start + BATCH ))
    suffix="${TAG}_${key}_b$(printf '%02d' $b)"
    CL=$(condor_submit sf_2d-condor.jdl \
         YEAR="$YEAR" MC_SAMPLE="$MCSAMPLE" TXBB_REGION="$REGION" \
         EXTRA_FLAGS="--process-only data --muon-keys-filter ^${key}\$ --muon-file-slice ${start}:${stop} --mc-output-suffix ${suffix} ${BASE_FLAG}" \
         2>&1 | grep -oE 'submitted to cluster [0-9]+' | grep -oE '[0-9]+')
    SUBMITTED+=("data/${key}[${start}:${stop}] -> $CL")
    b=$(( b + 1 )); start=$stop
  done
done

echo
echo "[done] Submitted ${#SUBMITTED[@]} batch jobs for ${YEAR}/${REGION}:"
for s in "${SUBMITTED[@]}"; do echo "  $s"; done
echo
echo "After they land, merge with:"
if [[ -n "$TAG" ]]; then
  echo "  python3 merge_sf_2d_batches.py --year ${YEAR} --region ${REGION} --mc-sample ${MCSAMPLE} --tag ${TAG} --pt-min ${BASELINE_PT}"
else
  echo "  condor_submit merge_batch-condor.jdl YEAR=${YEAR} REGION=${REGION} MC_SAMPLE=${MCSAMPLE}"
fi
