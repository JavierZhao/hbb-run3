#!/usr/bin/env bash
# submit_sf_2d_batch_qcd.sh — batch fan-out for the QCD muon-enriched MC side.
#
# QCD MC is pT-binned (12 keys in <year>_QCD_MuEnriched.json). Only the higher
# pT bins populate the SF probe window (candidate AK8 pT > 450 GeV); the low
# bins produce empty coffea skeletons (confirmed in the earlier merge). We
# process PT_170to300 and up, batched at ~BATCH files, MC-only.
#
# The DATA side is identical to the ttbar fan-out (same MuonData eras, same
# triggers) — we do NOT re-run it here. merge_sf_2d_batches.py is invoked with
# --data-mc-sample ttbar so the QCD SF reuses the already-merged ttbar data.
#
# MC batch suffixes are a flat running counter _mc_b<NN> across all pT bins, so
# merge_sf_2d_batches.py's {prefix}mc_b*_mc.coffea glob sums them all.
#
# Usage:
#   bash submit_sf_2d_batch_qcd.sh <year> <region> [batch=100]
#
set -euo pipefail

YEAR="${1:?usage: $0 <year> <region> [batch]}"
REGION="${2:?need region: fail|pass_bb|pass_cc}"
BATCH="${3:-100}"

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" &>/dev/null && pwd)"
cd "$SCRIPT_DIR"

QCD_JSON="infiles/${YEAR}/${YEAR}_QCD_MuEnriched.json"

# pT bins that reach the pT>450 baseline (skip the empty low-pT ones).
BINS=(QCD_MuEnriched_PT_170to300 QCD_MuEnriched_PT_300to470 \
      QCD_MuEnriched_PT_470to600 QCD_MuEnriched_PT_600to800 \
      QCD_MuEnriched_PT_800to1000 QCD_MuEnriched_PT_1000)

echo "=========================================="
echo "QCD MC batch fan-out: YEAR=$YEAR REGION=$REGION BATCH=$BATCH"
echo "  pT bins: ${#BINS[@]}  (data side reused from ttbar)"
echo "=========================================="

SUBMITTED=()
gc=0
for KEY in "${BINS[@]}"; do
  n=$(python3 -c "import json; print(len(json.load(open('$QCD_JSON'))['$KEY']))")
  start=0
  while (( start < n )); do
    stop=$(( start + BATCH ))
    suffix="_mc_b$(printf '%03d' $gc)"
    CL=$(condor_submit sf_2d-condor.jdl \
         YEAR="$YEAR" MC_SAMPLE="qcd_muenriched" TXBB_REGION="$REGION" \
         EXTRA_FLAGS="--process-only mc --mc-keys-filter ^${KEY}\$ --mc-file-slice ${start}:${stop} --mc-output-suffix ${suffix}" \
         2>&1 | grep -oE 'submitted to cluster [0-9]+' | grep -oE '[0-9]+')
    SUBMITTED+=("MC/${KEY}[${start}:${stop}] b${gc} -> $CL")
    gc=$(( gc + 1 )); start=$stop
  done
done

echo
echo "[done] Submitted ${#SUBMITTED[@]} QCD MC batch jobs for ${YEAR}/${REGION}:"
for s in "${SUBMITTED[@]}"; do echo "  $s"; done
echo
echo "After they land, merge (reusing ttbar data) with:"
echo "  condor_submit merge_batch-condor.jdl YEAR=${YEAR} REGION=${REGION} MC_SAMPLE=qcd_muenriched DATA_MC_SAMPLE=ttbar"
