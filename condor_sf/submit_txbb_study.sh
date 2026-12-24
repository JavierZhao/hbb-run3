#!/usr/bin/env bash
# submit_txbb_study.sh — one inclusive production that stores TXbb per event.
#
# The regular productions store only TXbbcc = (Xbb+Xcc)/(Xbb+Xcc+QCD), so no
# TXbb-binned quantity can be recovered from them. This fans out a single
# INCLUSIVE production (no fail/pass region cut; the candidate jet is still the
# argmax-TXbbcc one, so the event population is exactly fail U pass_bb U pass_cc)
# at a 350 GeV baseline, with 'score_bb' (TXbb) and 'score_cc' (TXcc) stored
# per event. Every TXbb-binned SF and every turn-on is then post-processing
# (txbb_study.py) -- re-binning needs no new jobs.
#
# Submits, for one year:
#   - data + ttbar MC batches  (submit_sf_2d_batch.sh, tag _txbb)
#   - QCD MuEnriched MC, batched WITHIN each pT-hat bin. The bin label stays in
#     the filename (_txbb_PT_300to470_b00) because the xsec/sumw weight is per
#     bin; submit_sf_2d_batch_qcd.sh's flat _mc_bNNN counter would lose it.
#
# Usage:  bash submit_txbb_study.sh <year> [batch=100]
set -euo pipefail

YEAR="${1:?usage: $0 <year> [batch]}"
BATCH="${2:-100}"
PT_MIN=350
TAG=_txbb

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" &>/dev/null && pwd)"
cd "$SCRIPT_DIR"

# --- data + ttbar -----------------------------------------------------------
bash submit_sf_2d_batch.sh "$YEAR" inclusive "$BATCH" ttbar "$PT_MIN" "$TAG"

# --- QCD MC, per pT-hat bin -------------------------------------------------
# PT_120to170 is included: it is empty above 450 but can reach the 350 floor.
QCD_JSON="infiles/${YEAR}/${YEAR}_QCD_MuEnriched.json"
BINS=(PT_120to170 PT_170to300 PT_300to470 PT_470to600 PT_600to800 PT_800to1000 PT_1000)

n_qcd=0
for B in "${BINS[@]}"; do
  KEY="QCD_MuEnriched_${B}"
  n=$(python3 -c "import json; print(len(json.load(open('$QCD_JSON')).get('$KEY', [])))")
  (( n == 0 )) && { echo "  [qcd] $KEY absent in $QCD_JSON — skip"; continue; }
  b=0; start=0
  while (( start < n )); do
    stop=$(( start + BATCH ))
    suffix="${TAG}_${B}_b$(printf '%02d' $b)"
    CL=$(condor_submit sf_2d-condor.jdl \
         YEAR="$YEAR" MC_SAMPLE="qcd_muenriched" TXBB_REGION="inclusive" \
         EXTRA_FLAGS="--process-only mc --mc-keys-filter ^${KEY}\$ --mc-file-slice ${start}:${stop} --mc-output-suffix ${suffix} --baseline-pt-min ${PT_MIN}" \
         2>&1 | grep -oE 'submitted to cluster [0-9]+' | grep -oE '[0-9]+')
    echo "  QCD/${B}[${start}:${stop}] -> $CL"
    b=$(( b + 1 )); start=$stop; n_qcd=$(( n_qcd + 1 ))
  done
done
echo "[done] ${YEAR}: ${n_qcd} QCD MC batch jobs (plus the data/ttbar jobs listed above)"
