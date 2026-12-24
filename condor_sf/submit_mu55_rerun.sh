#!/usr/bin/env bash
# submit_mu55_rerun.sh -- nominal SF production with the two adopted changes:
#   * offline reference muon pT > 55 GeV (above the Mu50 plateau; AN item 2)
#   * 2024 OR uses AK8PFJet380_SoftDropMass30 in place of the 425 leg (item 1)
#
# Both are baked in: the trigger swap lives in trigger_dict_periods['2024'] in
# scale_factor_2d.py, the muon cut is passed here via --muon-pt-min.
#
# Everything else matches the canonical production it replaces: baseline
# pT > 450 GeV, golden-JSON lumimask on data, per-region fail/pass_bb/pass_cc,
# QCD MuEnriched fanned out per pT-hat bin so the xsec/sumw stitching (and the
# PT_170to300 exclusion) can be redone downstream.
#
# Outputs carry the _mu55 tag so nothing overwrites the files the current AN
# numbers come from.
#
# MUON_ISO=anti selects the QCD-enriched test region instead (non-isolated
# reference muon, isolated-muon veto, reference OR without IsoMu24); its
# outputs are tagged _mu55anti.
#
# Usage:  bash submit_mu55_rerun.sh <year> <region> [batch=100]
#         MUON_ISO=anti bash submit_mu55_rerun.sh 2024 fail
# BASELINE_PT=300 lowers the candidate-jet baseline (default 450) for threshold
# studies; the tag gets a _pt300 suffix so it never mixes with the nominal.
set -euo pipefail

YEAR="${1:?usage: $0 <year> <region> [batch]}"
REGION="${2:?need region: fail|pass_bb|pass_cc}"
BATCH="${3:-100}"
MUON_ISO="${MUON_ISO:-iso}"
MUON_PT=55
BASELINE_PT="${BASELINE_PT:-450}"
# INFILES=infiles_v14: the analysis's private NanoAODv14 (GloParT) lists for 2022-2023,
# outputs tagged _v14. SAMPLES picks what to submit (data,ttbar,qcd); with v14 the
# QCD mu-enriched MC does not exist, so the QCD-mu SF reuses the v12 MC.
# TIGHT=1: tight ttbar selection of the isolated-muon region (--ttbar-tight:
# extra-lepton veto + b-tagged AK4 away from the probe), tag _mu55tt.
# COMPLETE=1: --require-complete (job fails, and condor retries it, if any input
# entry was not processed -- skipbadfiles otherwise drops files silently).
# TAG_EXTRA: appended to the tag, e.g. TAG_EXTRA=c for a re-production whose
# batch slicing differs from the original's (never mix batch files of two
# slicings under one tag).
INFILES="${INFILES:-infiles}"
SAMPLES="${SAMPLES:-data,ttbar,qcd}"
TIGHT="${TIGHT:-0}"
COMPLETE="${COMPLETE:-0}"
TAG_EXTRA="${TAG_EXTRA:-}"
if [[ "$MUON_ISO" == "anti" ]]; then TAG="_mu55anti"; else TAG="_mu55"; fi
[[ "$TIGHT" == "1" ]] && TAG="${TAG}tt"
TAG="${TAG}${TAG_EXTRA}"
[[ "$BASELINE_PT" != "450" ]] && TAG="${TAG}_pt${BASELINE_PT}"
[[ "$INFILES" == "infiles_v14" ]] && TAG="${TAG}_v14"
COMMON="--muon-pt-min ${MUON_PT} --muon-iso ${MUON_ISO} --baseline-pt-min ${BASELINE_PT} --infiles-dir ${INFILES}"
[[ "$TIGHT" == "1" ]] && COMMON="${COMMON} --ttbar-tight"
[[ "$COMPLETE" == "1" ]] && COMMON="${COMMON} --require-complete"

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" &>/dev/null && pwd)"
cd "$SCRIPT_DIR"

MUON_JSON="${INFILES}/${YEAR}/${YEAR}_MuonData.json"
TT_JSON="${INFILES}/${YEAR}/${YEAR}_ttbar.json"
QCD_JSON="${INFILES}/${YEAR}/${YEAR}_QCD_MuEnriched.json"

# muon eras the processor actually reads (mirrors muon_keys_by_period)
case "$YEAR" in
  2022)     ERAS=(Muon_Run2022C Muon_Run2022D) ;;
  2022EE)   ERAS=(Muon_Run2022E Muon_Run2022F Muon_Run2022G) ;;
  2023)     ERAS=(Muon0_Run2023C-v3 Muon0_Run2023C-v4 Muon1_Run2023C-v3 Muon1_Run2023C-v4) ;;
  2023BPix) ERAS=(Muon0_Run2023D-v1 Muon0_Run2023D-v2 Muon1_Run2023D-v1 Muon1_Run2023D-v2) ;;
  2024)     ERAS=(Muon0_Run2024C Muon0_Run2024D Muon0_Run2024E Muon0_Run2024F Muon0_Run2024G Muon0_Run2024H Muon0_Run2024I
                  Muon1_Run2024C Muon1_Run2024D Muon1_Run2024E Muon1_Run2024F Muon1_Run2024G Muon1_Run2024I
                  Muon1_Run2024H Muon0_Run2024I_v2 Muon1_Run2024I_v2) ;;
  *) echo "unknown year $YEAR"; exit 2 ;;
esac

QCD_BINS=(PT_170to300 PT_300to470 PT_470to600 PT_600to800 PT_800to1000 PT_1000)
# a lowered baseline reaches down into the 120-170 pT-hat bin
(( BASELINE_PT < 450 )) && QCD_BINS=(PT_120to170 "${QCD_BINS[@]}")

n=0
sub() {  # sub <flags> <mc_sample>
  # NB: capture the whole output first. Piping condor_submit straight into
  # `grep -q` SIGPIPEs it as soon as the match is found, which made every
  # (successful) submission look like a failure.
  local flags="$1" out
  out=$(condor_submit sf_2d-condor.jdl YEAR="$YEAR" MC_SAMPLE="$2" TXBB_REGION="$REGION" \
        EXTRA_FLAGS="$flags" 2>&1)
  if grep -qE 'submitted to cluster' <<< "$out"; then
    n=$((n+1))
  else
    echo "  SUBMIT FAILED: $flags"; echo "$out" | tail -3
  fi
}

# --- data, per era ---
[[ ",$SAMPLES," == *,data,* ]] && for era in "${ERAS[@]}"; do
  cnt=$(python3 -c "import json;print(len(json.load(open('$MUON_JSON')).get('$era',[])))")
  (( cnt == 0 )) && { echo "  [data] $era absent -- skip"; continue; }
  s=0; b=0
  while (( s < cnt )); do
    sub "--process-only data --muon-keys-filter ^${era}\$ --muon-file-slice ${s}:$((s+BATCH)) --mc-output-suffix ${TAG}_${era}_b$(printf '%02d' $b) ${COMMON}" ttbar
    s=$((s+BATCH)); b=$((b+1))
  done
done

# --- ttbar MC ---
if [[ ",$SAMPLES," == *,ttbar,* ]]; then
cnt=$(python3 -c "import json;print(len(json.load(open('$TT_JSON'))['TTtoLNu2Q']))")
s=0; b=0
while (( s < cnt )); do
  sub "--process-only mc --mc-file-slice ${s}:$((s+BATCH)) --mc-output-suffix ${TAG}_mc_b$(printf '%02d' $b) ${COMMON}" ttbar
  s=$((s+BATCH)); b=$((b+1))
done

fi

# --- QCD MC, per pT-hat bin (bin label kept in the name for the stitching) ---
[[ ",$SAMPLES," == *,qcd,* ]] && for bin in "${QCD_BINS[@]}"; do
  key="QCD_MuEnriched_${bin}"
  cnt=$(python3 -c "import json;print(len(json.load(open('$QCD_JSON')).get('$key',[])))")
  (( cnt == 0 )) && { echo "  [qcd] $key absent -- skip"; continue; }
  s=0; b=0
  while (( s < cnt )); do
    sub "--process-only mc --mc-keys-filter ^${key}\$ --mc-file-slice ${s}:$((s+BATCH)) --mc-output-suffix ${TAG}_${bin}_b$(printf '%02d' $b) ${COMMON}" qcd_muenriched
    s=$((s+BATCH)); b=$((b+1))
  done
done

echo "[done] ${YEAR}/${REGION}: ${n} jobs submitted (tag ${TAG}, muon pT > ${MUON_PT}, muon ${MUON_ISO})"
