#!/usr/bin/env bash
# 2026-10-05: complete re-production (--require-complete) of the 2024 non-isolated-muon
# (_mu55anti) SF inputs, data AND QCD mu-enriched MC (the pT-hat stitching normalises
# with full-list sum genWeight, so silently skipped MC files would bias the bin mix).
# Tag _mu55antic (batch slicing differs from the original _mu55anti).
set -euo pipefail
cd "$(dirname "$0")"
for r in fail pass_bb pass_cc; do
  MUON_ISO=anti COMPLETE=1 TAG_EXTRA=c SAMPLES=data,qcd bash submit_mu55_rerun.sh 2024 "$r" 25
done
