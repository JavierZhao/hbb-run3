#!/usr/bin/env bash
# Fill the one missing (year, region, denominator) combination:
#   2022EE / pass_bb / qcd_muenriched
#
# History: this ran successfully on 2026-05-27 (cluster 84172393) and wrote its
# CSVs, but a later FAILED run of the same year (84290406, 2026-05-30, which
# died on MuonData_2022EE_2022G) transferred its own `output` directory back on
# top and the good files were lost. Hence the backup below -- do not skip it.
#
# --no-recoverable turns coffea's silent per-chunk drops into hard failures, so
# a partial result cannot masquerade as a good one. max_retries=3 in the JDL
# covers genuine transients.
set -euo pipefail
cd "$(dirname "$0")"

command -v voms-proxy-info >/dev/null && voms-proxy-info -exists -valid 0:10 2>/dev/null || {
  echo "ERROR: no valid grid proxy. Run:  voms-proxy-init -voms cms -valid 192:00"; exit 1; }

ts=$(date +%Y%m%d_%H%M%S)
cp -a sf_2d_2022EE/output "sf_2d_2022EE/output_backup_${ts}"
echo "Backed up sf_2d_2022EE/output -> sf_2d_2022EE/output_backup_${ts}"

condor_submit sf_2d-condor.jdl \
    YEAR=2022EE \
    MC_SAMPLE=qcd_muenriched \
    TXBB_REGION=pass_bb \
    EXTRA_FLAGS=--no-recoverable
