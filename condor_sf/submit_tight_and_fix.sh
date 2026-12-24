#!/usr/bin/env bash
# 2026-10-05: (1) complete re-production of the 2024 nominal (_mu55) DATA batches --
# the original batches lost ~13% of the events to files that skipbadfiles dropped
# silently -- tag _mu55c; (2) tight-ttbar SF production (--ttbar-tight), 2024 on the
# central v15 lists (tag _mu55tt) and 2022-23 on the private v14 lists the AN uses
# (tag _mu55tt_v14). All with --require-complete (per-file entry check + retries).
set -euo pipefail
cd "$(dirname "$0")"
for r in fail pass_bb pass_cc; do
  COMPLETE=1 TAG_EXTRA=c SAMPLES=data bash submit_mu55_rerun.sh 2024 "$r" 25
  TIGHT=1 COMPLETE=1 SAMPLES=data,ttbar bash submit_mu55_rerun.sh 2024 "$r" 25
  for y in 2022 2022EE 2023 2023BPix; do
    INFILES=infiles_v14 TIGHT=1 COMPLETE=1 SAMPLES=data,ttbar bash submit_mu55_rerun.sh "$y" "$r" 200
  done
done
