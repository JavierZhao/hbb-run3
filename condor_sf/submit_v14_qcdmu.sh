#!/usr/bin/env bash
# v14 QCD mu-enriched (anti-isolated muon) SF production for 2022-2023, 2026-10-25:
# private NanoAODv14 QCD MC (lists from make_v14_qcdmu_infiles.py + v14_qcdmu_task_overlap.py)
# and a complete-checked re-run of the v14 anti-region data -> tag _mu55antic_v14.
set -euo pipefail
cd "$(dirname "$0")"
for y in 2022 2022EE 2023 2023BPix; do for r in fail pass_bb pass_cc; do
  MUON_ISO=anti INFILES=infiles_v14 COMPLETE=1 TAG_EXTRA=c SAMPLES=data bash submit_mu55_rerun.sh $y $r 200
  MUON_ISO=anti INFILES=infiles_v14 COMPLETE=1 TAG_EXTRA=c SAMPLES=qcd  bash submit_mu55_rerun.sh $y $r 40
done; done
