#!/usr/bin/env bash
# Condor wrapper for ref_trigger_study.py (reviewer items 2, 6, 7).
# Args: YEAR SAMPLE KEYS SLICE OUTNAME  (KEYS joined with "+": condor queue-from splits on commas)
set -euo pipefail
YEAR="$1"; SAMPLE="$2"; KEYS="$3"; SLICE="$4"; OUTNAME="$5"  # optional $6: muon iso mode (iso/anti), $7: baseline pT, $8: infiles dir, $9: "jec"
mkdir -p output_rts
export MPLBACKEND=Agg
JEC=""
if [[ "${9:-}" == "jec" ]]; then  # analysis AK8 JEC/JER from the shipped hbb snapshot (2026-11-04)
    mkdir -p hbb_b93c8de && tar xzf hbb_b93c8de.tar.gz -C hbb_b93c8de
    export HBB_SRC="$PWD/hbb_b93c8de/src"; JEC="--jec"
elif [[ "${9:-}" == "jecpog" ]]; then JEC="--jec-pog"  # POG AK8 JEC/JER from data/ (2026-12-22)
fi
python3 ref_trigger_study.py --year "$YEAR" --sample "$SAMPLE" --keys "${KEYS//+/,}" \
    --file-slice "$SLICE" --out "output_rts/${OUTNAME}.coffea" --workers 4 ${6:+--muon-iso "$6"} ${7:+--baseline-pt-min "$7"} ${8:+--infiles-dir "$8"} $JEC
