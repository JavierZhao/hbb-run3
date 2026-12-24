#!/usr/bin/env bash
# run_dijet_tp.sh YEAR SAMPLE KEYS SLICE OUTNAME -- one dijet tag-and-probe job
set -euo pipefail
YEAR="$1"; SAMPLE="$2"; KEYS="$3"; SLICE="$4"; OUTNAME="$5"  # optional $6: infiles dir
mkdir -p output_dj
export MPLBACKEND=Agg
python3 dijet_tp_study.py --year "$YEAR" --sample "$SAMPLE" --keys "${KEYS//+/,}" \
    --file-slice "$SLICE" --out "output_dj/${OUTNAME}.coffea" --workers ${WORKERS:-4} ${6:+--infiles-dir "$6"}
