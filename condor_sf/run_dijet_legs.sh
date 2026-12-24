#!/bin/bash
# Rebuild the layout analyze_dijet_tp.py expects (it reads ../xsec.json and ./dijet_tp/<year>)
set -euo pipefail
YEAR="$1"
mkdir -p work/dijet_tp
# input staged on EOS (too large for the condor sandbox)
xrdcp -r -s root://cmseos.fnal.gov//store/user/zzhao2/hbb_trigger/dijet_tp/"$YEAR" work/dijet_tp/
ls work/dijet_tp/"$YEAR" | wc -l
cp *.py *.json work/ 2>/dev/null || true
mv data work/
cd work
python3 dijet_legs.py --year "$YEAR" --out ../dijet_legs_${YEAR}.csv
