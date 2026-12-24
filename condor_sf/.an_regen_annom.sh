#!/bin/bash
# one process per year/region keeps memory bounded
for y in 2024 2022 2022EE 2023 2023BPix; do for r in fail pass_bb pass_cc; do
  python3 an_regen_annom.py --year $y --region $r --figures > an_regen_annom_logs/${y}_${r}.log 2>&1 || echo "FAIL $y $r"
done; done
