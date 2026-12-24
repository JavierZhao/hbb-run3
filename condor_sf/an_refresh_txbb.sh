#!/usr/bin/env bash
# an_refresh_annom.sh for the TXbb categories (txbb_lt04 / txbb_04to06 / txbb_ge06, from
# resplit_txbb.py + an_regen_annom.py --region txbb_*): tab:trig_sf + tab:trig_sf_era (in
# trigger.tex), main-text figures, per-trigger tables, appendix. Usage: bash an_refresh_txbb.sh [AN dir]
set -euo pipefail
cd "$(dirname "$0")"
AN="${1:-/uscms_data/d3/zzhao2/HbbRun3_AN}"
python3 an_tables_annom.py --scheme txbb --csv an_trig_sf_txbb.csv --an-dir "$AN" \
  --alpha-dir "${ALPHA_DIR:-figures_threshold_v14mc}" > an_tables_txbb.out
P="$AN/sections/samples/plots/trigger"
for y in 2022 2022EE 2023 2023BPix 2024; do for r in txbb_lt04 txbb_04to06 txbb_ge06; do
  for mc in qcd_muenriched:nom ttbar:tt; do
    src="sf_2d_$y/figures_sf_2d_annom/$y/Inclusive/$r/${mc%%:*}"; s="${mc##*:}"
    [[ -d "$src" ]] || { echo "missing $src"; continue; }
    cp "$src/scale_factor_pt_vs_msd_2d.png" "$P/sf2d_${y}_${r}_${s}.png"
    cp "$src/scale_factor_pt_vs_msd_2d_unc.png" "$P/sf2d_unc_${y}_${r}_${s}.png"
    for v in pt msd score; do cp "$src/efficiency_vs_${v}.png" "$P/sfeff_${y}_${r}_${s}_${v}.png"; done
  done
done; done
python3 make_per_trigger_tables.py --scheme txbb --tag _annom --an-dir "$AN" \
  --mc-label qcd_muenriched 'QCD $\mu$-enriched (nominal, non-isolated-muon region)' \
  --mc-label ttbar '\ttbar (tight isolated-muon region)' | head -1
python3 make_trigger_appendix.py --scheme txbb --an-dir "$AN" --fig-subdir figures_sf_2d_annom \
  --intro an_trigger_intro_txbb.tex \
  --denom-label qcd_muenriched 'QCD $\mu$-enriched region (nominal)' \
  --denom-label ttbar 'tight \ttbar region (alternative)' | grep -i "figure blocks\|missing" || true
