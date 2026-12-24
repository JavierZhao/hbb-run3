#!/bin/bash

# Script to run the rebinning on existing 2D trigger efficiency data
# This script rebins pT to have one merged bin for pT > 600 GeV

echo "Running 2D trigger efficiency rebinning script"
echo "=============================================="

# Check if coffea module is available
python3 -c "import coffea" 2>/dev/null
if [ $? -ne 0 ]; then
    echo "Error: coffea module not found"
    echo "Please activate your conda environment with:"
    echo "  source /cvmfs/cms.cern.ch/cmsset_default.sh"
    echo "  cd /path/to/your/CMSSW"
    echo "  cmsenv"
    exit 1
fi

# Change to trig_eff directory
cd "$(dirname "$0")"

# Set the input directory (current directory by default)
INPUT_DIR="."

# Check if input files exist in local sf_2d_2022 folder
if [ ! -f "sf_2d_2022/output/sf_2d_2022_ggF_mc.coffea" ]; then
    echo "Error: No input files found in ./sf_2d_2022/output/"
    echo "Looking for: sf_2d_2022_ggF_mc.coffea"
    echo ""
    echo "Make sure you're running this from the trig_eff directory where sf_2d_2022/ exists"
    exit 1
fi

# Run for 2022 data
echo ""
echo "Processing 2022 data (both ggF and VBF)..."
echo "Input directory: ${INPUT_DIR}"
python3 rebin_and_plot_2d_simple.py \
    --year 2022 \
    --mode both \
    --input-dir "${INPUT_DIR}" \
    --output-dir figures_2d_rebin \
    --trigger OR

if [ $? -eq 0 ]; then
    echo ""
    echo "=============================================="
    echo "2022 rebinning complete!"
    echo ""
    echo "Output plots saved to: figures_2d_rebin/2022/"
    echo ""
    echo "Files created:"
    ls -lh figures_2d_rebin/2022/*/*.png 2>/dev/null || echo "No PNG files found"
else
    echo ""
    echo "Error during 2022 rebinning. Continuing with other years..."
fi

# Run for 2022EE data
echo ""
echo "=============================================="
echo "Processing 2022EE data (both ggF and VBF)..."
echo "=============================================="
if [ -f "sf_2d_2022EE/output/sf_2d_2022EE_ggF_mc.coffea" ]; then
    python3 rebin_and_plot_2d_simple.py \
        --year 2022EE \
        --mode both \
        --input-dir "${INPUT_DIR}" \
        --output-dir figures_2d_rebin \
        --trigger OR

    if [ $? -eq 0 ]; then
        echo ""
        echo "2022EE rebinning complete!"
        echo "Output plots saved to: figures_2d_rebin/2022EE/"
    else
        echo "Error during 2022EE rebinning. Continuing with other years..."
    fi
else
    echo "Skipping 2022EE - input files not found in ./sf_2d_2022EE/output/"
fi

# Run for 2023 data
echo ""
echo "=============================================="
echo "Processing 2023 data (both ggF and VBF)..."
echo "=============================================="
if [ -f "sf_2d_2023/output/sf_2d_2023_ggF_mc.coffea" ]; then
    python3 rebin_and_plot_2d_simple.py \
        --year 2023 \
        --mode both \
        --input-dir "${INPUT_DIR}" \
        --output-dir figures_2d_rebin \
        --trigger OR

    if [ $? -eq 0 ]; then
        echo ""
        echo "2023 rebinning complete!"
        echo "Output plots saved to: figures_2d_rebin/2023/"
    else
        echo "Error during 2023 rebinning. Continuing with other years..."
    fi
else
    echo "Skipping 2023 - input files not found in ./sf_2d_2023/output/"
fi

# Run for 2023BPix data
echo ""
echo "=============================================="
echo "Processing 2023BPix data (both ggF and VBF)..."
echo "=============================================="
if [ -f "sf_2d_2023BPix/output/sf_2d_2023BPix_ggF_mc.coffea" ]; then
    python3 rebin_and_plot_2d_simple.py \
        --year 2023BPix \
        --mode both \
        --input-dir "${INPUT_DIR}" \
        --output-dir figures_2d_rebin \
        --trigger OR

    if [ $? -eq 0 ]; then
        echo ""
        echo "2023BPix rebinning complete!"
        echo "Output plots saved to: figures_2d_rebin/2023BPix/"
    else
        echo "Error during 2023BPix rebinning."
    fi
else
    echo "Skipping 2023BPix - input files not found in ./sf_2d_2023BPix/output/"
fi

# Final summary
echo ""
echo "=============================================="
echo "All processing complete!"
echo "=============================================="
echo ""
echo "Output directory structure:"
ls -d figures_2d_rebin/*/ 2>/dev/null || echo "No output directories found"
echo ""
echo "Total PNG files created:"
find figures_2d_rebin -name "*.png" 2>/dev/null | wc -l
