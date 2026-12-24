"""
Script to rebin 2D trigger efficiency plots with coarser pT binning
Merges all pT > 600 GeV into a single bin to improve statistics
"""

import warnings
warnings.filterwarnings('ignore')
import os
import numpy as np
from coffea import util
import matplotlib.pyplot as plt
import matplotlib.colors as colors
import mplhep as hep
plt.style.use(hep.style.ROOT)

import matplotlib.pylab as pylab
params = {'legend.fontsize': 'medium',
         'axes.labelsize': 'x-large',
         'axes.titlesize':'x-large',
         'xtick.labelsize':'medium',
         'ytick.labelsize':'medium'}
pylab.rcParams.update(params)

import matplotlib as mpl
mpl.rcParams['lines.linewidth'] = 5


def rebin_2d_efficiency(output_data, output_mc, year='2022', prod_mode='ggF', save_dir=None):
    """
    Rebin 2D efficiency with merged high-pT bin (pT > 600 GeV)

    Parameters:
    - output_data: dict - Data output from coffea file
    - output_mc: dict - MC output from coffea file
    - year: str - Year label
    - prod_mode: str - Production mode (ggF or VBF)
    - save_dir: str - Directory to save plots
    """

    if save_dir is None:
        save_dir = f"./figures_2d_rebin/{year}/{prod_mode}"
    os.makedirs(save_dir, exist_ok=True)

    # Define new binning
    # Mass: keep original 15 bins from 40-200 GeV
    bins_msd = np.linspace(40, 200, 16)  # 15 bins

    # pT: finer bins up to 600 GeV, then one merged bin
    bins_pt_fine = np.linspace(200, 600, 11)  # 10 bins from 200-600 GeV (40 GeV each)
    bins_pt = np.append(bins_pt_fine, 1000)  # Add one bin from 600-1000 GeV

    print(f"New pT binning: {len(bins_pt)-1} bins")
    print(f"  - Fine bins (200-600 GeV): {bins_pt_fine}")
    print(f"  - Merged bin (600-1000 GeV): [{bins_pt_fine[-1]}, {bins_pt[-1]}]")
    print(f"New mass binning: {len(bins_msd)-1} bins from {bins_msd[0]} to {bins_msd[-1]} GeV")

    # Extract data from outputs
    var_name = 'pt_vs_msd'

    # Data
    baseline_msd_data = np.array(output_data['Baseline'][var_name]['x'])
    baseline_pt_data = np.array(output_data['Baseline'][var_name]['y'])
    pass_msd_data = np.array(output_data['Numerator'][var_name]['pass_x'])
    pass_pt_data = np.array(output_data['Numerator'][var_name]['pass_y'])

    # MC
    baseline_msd_mc = np.array(output_mc['Baseline'][var_name]['x'])
    baseline_pt_mc = np.array(output_mc['Baseline'][var_name]['y'])
    pass_msd_mc = np.array(output_mc['Numerator'][var_name]['pass_x'])
    pass_pt_mc = np.array(output_mc['Numerator'][var_name]['pass_y'])

    print(f"\nData statistics:")
    print(f"  Baseline events: {len(baseline_pt_data)}")
    print(f"  Passing events: {len(pass_pt_data)}")

    print(f"\nMC statistics:")
    print(f"  Baseline events: {len(baseline_pt_mc)}")
    print(f"  Passing events: {len(pass_pt_mc)}")

    # Create 2D histograms with new binning
    # Note: np.histogram2d takes (x, y) but we want (msd, pt) so we use (msd, pt) order
    hist_baseline_data, xedges, yedges = np.histogram2d(
        baseline_msd_data, baseline_pt_data,
        bins=[bins_msd, bins_pt]
    )
    hist_baseline_mc, _, _ = np.histogram2d(
        baseline_msd_mc, baseline_pt_mc,
        bins=[bins_msd, bins_pt]
    )

    hist_pass_data, _, _ = np.histogram2d(
        pass_msd_data, pass_pt_data,
        bins=[bins_msd, bins_pt]
    )
    hist_pass_mc, _, _ = np.histogram2d(
        pass_msd_mc, pass_pt_mc,
        bins=[bins_msd, bins_pt]
    )

    # Calculate efficiencies
    with np.errstate(divide='ignore', invalid='ignore'):
        eff_data = np.divide(
            hist_pass_data, hist_baseline_data,
            out=np.zeros_like(hist_pass_data, dtype=float),
            where=hist_baseline_data > 0
        )
        eff_mc = np.divide(
            hist_pass_mc, hist_baseline_mc,
            out=np.zeros_like(hist_pass_mc, dtype=float),
            where=hist_baseline_mc > 0
        )

    # Calculate scale factors
    valid_sf = (hist_baseline_data > 0) & (hist_baseline_mc > 0) & (eff_mc > 0)
    sf = np.divide(
        eff_data, eff_mc,
        out=np.ones_like(eff_data, dtype=float),
        where=valid_sf
    )
    sf[~valid_sf] = np.nan

    # Calculate overall efficiencies
    total_pass_data = np.sum(hist_pass_data)
    total_baseline_data = np.sum(hist_baseline_data)
    total_eff_data = total_pass_data / total_baseline_data if total_baseline_data > 0 else 0.0

    total_pass_mc = np.sum(hist_pass_mc)
    total_baseline_mc = np.sum(hist_baseline_mc)
    total_eff_mc = total_pass_mc / total_baseline_mc if total_baseline_mc > 0 else 0.0

    total_sf = total_eff_data / total_eff_mc if total_eff_mc > 0 else 1.0

    print(f"\nOverall efficiencies:")
    print(f"  Data: {total_eff_data:.2%}")
    print(f"  MC:   {total_eff_mc:.2%}")
    print(f"  SF:   {total_sf:.3f}")

    # Count bins with zero efficiency
    n_zero_data = np.sum(eff_data == 0)
    n_zero_mc = np.sum(eff_mc == 0)
    n_total = eff_data.size
    print(f"\nZero-efficiency bins:")
    print(f"  Data: {n_zero_data}/{n_total} ({100*n_zero_data/n_total:.1f}%)")
    print(f"  MC:   {n_zero_mc}/{n_total} ({100*n_zero_mc/n_total:.1f}%)")

    # Create figure with 3 subplots
    fig, axes = plt.subplots(1, 3, figsize=(24, 7))

    # Plot 1: Data Efficiency
    ax1 = axes[0]
    im1 = ax1.pcolormesh(
        xedges, yedges, eff_data.T,
        cmap='RdYlGn',
        vmin=0, vmax=1,
        shading='flat'
    )
    cbar1 = plt.colorbar(im1, ax=ax1)
    cbar1.set_label('Trigger Efficiency', fontsize=14)
    ax1.set_xlabel(r"Leading Jet $m_{SD}$ [GeV]", fontsize=14)
    ax1.set_ylabel(r"Leading Jet $p_{T}$ [GeV]", fontsize=14)
    ax1.set_title(f"Data Efficiency\nOverall: {total_eff_data:.2%}", fontsize=14)
    hep.cms.label(ax=ax1, data=True, year=year, com="13.6", fontsize=12)

    # Plot 2: MC Efficiency
    ax2 = axes[1]
    im2 = ax2.pcolormesh(
        xedges, yedges, eff_mc.T,
        cmap='RdYlGn',
        vmin=0, vmax=1,
        shading='flat'
    )
    cbar2 = plt.colorbar(im2, ax=ax2)
    cbar2.set_label('Trigger Efficiency', fontsize=14)
    ax2.set_xlabel(r"Leading Jet $m_{SD}$ [GeV]", fontsize=14)
    ax2.set_ylabel(r"Leading Jet $p_{T}$ [GeV]", fontsize=14)
    ax2.set_title(f"MC Efficiency\nOverall: {total_eff_mc:.2%}", fontsize=14)
    hep.cms.label(ax=ax2, data=False, year=year, com="13.6", label="Simulation", fontsize=12)

    # Plot 3: Scale Factor
    ax3 = axes[2]
    im3 = ax3.pcolormesh(
        xedges, yedges, sf.T,
        cmap='RdBu_r',
        vmin=0.8, vmax=1.2,
        shading='flat'
    )
    cbar3 = plt.colorbar(im3, ax=ax3)
    cbar3.set_label('Scale Factor (Data/MC)', fontsize=14)
    ax3.set_xlabel(r"Leading Jet $m_{SD}$ [GeV]", fontsize=14)
    ax3.set_ylabel(r"Leading Jet $p_{T}$ [GeV]", fontsize=14)
    ax3.set_title(f"Scale Factor\nOverall: {total_sf:.3f}", fontsize=14)
    hep.cms.label(ax=ax3, data=True, year=year, com="13.6", fontsize=12)

    plt.tight_layout()

    # Save figure
    save_path = os.path.join(save_dir, f"sf_2d_rebinned_{prod_mode}_{year}.png")
    print(f"\nSaving rebinned plot to: {save_path}")
    plt.savefig(save_path, dpi=200, bbox_inches='tight')
    plt.close(fig)

    # Also create a single plot showing just MC efficiency for the presentation
    fig_mc, ax = plt.subplots(1, 1, figsize=(10, 8))
    im = ax.pcolormesh(
        xedges, yedges, eff_mc.T,
        cmap='RdYlGn',
        vmin=0, vmax=1,
        shading='flat'
    )
    cbar = plt.colorbar(im, ax=ax)
    cbar.set_label('Trigger Efficiency', fontsize=16)
    ax.set_xlabel(r"Leading Jet $m_{SD}$ [GeV]", fontsize=16)
    ax.set_ylabel(r"Leading Jet $p_{T}$ [GeV]", fontsize=16)

    # Add production mode label
    mode_label = prod_mode.replace('ggF', 'ggF').replace('VBF', 'VBF')
    ax.text(0.05, 0.95, f'{mode_label}', transform=ax.transAxes,
            fontsize=18, verticalalignment='top',
            bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))

    title = f"OR of all triggers\nOverall Efficiency: {total_eff_mc:.2%}"
    ax.set_title(title, fontsize=16)
    hep.cms.label(ax=ax, data=False, year=year, com="13.6", label="Simulation", fontsize=14)

    plt.tight_layout()
    save_path_single = os.path.join(save_dir, f"eff_mc_only_{prod_mode}_{year}.png")
    print(f"Saving MC-only plot to: {save_path_single}")
    plt.savefig(save_path_single, dpi=200, bbox_inches='tight')
    plt.close(fig_mc)

    return {
        'eff_data': eff_data,
        'eff_mc': eff_mc,
        'sf': sf,
        'total_eff_data': total_eff_data,
        'total_eff_mc': total_eff_mc,
        'total_sf': total_sf
    }


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Rebin 2D trigger efficiency plots")
    parser.add_argument('--year', default='2022',
                        choices=['2022', '2022EE', '2023', '2023BPix'],
                        help="Year of the dataset")
    parser.add_argument('--mode', default='both',
                        choices=['ggF', 'VBF', 'both'],
                        help="Production mode to process")
    parser.add_argument('--input-dir', default='output',
                        help="Directory containing .coffea files")
    parser.add_argument('--output-dir', default='figures_2d_rebin',
                        help="Directory to save rebinned plots")

    args = parser.parse_args()

    # Determine which modes to process
    if args.mode == 'both':
        modes = ['ggF', 'VBF']
    else:
        modes = [args.mode]

    for prod_mode in modes:
        print(f"\n{'='*70}")
        print(f"Processing {prod_mode} for {args.year}")
        print(f"{'='*70}\n")

        # Load data and MC outputs
        data_file = os.path.join(args.input_dir, f"sf_2d_{args.year}_{prod_mode}_data.coffea")
        mc_file = os.path.join(args.input_dir, f"sf_2d_{args.year}_{prod_mode}_mc.coffea")

        if not os.path.exists(data_file):
            print(f"Warning: Data file not found: {data_file}")
            print(f"Skipping {prod_mode}")
            continue

        if not os.path.exists(mc_file):
            print(f"Warning: MC file not found: {mc_file}")
            print(f"Skipping {prod_mode}")
            continue

        print(f"Loading data from: {data_file}")
        output_data = util.load(data_file)

        print(f"Loading MC from: {mc_file}")
        output_mc = util.load(mc_file)

        # Process and plot
        save_dir = os.path.join(args.output_dir, args.year, prod_mode)
        results = rebin_2d_efficiency(
            output_data,
            output_mc,
            year=args.year,
            prod_mode=prod_mode,
            save_dir=save_dir
        )

        print(f"\nCompleted {prod_mode}")

    print(f"\n{'='*70}")
    print("All processing complete!")
    print(f"{'='*70}")
