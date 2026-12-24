"""
Script to rebin 2D trigger efficiency plots with coarser pT binning
Works with trig_eff_2d_*.coffea files (MC efficiency only)
Merges all pT > 600 GeV into a single bin to improve statistics
"""

import warnings
warnings.filterwarnings('ignore')
import os
import sys
import numpy as np
from coffea import util
import matplotlib.pyplot as plt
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


def rebin_2d_efficiency(output_data, output_mc, year='2022', prod_mode='ggF', trigger_name='OR', save_dir=None):
    """
    Rebin 2D efficiency with merged high-pT bin (pT > 600 GeV)

    Parameters:
    - output_data: dict - Data output from trig_eff_2d.coffea file
    - output_mc: dict - MC output from trig_eff_2d.coffea file
    - year: str - Year label
    - prod_mode: str - Production mode (ggF or VBF)
    - trigger_name: str - Which trigger efficiency to plot (default: 'OR')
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

    print(f"\n{'='*70}")
    print(f"Rebinning {prod_mode} {year}")
    print(f"{'='*70}")
    print(f"\nNew pT binning: {len(bins_pt)-1} bins")
    print(f"  - Fine bins (200-600 GeV): {len(bins_pt_fine)-1} bins of {(bins_pt_fine[1]-bins_pt_fine[0]):.0f} GeV each")
    print(f"  - Merged bin (600-1000 GeV): 1 bin")
    print(f"New mass binning: {len(bins_msd)-1} bins from {bins_msd[0]:.0f} to {bins_msd[-1]:.0f} GeV")

    # Extract data from outputs
    var_name = 'pt_vs_msd'

    # Check trigger availability
    if trigger_name not in output_mc:
        print(f"Warning: Trigger '{trigger_name}' not found in MC output.")
        print(f"Available triggers: {[k for k in output_mc.keys() if k != 'Baseline']}")
        trigger_name = 'OR' if 'OR' in output_mc else list(output_mc.keys())[1]
        print(f"Using '{trigger_name}' instead.")

    # Data
    baseline_msd_data = np.array(output_data['Baseline'][var_name]['x'])
    baseline_pt_data = np.array(output_data['Baseline'][var_name]['y'])
    pass_msd_data = np.array(output_data[trigger_name][var_name]['pass_x'])
    pass_pt_data = np.array(output_data[trigger_name][var_name]['pass_y'])

    # MC
    baseline_msd_mc = np.array(output_mc['Baseline'][var_name]['x'])
    baseline_pt_mc = np.array(output_mc['Baseline'][var_name]['y'])
    pass_msd_mc = np.array(output_mc[trigger_name][var_name]['pass_x'])
    pass_pt_mc = np.array(output_mc[trigger_name][var_name]['pass_y'])

    print(f"\nData statistics:")
    print(f"  Baseline events: {len(baseline_pt_data):,}")
    print(f"  Passing events: {len(pass_pt_data):,}")
    print(f"  Overall efficiency: {len(pass_pt_data)/len(baseline_pt_data):.2%}" if len(baseline_pt_data) > 0 else "  N/A")

    print(f"\nMC statistics:")
    print(f"  Baseline events: {len(baseline_pt_mc):,}")
    print(f"  Passing events: {len(pass_pt_mc):,}")
    print(f"  Overall efficiency: {len(pass_pt_mc)/len(baseline_pt_mc):.2%}" if len(baseline_pt_mc) > 0 else "  N/A")

    # Create 2D histograms with new binning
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

    # Create figure with 3 subplots: Data Efficiency, MC Efficiency, Scale Factor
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
    ax1.set_title(f"Data Efficiency\n{trigger_name}\nOverall: {total_eff_data:.2%}", fontsize=14)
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
    ax2.set_title(f"MC Efficiency\n{trigger_name}\nOverall: {total_eff_mc:.2%}", fontsize=14)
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
    ax3.set_title(f"Scale Factor\n{trigger_name}\nOverall: {total_sf:.3f}", fontsize=14)
    hep.cms.label(ax=ax3, data=True, year=year, com="13.6", fontsize=12)

    # Add production mode label to first plot
    mode_label = prod_mode
    ax1.text(0.05, 0.95, f'{mode_label}', transform=ax1.transAxes,
            fontsize=18, verticalalignment='top', weight='bold',
            bbox=dict(boxstyle='round', facecolor='white', alpha=0.9))

    plt.tight_layout()
    save_path = os.path.join(save_dir, f"{trigger_name}_pt_vs_msd_2d_3panel.png")
    print(f"\nSaving 3-panel plot to: {save_path}")
    plt.savefig(save_path, dpi=200, bbox_inches='tight')
    plt.close(fig)

    # Also create individual MC efficiency plot for presentations
    fig, ax = plt.subplots(1, 1, figsize=(10, 8))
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
    ax.text(0.05, 0.95, f'{mode_label}', transform=ax.transAxes,
            fontsize=20, verticalalignment='top', weight='bold',
            bbox=dict(boxstyle='round', facecolor='white', alpha=0.9))

    title = f"{trigger_name}\nOverall Efficiency: {total_eff_mc:.2%}"
    ax.set_title(title, fontsize=16, pad=10)
    hep.cms.label(ax=ax, data=False, year=year, com="13.6", label="Simulation", fontsize=14)

    plt.tight_layout()
    save_path_mc = os.path.join(save_dir, f"{trigger_name}_pt_vs_msd_2d_mc.png")
    print(f"Saving MC-only plot to: {save_path_mc}")
    plt.savefig(save_path_mc, dpi=200, bbox_inches='tight')
    plt.close(fig)

    return {
        'eff_data': eff_data,
        'eff_mc': eff_mc,
        'sf': sf,
        'total_eff_data': total_eff_data,
        'total_eff_mc': total_eff_mc,
        'total_sf': total_sf,
        'n_zero_bins_data': n_zero_data,
        'n_zero_bins_mc': n_zero_mc,
        'n_total_bins': n_total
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
    parser.add_argument('--input-dir', default='.',
                        help="Directory containing .coffea files (default: current directory)")
    parser.add_argument('--output-dir', default='figures_2d_rebin',
                        help="Directory to save rebinned plots")
    parser.add_argument('--trigger', default='OR',
                        help="Trigger name to plot (default: OR)")

    args = parser.parse_args()

    # Determine which modes to process
    if args.mode == 'both':
        modes = ['ggF', 'VBF']
    else:
        modes = [args.mode]

    for prod_mode in modes:
        print(f"\n{'='*70}")
        print(f"Processing {prod_mode} for {args.year}")
        print(f"{'='*70}")

        print(f"\nCurrent working directory: {os.getcwd()}")
        print(f"Input directory argument: {args.input_dir}")

        # Construct the full path to the output subdirectory
        # Input dir structure: /uscms/home/.../condor_sf/
        # Files are in: /uscms/home/.../condor_sf/sf_2d_{year}/output/
        output_subdir = os.path.join(args.input_dir, f"sf_2d_{args.year}", "output")

        print(f"Looking for files in: {output_subdir}")

        mc_file = os.path.join(output_subdir, f"sf_2d_{args.year}_{prod_mode}_mc.coffea")
        data_file = os.path.join(output_subdir, f"sf_2d_{args.year}_{prod_mode}_data.coffea")

        # Check if both files exist
        if not os.path.exists(mc_file):
            print(f"\nWarning: MC file not found:")
            print(f"  Expected path: {mc_file}")
            print(f"  Directory exists: {os.path.exists(output_subdir)}")
            if os.path.exists(output_subdir):
                print(f"  Files in directory:")
                for f in os.listdir(output_subdir):
                    if f.endswith('.coffea'):
                        print(f"    - {f}")
            print(f"Skipping {prod_mode}\n")
            continue

        if not os.path.exists(data_file):
            print(f"\nWarning: Data file not found:")
            print(f"  Expected path: {data_file}")
            print(f"Skipping {prod_mode}\n")
            continue

        # Load both data and MC files
        print(f"\nLoading data from: {data_file}")
        try:
            output_data = util.load(data_file)
        except Exception as e:
            print(f"Error loading data file: {e}")
            print(f"Skipping {prod_mode}\n")
            continue

        print(f"Loading MC from: {mc_file}")
        try:
            output_mc = util.load(mc_file)
        except Exception as e:
            print(f"Error loading MC file: {e}")
            print(f"Skipping {prod_mode}\n")
            continue

        # Process and plot - now with both data and MC
        save_dir = os.path.join(args.output_dir, args.year, prod_mode)
        results = rebin_2d_efficiency(
            output_data,
            output_mc,
            year=args.year,
            prod_mode=prod_mode,
            trigger_name=args.trigger,
            save_dir=save_dir
        )

        print(f"\nCompleted {prod_mode}")

    print(f"\n{'='*70}")
    print("All processing complete!")
    print(f"Output directory: {args.output_dir}/{args.year}/")
    print(f"{'='*70}\n")
