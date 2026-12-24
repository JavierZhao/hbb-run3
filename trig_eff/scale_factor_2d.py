import warnings
warnings.filterwarnings('ignore')
import os
import awkward as ak
import uproot
import hist
import numpy as np
from coffea import processor
from coffea.nanoevents import NanoEventsFactory, NanoAODSchema
from coffea.processor import dict_accumulator, list_accumulator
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
import itertools
import json


def compute_vbf_dijet(events):
    """
    Compute dijet kinematics (mjj, |deta|) for the two leading AK4 jets
    outside the candidate AK8 jet (dR > 0.8). Returns (mjj, deta) arrays
    with NaN for events without a valid dijet pair.
    """
    fatjets = events.FatJet
    candidatejet = fatjets[
        (fatjets.pt > 200) & (abs(fatjets.eta) < 2.5) & fatjets.isTight
    ]
    candidatejet = candidatejet[:, :2]
    candidatejet = ak.firsts(
        candidatejet[ak.argmax(candidatejet.particleNet_XbbVsQCD, axis=1, keepdims=True)]
    )

    jets = events.Jet
    jets = jets[(jets.pt > 30.) & (abs(jets.eta) < 5.0) & jets.isTight]
    jets = jets[:, :4]

    dR = jets.delta_r(candidatejet)
    ak4_outside_ak8 = jets[dR > 0.8]

    jet1 = ak.firsts(ak4_outside_ak8[:, 0:1])
    jet2 = ak.firsts(ak4_outside_ak8[:, 1:2])

    mjj  = ak.fill_none((jet1 + jet2).mass, np.nan)
    deta = ak.fill_none(abs(jet1.eta - jet2.eta), np.nan)
    return mjj, deta


# 2D trigger variables configuration
trig_vars_2d = {
    'pt_vs_msd': {
        'label_x': "Leading Jet $m_{SD}$ [GeV]",
        'label_y': "Leading Jet $p_{T}$ [GeV]",
        'axis_x': hist.axis.Regular(bins=15, start=0, stop=300, name="msd", label="Leading Jet $m_{SD}$ [GeV]"),
        'axis_y': hist.axis.Regular(bins=17, start=300, stop=1000, name="pt", label="Leading Jet $p_{T}$ [GeV]"),
        'proc_x': lambda events: ak.fill_none(ak.pad_none(events.FatJet.msoftdrop, 1, clip=True)[:, 0], np.nan),
        'proc_y': lambda events: ak.fill_none(ak.pad_none(events.FatJet.pt, 1, clip=True)[:, 0], np.nan)
    },
    'mjj_vs_deta': {
        'label_x': "Dijet $m_{jj}$ [GeV]",
        'label_y': "Dijet $|\\Delta\\eta|$",
        'axis_x': hist.axis.Regular(bins=20, start=0, stop=2000, name="mjj", label="Dijet $m_{jj}$ [GeV]"),
        'axis_y': hist.axis.Regular(bins=16, start=0, stop=8,    name="deta", label="Dijet $|\\Delta\\eta|$"),
        'proc_x': lambda events: compute_vbf_dijet(events)[0],
        'proc_y': lambda events: compute_vbf_dijet(events)[1],
    }
}

trigger_dict_periods = {
    '2022': [
        'AK8PFJet250_SoftDropMass40_PFAK8ParticleNetBB0p35',
        'QuadPFJet70_50_40_35_PFBTagParticleNet_2BTagSum0p65'
    ],
    '2022EE': [
        'AK8PFJet250_SoftDropMass40_PFAK8ParticleNetBB0p35',
        'QuadPFJet70_50_40_35_PFBTagParticleNet_2BTagSum0p65'
    ],
    '2023': [
        'AK8PFJet250_SoftDropMass40_PNetBB0p06',
        'PFHT340_QuadPFJet70_50_40_40_PNet2BTagMean0p70',
        'VBF_DiPFJet125_45_Mjj720_Detajj3p0'
    ],
    '2023BPix': [
        'AK8PFJet250_SoftDropMass40_PNetBB0p06',
        'PFHT340_QuadPFJet70_50_40_40_PNet2BTagMean0p70',
        'VBF_DiPFJet125_45_Mjj720_Detajj3p0'
    ]
}

# Muon reference triggers for SF calculation
muon_triggers = {
    '2022': ["HLT_Mu50", "HLT_CascadeMu100", "HLT_HighPtTkMu100", "HLT_IsoMu24"],
    '2022EE': ["HLT_Mu50", "HLT_CascadeMu100", "HLT_HighPtTkMu100", "HLT_IsoMu24"],
    '2023': ["HLT_Mu50", "HLT_CascadeMu100", "HLT_HighPtTkMu100", "HLT_IsoMu24"],
    '2023BPix': ["HLT_Mu50", "HLT_CascadeMu100", "HLT_HighPtTkMu100", "HLT_IsoMu24"],
}

def create_baseline_selection_mask_new(events, tag):
    n_events = len(events)
    baseline_mask = np.ones(n_events, dtype=bool)

    # Step 1: Common jet selection
    jets_all = events.Jet[events.Jet.pt > 15]
    has_jets = ak.num(jets_all) >= 1
    baseline_mask &= ak.to_numpy(has_jets)

    # Step 2: General selection on FatJets
    fatjets = events.FatJet
    fatjet_mask = (fatjets.pt > 250) & (abs(fatjets.eta) < 2.5) & (fatjets.particleNet_XbbVsQCD > 0.4)
    has_fatjet = ak.sum(fatjet_mask, axis=1) >= 1
    baseline_mask &= ak.to_numpy(has_fatjet)

    candidatejet = fatjets[
            (fatjets.pt > 200)
            & (abs(fatjets.eta) < 2.5)
            & fatjets.isTight
        ]
    candidatejet = candidatejet[:, :2]
    candidatejet = ak.firsts(candidatejet[ak.argmax(candidatejet.particleNet_XbbVsQCD, axis=1, keepdims=True)])

    # Step 3: VBF topology selection (for signal MC efficiency evaluation)
    # This IS used when evaluating trigger eff on VBF H->bb MC vs ggF H->bb MC
    if tag == "VBF":
        jets = events.Jet
        jets = jets[
            (jets.pt > 30.)
            & (abs(jets.eta) < 5.0)
            & jets.isTight
        ]
        jets = jets[:, :4]
        has_two_jets = ak.num(jets) >= 2

        dR = jets.delta_r(candidatejet)
        ak4_outside_ak8 = jets[dR > 0.8]

        jet1 = ak4_outside_ak8[:, 0:1]
        jet2 = ak4_outside_ak8[:, 1:2]

        deta = abs(ak.firsts(jet1).eta - ak.firsts(jet2).eta)
        mjj = ( ak.firsts(jet1) + ak.firsts(jet2) ).mass

        has_valid_pair = ((deta > 3.5) & (mjj > 1000))
        vbf_mask = has_two_jets & has_valid_pair
        baseline_mask &= ak.to_numpy(vbf_mask)

    # Step 4: Muon veto - require at least one loose muon far from leading FatJet
    muons = events.Muon
    loose_muon_selection = (
        (muons.pt > 25) & (abs(muons.eta) < 2.4) & (muons.looseId) & (muons.pfRelIso04_all < 0.25)
    )
    loose_muons = muons[loose_muon_selection]
    has_loose_muon = ak.num(loose_muons) >= 1

    # Veto jets near the muon: compute ΔR(mu, leading FatJet) and require > 0.8
    leading_fj = ak.firsts(ak.pad_none(events.FatJet, 1, clip=True))
    dphi = np.abs(((loose_muons.phi - leading_fj.phi + np.pi) % (2 * np.pi)) - np.pi)
    deta = loose_muons.eta - leading_fj.eta
    dr = np.sqrt(dphi**2 + deta**2)
    far_enough = ak.fill_none(ak.any(dr > 0.8, axis=1), True)

    muon_veto = has_loose_muon & far_enough
    baseline_mask &= ak.to_numpy(muon_veto)

    assert len(baseline_mask) == n_events, "Baseline mask length does not match number of events!"
    return baseline_mask


class ScaleFactor2DProcessor(processor.ProcessorABC):
    """
    Calculate 2D trigger scale factors (leading jet pT vs mass) by comparing data and MC efficiencies.
    """
    def __init__(self, year, trig_vars_2d, baseline_key='VBF'):
        self.year = str(year)
        self.trig_vars_2d = trig_vars_2d
        self.baseline_key = baseline_key

        # Get trigger list and muon triggers for this year
        self.triggers = trigger_dict_periods.get(self.year, [])
        self.muon_triggers = muon_triggers.get(self.year, [])

        # Initialize output using accumulators
        self.output = dict_accumulator({
            'Baseline': dict_accumulator({
                var_name: dict_accumulator({
                    'x': list_accumulator(),
                    'y': list_accumulator()
                })
                for var_name in trig_vars_2d
            }),
            'Numerator': dict_accumulator({
                var_name: dict_accumulator({
                    'pass_x': list_accumulator(),
                    'pass_y': list_accumulator()
                })
                for var_name in trig_vars_2d
            }),
            'PerTrigger': dict_accumulator({
                trigger: dict_accumulator({
                    var_name: dict_accumulator({
                        'pass_x': list_accumulator(),
                        'pass_y': list_accumulator()
                    })
                    for var_name in trig_vars_2d
                })
                for trigger in self.triggers
            })
        })

    def process(self, events):
        output = self.output
        dataset = events.metadata['dataset']
        is_mc = hasattr(events, "genWeight")

        # First, apply reference muon triggers
        reference_trigger_paths = self.muon_triggers
        fired_reference_triggers = ak.zeros_like(events.event, dtype=bool)
        for trig in reference_trigger_paths:
            tfield = trig[4:] if trig.startswith('HLT_') else trig
            if tfield in events.HLT.fields:
                fired_reference_triggers = fired_reference_triggers | events.HLT[tfield]

        events = events[fired_reference_triggers]

        if len(events) == 0:
            return output

        # Apply baseline selection
        baseline = create_baseline_selection_mask_new(events, tag=self.baseline_key)

        # Compute 2D variables
        variables = {}
        for var_name, var_info in self.trig_vars_2d.items():
            var_x = var_info['proc_x'](events)
            var_y = var_info['proc_y'](events)
            variables[var_name] = {'x': var_x, 'y': var_y}

        # Create a valid mask where all variables are not NaN
        valid_vars_mask = np.ones(len(events), dtype=bool)
        for var_data in variables.values():
            valid_vars_mask &= ~np.isnan(ak.to_numpy(var_data['x']))
            valid_vars_mask &= ~np.isnan(ak.to_numpy(var_data['y']))

        # Combined selection for baseline (denominator - no HLT trigger requirement)
        selection_baseline = baseline & valid_vars_mask

        # Fill baseline histograms (denominator)
        for var_name in self.trig_vars_2d:
            var_x = variables[var_name]['x']
            var_y = variables[var_name]['y']

            var_x_baseline = var_x[selection_baseline]
            var_y_baseline = var_y[selection_baseline]

            output['Baseline'][var_name]['x'].extend(ak.to_numpy(var_x_baseline).tolist())
            output['Baseline'][var_name]['y'].extend(ak.to_numpy(var_y_baseline).tolist())

        # Build numerator from the OR of all HLT triggers configured for this year
        if len(self.triggers) > 0:
            combined_trigger_mask = ak.zeros_like(events.event, dtype=bool)
            for trigger in self.triggers:
                tfield = trigger[4:] if trigger.startswith('HLT_') else trigger
                if tfield in events.HLT.fields:
                    combined_trigger_mask = combined_trigger_mask | events.HLT[tfield]
        else:
            combined_trigger_mask = ak.zeros_like(baseline, dtype=bool)

        selection_pass = baseline & combined_trigger_mask & valid_vars_mask

        # Fill numerator histograms (combined trigger OR)
        for var_name in self.trig_vars_2d:
            var_x = variables[var_name]['x']
            var_y = variables[var_name]['y']

            var_x_pass = var_x[selection_pass]
            var_y_pass = var_y[selection_pass]

            output['Numerator'][var_name]['pass_x'].extend(ak.to_numpy(var_x_pass).tolist())
            output['Numerator'][var_name]['pass_y'].extend(ak.to_numpy(var_y_pass).tolist())

        # Fill per-trigger histograms
        for trigger in self.triggers:
            tfield = trigger[4:] if trigger.startswith('HLT_') else trigger
            if tfield in events.HLT.fields:
                trigger_mask = events.HLT[tfield]
                selection_pass_single = baseline & trigger_mask & valid_vars_mask

                for var_name in self.trig_vars_2d:
                    var_x = variables[var_name]['x']
                    var_y = variables[var_name]['y']

                    var_x_pass = var_x[selection_pass_single]
                    var_y_pass = var_y[selection_pass_single]

                    output['PerTrigger'][trigger][var_name]['pass_x'].extend(ak.to_numpy(var_x_pass).tolist())
                    output['PerTrigger'][trigger][var_name]['pass_y'].extend(ak.to_numpy(var_y_pass).tolist())

        return output

    def postprocess(self, accumulator):
        # Convert lists to arrays
        for key in accumulator:
            if key == 'Baseline':
                for var_name in accumulator[key]:
                    accumulator[key][var_name]['x'] = np.array(accumulator[key][var_name]['x'])
                    accumulator[key][var_name]['y'] = np.array(accumulator[key][var_name]['y'])
            elif key == 'Numerator':
                for var_name in accumulator[key]:
                    accumulator[key][var_name]['pass_x'] = np.array(accumulator[key][var_name]['pass_x'])
                    accumulator[key][var_name]['pass_y'] = np.array(accumulator[key][var_name]['pass_y'])
            elif key == 'PerTrigger':
                for trigger in accumulator[key]:
                    for var_name in accumulator[key][trigger]:
                        accumulator[key][trigger][var_name]['pass_x'] = np.array(accumulator[key][trigger][var_name]['pass_x'])
                        accumulator[key][trigger][var_name]['pass_y'] = np.array(accumulator[key][trigger][var_name]['pass_y'])
        return accumulator


def plot_2d_scale_factors(output_data, output_mc, trig_vars_2d, save_dir=None, year=2022, show_img=True):
    """
    Plot 2D scale factors by comparing data and MC trigger efficiencies.

    Parameters:
    - output_data: dict - Output from ScaleFactor2DProcessor for data
    - output_mc: dict - Output from ScaleFactor2DProcessor for MC
    - trig_vars_2d: dict - Dictionary of 2D trigger variables
    - save_dir: str, optional - Directory to save the figures
    - year: int, optional - Year label for the plots
    - show_img: bool, optional - Whether to display the images
    """
    if save_dir is None:
        save_dir = "./figures_sf_2d"
    os.makedirs(save_dir, exist_ok=True)

    plt.rcParams.update({"font.size": 12})

    for var_name, var_info in trig_vars_2d.items():
        # Get bin edges
        bins_x = var_info['axis_x'].edges
        bins_y = var_info['axis_y'].edges

        # Get baseline (total) data for both data and MC
        baseline_x_data = np.array(output_data['Baseline'][var_name]['x'])
        baseline_y_data = np.array(output_data['Baseline'][var_name]['y'])
        baseline_x_mc = np.array(output_mc['Baseline'][var_name]['x'])
        baseline_y_mc = np.array(output_mc['Baseline'][var_name]['y'])

        # Get numerator data for both data and MC
        pass_x_data = np.array(output_data['Numerator'][var_name]['pass_x'])
        pass_y_data = np.array(output_data['Numerator'][var_name]['pass_y'])
        pass_x_mc = np.array(output_mc['Numerator'][var_name]['pass_x'])
        pass_y_mc = np.array(output_mc['Numerator'][var_name]['pass_y'])

        # Create 2D histograms for baseline (denominator)
        hist_baseline_data, xedges, yedges = np.histogram2d(
            baseline_x_data, baseline_y_data,
            bins=[bins_x, bins_y]
        )
        hist_baseline_mc, _, _ = np.histogram2d(
            baseline_x_mc, baseline_y_mc,
            bins=[bins_x, bins_y]
        )

        # Create 2D histograms for passing events (numerator)
        hist_pass_data, _, _ = np.histogram2d(
            pass_x_data, pass_y_data,
            bins=[bins_x, bins_y]
        )
        hist_pass_mc, _, _ = np.histogram2d(
            pass_x_mc, pass_y_mc,
            bins=[bins_x, bins_y]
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

        # Calculate scale factor
        valid_sf = (hist_baseline_data > 0) & (hist_baseline_mc > 0) & (eff_mc > 0)
        sf = np.divide(
            eff_data, eff_mc,
            out=np.ones_like(eff_data, dtype=float),
            where=valid_sf
        )

        # Mask invalid SF bins
        sf[~valid_sf] = np.nan

        # Calculate total efficiency and SF
        total_pass_data = np.sum(hist_pass_data)
        total_baseline_data = np.sum(hist_baseline_data)
        total_eff_data = total_pass_data / total_baseline_data if total_baseline_data > 0 else 0.0

        total_pass_mc = np.sum(hist_pass_mc)
        total_baseline_mc = np.sum(hist_baseline_mc)
        total_eff_mc = total_pass_mc / total_baseline_mc if total_baseline_mc > 0 else 0.0

        total_sf = total_eff_data / total_eff_mc if total_eff_mc > 0 else 1.0

        # Create figure with 3 subplots (Data Eff, MC Eff, SF)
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
        cbar1.set_label('Efficiency', fontsize=12)
        ax1.set_xlabel(var_info['label_x'], fontsize=12)
        ax1.set_ylabel(var_info['label_y'], fontsize=12)
        ax1.set_title(f"Data Efficiency\nOverall: {total_eff_data:.2%}", fontsize=12)
        hep.cms.label(ax=ax1, data=True, year=year, com="13.6", fontsize=10)

        # Plot 2: MC Efficiency
        ax2 = axes[1]
        im2 = ax2.pcolormesh(
            xedges, yedges, eff_mc.T,
            cmap='RdYlGn',
            vmin=0, vmax=1,
            shading='flat'
        )
        cbar2 = plt.colorbar(im2, ax=ax2)
        cbar2.set_label('Efficiency', fontsize=12)
        ax2.set_xlabel(var_info['label_x'], fontsize=12)
        ax2.set_ylabel(var_info['label_y'], fontsize=12)
        ax2.set_title(f"MC Efficiency\nOverall: {total_eff_mc:.2%}", fontsize=12)
        hep.cms.label(ax=ax2, data=False, year=year, com="13.6", label="Simulation", fontsize=10)

        # Plot 3: Scale Factor
        ax3 = axes[2]
        im3 = ax3.pcolormesh(
            xedges, yedges, sf.T,
            cmap='RdBu_r',
            vmin=0.8, vmax=1.2,
            shading='flat'
        )
        cbar3 = plt.colorbar(im3, ax=ax3)
        cbar3.set_label('Scale Factor (Data/MC)', fontsize=12)
        ax3.set_xlabel(var_info['label_x'], fontsize=12)
        ax3.set_ylabel(var_info['label_y'], fontsize=12)
        ax3.set_title(f"Scale Factor\nOverall: {total_sf:.3f}", fontsize=12)
        hep.cms.label(ax=ax3, data=True, year=year, com="13.6", fontsize=10)

        plt.tight_layout()

        # Save figure
        save_path = os.path.join(save_dir, f"scale_factor_{var_name}_2d.png")
        print(f"Saving 2D SF plot to: {save_path}")
        plt.savefig(save_path, dpi=200, bbox_inches='tight')

        if show_img:
            plt.show()
        else:
            print(f"Saved {save_path}")

        plt.close(fig)


def generate_per_trigger_efficiency_csv(output_data, output_mc, trig_vars_2d, triggers, save_dir=None, year='2022', pt_min=450, pt_max=1000, msd_min=0, msd_max=300):
    """
    Generate CSV files with per-trigger efficiencies for data and MC.
    Applies kinematic cuts (pT >= pt_min GeV) for efficiency calculation as per AN methodology.

    Parameters:
    - output_data: dict - Output from ScaleFactor2DProcessor for data
    - output_mc: dict - Output from ScaleFactor2DProcessor for MC
    - trig_vars_2d: dict - Dictionary of 2D trigger variables
    - triggers: list - List of trigger names for this period
    - save_dir: str, optional - Directory to save CSV files
    - year: str - Year/period label
    - pt_min: float - Minimum pT for efficiency calculation (default 450 GeV)
    - pt_max: float - Maximum pT for efficiency calculation (default 1000 GeV)
    - msd_min: float - Minimum mSD for efficiency calculation (default 0 GeV)
    - msd_max: float - Maximum mSD for efficiency calculation (default 300 GeV)
    """
    if save_dir is None:
        save_dir = "./output"
    os.makedirs(save_dir, exist_ok=True)

    import csv

    # Process pt_vs_msd variable
    var_name = 'pt_vs_msd'
    if var_name not in trig_vars_2d:
        print(f"Warning: {var_name} not found in trig_vars_2d")
        return

    # Get baseline data for data and MC
    baseline_x_data = np.array(output_data['Baseline'][var_name]['x'])  # mSD
    baseline_y_data = np.array(output_data['Baseline'][var_name]['y'])  # pT
    baseline_x_mc = np.array(output_mc['Baseline'][var_name]['x'])
    baseline_y_mc = np.array(output_mc['Baseline'][var_name]['y'])

    # Apply kinematic cuts for efficiency calculation (pT >= pt_min, mSD range)
    baseline_cut_data = (baseline_y_data >= pt_min) & (baseline_y_data < pt_max) & \
                        (baseline_x_data >= msd_min) & (baseline_x_data < msd_max)
    baseline_cut_mc = (baseline_y_mc >= pt_min) & (baseline_y_mc < pt_max) & \
                      (baseline_x_mc >= msd_min) & (baseline_x_mc < msd_max)

    n_baseline_data = np.sum(baseline_cut_data)
    n_baseline_mc = np.sum(baseline_cut_mc)

    print(f"\n{'='*60}")
    print(f"Per-Trigger Efficiency Calculation for {year}")
    print(f"Kinematic region: {pt_min} ≤ pT < {pt_max} GeV, {msd_min} ≤ mSD < {msd_max} GeV")
    print(f"Baseline events - Data: {n_baseline_data}, MC: {n_baseline_mc}")
    print(f"{'='*60}\n")

    # Prepare CSV data
    csv_data = []
    csv_data.append(['Trigger', 'Data_Efficiency', 'Data_Pass', 'Data_Total',
                     'MC_Efficiency', 'MC_Pass', 'MC_Total', 'Scale_Factor'])

    # Calculate efficiency for each trigger
    for trigger in triggers:
        # Get per-trigger passing events
        if trigger not in output_data['PerTrigger']:
            print(f"Warning: Trigger {trigger} not found in data output")
            continue

        pass_x_data = np.array(output_data['PerTrigger'][trigger][var_name]['pass_x'])
        pass_y_data = np.array(output_data['PerTrigger'][trigger][var_name]['pass_y'])
        pass_x_mc = np.array(output_mc['PerTrigger'][trigger][var_name]['pass_x'])
        pass_y_mc = np.array(output_mc['PerTrigger'][trigger][var_name]['pass_y'])

        # Apply kinematic cuts
        pass_cut_data = (pass_y_data >= pt_min) & (pass_y_data < pt_max) & \
                        (pass_x_data >= msd_min) & (pass_x_data < msd_max)
        pass_cut_mc = (pass_y_mc >= pt_min) & (pass_y_mc < pt_max) & \
                      (pass_x_mc >= msd_min) & (pass_x_mc < msd_max)

        n_pass_data = np.sum(pass_cut_data)
        n_pass_mc = np.sum(pass_cut_mc)

        # Calculate efficiencies
        eff_data = n_pass_data / n_baseline_data if n_baseline_data > 0 else 0.0
        eff_mc = n_pass_mc / n_baseline_mc if n_baseline_mc > 0 else 0.0
        sf = eff_data / eff_mc if eff_mc > 0 else 1.0

        # Simplify trigger name for display
        trigger_display = trigger.replace('HLT_', '')

        csv_data.append([
            trigger_display,
            f"{eff_data:.4f}",
            f"{n_pass_data}",
            f"{n_baseline_data}",
            f"{eff_mc:.4f}",
            f"{n_pass_mc}",
            f"{n_baseline_mc}",
            f"{sf:.4f}"
        ])

        print(f"{trigger_display:60s} | Data: {eff_data:.2%} ({n_pass_data}/{n_baseline_data}) | MC: {eff_mc:.2%} ({n_pass_mc}/{n_baseline_mc}) | SF: {sf:.4f}")

    # Calculate combined (OR) efficiency
    pass_x_data = np.array(output_data['Numerator'][var_name]['pass_x'])
    pass_y_data = np.array(output_data['Numerator'][var_name]['pass_y'])
    pass_x_mc = np.array(output_mc['Numerator'][var_name]['pass_x'])
    pass_y_mc = np.array(output_mc['Numerator'][var_name]['pass_y'])

    pass_cut_data = (pass_y_data >= pt_min) & (pass_y_data < pt_max) & \
                    (pass_x_data >= msd_min) & (pass_x_data < msd_max)
    pass_cut_mc = (pass_y_mc >= pt_min) & (pass_y_mc < pt_max) & \
                  (pass_x_mc >= msd_min) & (pass_x_mc < msd_max)

    n_pass_data = np.sum(pass_cut_data)
    n_pass_mc = np.sum(pass_cut_mc)

    eff_data = n_pass_data / n_baseline_data if n_baseline_data > 0 else 0.0
    eff_mc = n_pass_mc / n_baseline_mc if n_baseline_mc > 0 else 0.0
    sf = eff_data / eff_mc if eff_mc > 0 else 1.0

    csv_data.append([
        'Combined (OR)',
        f"{eff_data:.4f}",
        f"{n_pass_data}",
        f"{n_baseline_data}",
        f"{eff_mc:.4f}",
        f"{n_pass_mc}",
        f"{n_baseline_mc}",
        f"{sf:.4f}"
    ])

    print(f"{'Combined (OR)':60s} | Data: {eff_data:.2%} ({n_pass_data}/{n_baseline_data}) | MC: {eff_mc:.2%} ({n_pass_mc}/{n_baseline_mc}) | SF: {sf:.4f}")

    # Write CSV file
    csv_filename = os.path.join(save_dir, f"per_trigger_efficiency_{year}.csv")
    with open(csv_filename, 'w', newline='') as csvfile:
        writer = csv.writer(csvfile)
        writer.writerows(csv_data)

    print(f"\nSaved per-trigger efficiency table to: {csv_filename}")
    print(f"{'='*60}\n")


if __name__ == "__main__":
    import argparse

    # Parse command line arguments
    parser = argparse.ArgumentParser(description="2D Scale Factor Analysis")
    parser.add_argument('--year', required=False, choices=list(trigger_dict_periods.keys()), default='2022',
                        help="Year of the dataset (e.g., 2022, 2023, etc.).")
    parser.add_argument('--test', action='store_true',
                        help="Test mode: only process first 10 ROOT files.")
    args = parser.parse_args()

    year = args.year
    test_mode = args.test

    if test_mode:
        print(f'Running in TEST mode: only processing first 10 files')
    print(f'Processing period {year}')

    # File dictionaries
    file_dict_periods = {
        '2022': {'ttbar': "TTtoLNu2Q", 'MuonData': "Muon_Run2022C"},
        '2022EE': {'ttbar': "TTtoLNu2Q", 'MuonData': "Muon_Run2022E"},
        '2023': {'ttbar': "TTtoLNu2Q", 'MuonData': "Muon0_Run2023C-v4"},
        '2023BPix': {'ttbar': "TTtoLNu2Q", 'MuonData': "Muon0_Run2023D-v1"}
    }

    prod_modes_map = file_dict_periods[year]

    # For trigger efficiency on signal MC: keep VBF/ggF separate
    # (using different MC samples: VBF H->bb MC and ggF H->bb MC)
    prod_modes = ['VBF', 'ggF']

    for prod_mode in prod_modes:
        print(f"\n{'='*60}")
        print(f"Processing production mode: {prod_mode}")
        print(f"{'='*60}\n")

        # Load fileset for both data and MC
        fileset = {}

        for dataset_type, file_key in prod_modes_map.items():
            json_path = os.path.join(f'infiles/{year}', f"{year}_{dataset_type}.json")
            print(f"Reading: {json_path} (key: {file_key})")

            if not os.path.exists(json_path):
                print(f"  Warning: {json_path} not found. Skipping {dataset_type}.")
                continue

            with open(json_path, 'r') as file:
                data = json.load(file)

            samples = data.get(file_key, [])

            # Apply test mode limit if enabled
            if test_mode:
                samples = samples[:10]
                print(f"TEST MODE: Limited to {len(samples)} files")

            dataset_key = f"{dataset_type}_{year}"
            fileset[dataset_key] = samples
            print(f"Loaded {len(samples)} files for dataset '{dataset_key}'")

        if len(fileset) == 0:
            print(f"Error: No data loaded for production mode {prod_mode}")
            continue

        print("Constructed fileset:")
        print(json.dumps(fileset, indent=2))

        # Run processor for each dataset
        outputs = {}

        iterative_run = processor.Runner(
            executor=processor.FuturesExecutor(compression=None, workers=2),
            schema=NanoAODSchema,
            skipbadfiles=True,
            savemetrics=True,
        )

        for dataset_key in fileset.keys():
            print(f"\nRunning 2D SF processor for {dataset_key}...")
            temp_fileset = {dataset_key: fileset[dataset_key]}

            out = iterative_run(
                temp_fileset,
                treename="Events",
                processor_instance=ScaleFactor2DProcessor(year, trig_vars_2d, baseline_key=prod_mode),
            )
            outputs[dataset_key] = out[0]

        # Separate data and MC outputs
        data_key = [k for k in outputs.keys() if 'Muon' in k][0] if any('Muon' in k for k in outputs.keys()) else None
        mc_key = [k for k in outputs.keys() if 'ttbar' in k][0] if any('ttbar' in k for k in outputs.keys()) else None

        if data_key is None or mc_key is None:
            print("Error: Missing data or MC output. Skipping plots.")
            continue

        output_data = outputs[data_key]
        output_mc = outputs[mc_key]

        # Save outputs
        FIGURES_DIR = os.path.join(os.getcwd(), "figures_sf_2d/", f"{year}/{prod_mode}/")
        os.makedirs(FIGURES_DIR, exist_ok=True)

        output_path_data = os.path.join(os.getcwd(), f"output/sf_2d_{year}_{prod_mode}_data.coffea")
        output_path_mc = os.path.join(os.getcwd(), f"output/sf_2d_{year}_{prod_mode}_mc.coffea")
        os.makedirs(os.path.dirname(output_path_data), exist_ok=True)

        util.save(output_data, output_path_data)
        util.save(output_mc, output_path_mc)
        print(f"Saved data output to {output_path_data}")
        print(f"Saved MC output to {output_path_mc}")

        # Generate plots
        plot_2d_scale_factors(
            output_data,
            output_mc,
            trig_vars_2d,
            save_dir=FIGURES_DIR,
            year=year,
            show_img=False
        )

        print(f"\nAll plots for {prod_mode} saved to {FIGURES_DIR}")

        # Generate per-trigger efficiency CSV (apply pT >= 450 GeV cut as per AN)
        csv_output_dir = os.path.join(os.getcwd(), "output", year, prod_mode)
        os.makedirs(csv_output_dir, exist_ok=True)

        generate_per_trigger_efficiency_csv(
            output_data,
            output_mc,
            trig_vars_2d,
            triggers=trigger_dict_periods[year],
            save_dir=csv_output_dir,
            year=f"{year}_{prod_mode}",
            pt_min=450,  # AN kinematic region
            pt_max=1000,
            msd_min=0,
            msd_max=300
        )

    print(f"\n{'='*60}")
    print(f"Completed processing for all production modes")
    print(f"{'='*60}")
