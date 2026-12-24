"""Signal-MC trigger efficiency: ggF / VBF (and any other signal sample)
under the current_OR vs augmented_OR trigger soups, with the analysis baseline
(pT > 450, mSD > 40) but WITHOUT the Z(μμ)-style muon veto.

Why this exists: scale_factor_2d.py measures SF on data + QCD/ttbar MC using a
Z(μμ)-orthogonal probe. For *signal* MC (ggF→bb, VBF→bb, …) we just want to
know what fraction of analysis-region events fire the trigger soup — no probe,
no orthogonal trigger. This gives the "trigger acceptance" numbers + plots that
parallel the SF pipeline for the AN.

Mirrors scale_factor_2d.py coverage:
  - efficiency vs leading-jet pT, mSD, and Xbb+Xcc score
  - split by AN Sec 5.1 regions: inclusive, fail, pass_bb, pass_cc

Output per (year, sample, region):
    figures_signal_eff/<year>/<sample>/<region>/per_trigger_efficiency.csv
    figures_signal_eff/<year>/<sample>/<region>/eff_vs_{pt,msd,score}.png

Usage
-----
    python3 study_signal_eff.py --year 2022 --sample both --quick-files 10
    python3 study_signal_eff.py --year 2022 --sample both
    python3 study_signal_eff.py --year 2023 --sample VBF \
        --candidates VBF_DiPFJet125_45_Mjj720_Detajj3p0
    python3 study_signal_eff.py --year 2024 --sample VH

VH is the analysis's third signal category. It is built from hadronic-V
samples only (the signal selection vetoes leptons and requires MET < 140), and
unlike ggF / VBF it combines several datasets with different cross sections, so
each is run separately with genWeight and summed with xsec / sum(genWeight).
"""
from __future__ import annotations
import argparse
import json
import os
import sys
import warnings
warnings.filterwarnings('ignore')

import numpy as np
import awkward as ak
import hist
from mc_weights import binomial_inputs
from coffea import processor
from coffea.nanoevents import NanoAODSchema
from coffea.processor import dict_accumulator, list_accumulator

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mplhep as hep
plt.style.use(hep.style.ROOT)

# Reuse helpers + trigger lists from scale_factor_2d.py
from scale_factor_2d import (
    create_baseline_selection_mask_new,
    binomial_eff_err,
    trigger_dict_periods as CURRENT_TRIGGERS_BY_YEAR,
    round_robin_sample_lists,
    get_txbb_txcc_score,
    get_txbb_score,
    get_xbb_score,
    get_xcc_score,
    corrected_jetid_tight_mask,
)

# per-event array columns: leading-jet pt/msd (SF binning), and the candidate
# (highest-TXbbcc) jet's pt/msd and tagger scores, so threshold scans on the
# candidate and TXbb-binned regions can be done offline
ARR_KEYS = ("pt", "msd", "score", "cand_pt", "cand_msd", "txbb", "xbb", "xcc")
from study_extra_triggers import CANDIDATE_TRIGGERS, PT_EDGES

# VH = hadronic-V samples, keyed by the infiles JSON they live in. Cross
# sections [pb] are the AN's (sig-samples.tex / hbb-run3 xsec.json).
VH_COMPONENTS = {
    "WH": ["WminusH_Hto2B_Wto2Q", "WplusH_Hto2B_Wto2Q"],
    "ZH": ["ZH_Hto2B_Zto2Q", "ggZH_Hto2B_Zto2Q"],
}
VH_XSEC_PB = {
    "WminusH_Hto2B_Wto2Q": 0.349, "WplusH_Hto2B_Wto2Q": 0.222,
    "ZH_Hto2B_Zto2Q": 0.3253, "ggZH_Hto2B_Zto2Q": 0.05477,
}

# input-list directory (set from --infiles-dir)
INFILES_DIR = "infiles"

# AN Sec 5.1 regions (inclusive + the bb/cc/fail split)
REGIONS = ["inclusive", "fail", "pass_bb", "pass_cc"]

# Variable binning (pT matches scale_factor_2d post-pT>450; mSD matches its
# _msd_edges; score is the Xbb+Xcc tagger axis 0..1).
MSD_EDGES = [0, 30, 60, 90, 120, 160, 220, 300]
VAR_SPECS = {
    "pt":    (hist.axis.Variable(PT_EDGES,  name="val"), "Leading AK8 jet $p_T$ [GeV]"),
    "msd":   (hist.axis.Variable(MSD_EDGES, name="val"), "Leading AK8 jet $m_{SD}$ [GeV]"),
    "score": (hist.axis.Regular(20, 0.0, 1.0, name="val"), "Leading AK8 jet $X_{bb}+X_{cc}$"),
}


# ---------------------------------------------------------------------------
# Processor
# ---------------------------------------------------------------------------
class SignalEffProcessor(processor.ProcessorABC):
    """Trigger efficiency on signal MC vs pT / mSD / score, in 4 regions.

    Baseline = analysis preselection (pT>450, mSD>40, FatJet preselection,
    JetID) WITHOUT the muon veto and WITHOUT a reference trigger. The region
    split (fail/pass_bb/pass_cc) reuses create_baseline_selection_mask_new so
    the definitions are identical to the SF pipeline.
    """

    def __init__(self, year, current_triggers, candidate_triggers,
                 use_jetid_correction=True,
                 probe_pt_min=None, probe_ht_min=None,
                 baseline_pt_min=450.0, weighted=False):
        self.year = year
        self.current_triggers = list(current_triggers)
        self.candidate_triggers = list(candidate_triggers)
        self.all_triggers = self.current_triggers + self.candidate_triggers
        self.use_jetid_correction = use_jetid_correction
        self.probe_pt_min = probe_pt_min
        self.probe_ht_min = probe_ht_min
        self.baseline_pt_min = float(baseline_pt_min)
        # weighted=True fills with genWeight and also books sum(w^2) and the
        # sum of genWeight over all processed events, so a sample can be
        # normalised and combined with others (VH). Unweighted output is
        # byte-for-byte what it was before this option existed.
        self.weighted = bool(weighted)

        self.cats = (
            ["baseline"]
            + [f"trig_{t}" for t in self.all_triggers]
            + ["current_OR", "augmented_OR", "gain_new_only"]
        )
        region_axis = hist.axis.StrCategory(REGIONS, name="region")
        cat_axis = hist.axis.StrCategory(self.cats, name="cat")
        hists = {}
        for vname, (vaxis, _label) in VAR_SPECS.items():
            hists[f"h_{vname}"] = hist.Hist(region_axis, cat_axis, vaxis,
                                            storage="weight" if self.weighted else "double")
        hists["counts"] = dict_accumulator(
            {f"{r}/{c}": 0 for r in REGIONS for c in self.cats}
        )
        if self.weighted:
            hists["counts_w2"] = dict_accumulator(
                {f"{r}/{c}": 0.0 for r in REGIONS for c in self.cats}
            )
            hists["sumw_all"] = processor.value_accumulator(float)
        hists["missing_triggers"] = dict_accumulator()
        # Per-event (pt, msd, score) arrays so downstream tools can (a) apply the
        # 2D SF map event-by-event and (b) re-scan the pT threshold offline,
        # without re-running the production. Mirrors scale_factor_2d's layout.
        hists["arrays"] = dict_accumulator({
            r: dict_accumulator({
                c: dict_accumulator({
                    k: list_accumulator()
                    for k in (ARR_KEYS + ("w",) if self.weighted else ARR_KEYS)
                })
                for c in ("baseline", "current_OR", "augmented_OR")
            })
            for r in REGIONS
        })
        self._accumulator = dict_accumulator(hists)

    @property
    def accumulator(self):
        return self._accumulator

    def process(self, events):
        out = self.accumulator.copy()
        n0 = len(events)
        if n0 == 0:
            return out
        if self.weighted:
            wgt = ak.to_numpy(events.genWeight).astype(float)
            out["sumw_all"].add(float(wgt.sum()))
        else:
            wgt = None

        # ---- per-event observables (leading-pT FatJet for pT/mSD; leading-score
        #      candidate for the tagger-score axis, mirroring scale_factor_2d) ----
        fj_pt = ak.to_numpy(ak.fill_none(
            ak.firsts(ak.pad_none(events.FatJet.pt, 1, clip=True)), -1.0))
        fj_msd = ak.to_numpy(ak.fill_none(
            ak.firsts(ak.pad_none(events.FatJet.msoftdrop, 1, clip=True)), -1.0))

        fatjets = events.FatJet
        fj_tight = corrected_jetid_tight_mask(
            fatjets, jet_type="AK8", year=self.year,
            use_jetid_correction=self.use_jetid_correction)
        cand = fatjets[(fatjets.pt > 200) & (abs(fatjets.eta) < 2.5) & fj_tight][:, :2]
        cand_scores = get_txbb_txcc_score(cand)
        cand_lead = ak.firsts(cand[ak.argmax(cand_scores, axis=1, keepdims=True)])
        score = ak.to_numpy(ak.fill_none(get_txbb_txcc_score(cand_lead), -1.0))
        arr_cols = {
            "pt": fj_pt, "msd": fj_msd, "score": score,
            "cand_pt": ak.to_numpy(ak.fill_none(cand_lead.pt, -1.0)),
            "cand_msd": ak.to_numpy(ak.fill_none(cand_lead.msoftdrop, -1.0)),
            "txbb": ak.to_numpy(ak.fill_none(get_txbb_score(cand_lead), -1.0)),
            "xbb": ak.to_numpy(ak.fill_none(get_xbb_score(cand_lead), -1.0)),
            "xcc": ak.to_numpy(ak.fill_none(get_xcc_score(cand_lead), -1.0)),
        }

        val_by_var = {"pt": fj_pt, "msd": fj_msd, "score": score}

        # ---- per-trigger pass arrays (full events) ----
        trig_pass = {}
        for t in self.all_triggers:
            tfield = t[4:] if t.startswith("HLT_") else t
            if tfield in events.HLT.fields:
                trig_pass[t] = ak.to_numpy(getattr(events.HLT, tfield)).astype(bool)
            else:
                trig_pass[t] = np.zeros(n0, dtype=bool)
                out["missing_triggers"][t] = out["missing_triggers"].get(t, 0) + 1

        cur = (np.logical_or.reduce([trig_pass[t] for t in self.current_triggers])
               if self.current_triggers else np.zeros(n0, dtype=bool))
        cnd = (np.logical_or.reduce([trig_pass[t] for t in self.candidate_triggers])
               if self.candidate_triggers else np.zeros(n0, dtype=bool))
        aug = cur | cnd
        gain = cnd & ~cur
        cat_masks = {"baseline": np.ones(n0, dtype=bool)}
        for t in self.all_triggers:
            cat_masks[f"trig_{t}"] = trig_pass[t]
        cat_masks["current_OR"] = cur
        cat_masks["augmented_OR"] = aug
        cat_masks["gain_new_only"] = gain

        # ---- optional probe tightening (same cut for all regions) ----
        tight = np.ones(n0, dtype=bool)
        if self.probe_pt_min is not None:
            tight &= fj_pt > float(self.probe_pt_min)
        if self.probe_ht_min is not None:
            ak4 = (events.Jet.pt > 30) & (abs(events.Jet.eta) < 2.5)
            ht = ak.to_numpy(ak.sum(events.Jet.pt[ak4], axis=1))
            tight &= ht > float(self.probe_ht_min)

        # ---- per region: baseline mask (no muon veto) then fill ----
        for region in REGIONS:
            rmask = np.asarray(create_baseline_selection_mask_new(
                events, tag="Inclusive", year=self.year,
                txbb_region=region,
                use_jetid_correction=self.use_jetid_correction,
                require_muon=False,
                baseline_pt_min=self.baseline_pt_min,
            ), dtype=bool)
            rmask &= tight
            if rmask.sum() == 0:
                continue
            for cat, cmask in cat_masks.items():
                sel = rmask & cmask
                ns = int(sel.sum())
                if wgt is None:
                    out["counts"][f"{region}/{cat}"] += ns
                else:
                    out["counts"][f"{region}/{cat}"] += float(wgt[sel].sum())
                    out["counts_w2"][f"{region}/{cat}"] += float((wgt[sel] ** 2).sum())
                if ns == 0:
                    continue
                for vname in VAR_SPECS:
                    if wgt is None:
                        out[f"h_{vname}"].fill(region=region, cat=cat,
                                               val=val_by_var[vname][sel])
                    else:
                        out[f"h_{vname}"].fill(region=region, cat=cat,
                                               val=val_by_var[vname][sel], weight=wgt[sel])
                if cat in ("baseline", "current_OR", "augmented_OR"):
                    for k in ARR_KEYS:
                        out["arrays"][region][cat][k].extend(arr_cols[k][sel].tolist())
                    if wgt is not None:
                        out["arrays"][region][cat]["w"].extend(wgt[sel].tolist())
        return out

    def postprocess(self, accumulator):
        return accumulator


# ---------------------------------------------------------------------------
# Fileset loading
# ---------------------------------------------------------------------------
def load_signal_fileset(year: str, sample: str, quick_files):
    json_path = os.path.join(INFILES_DIR, year, f"{year}_{sample}.json")
    if not os.path.exists(json_path):
        raise FileNotFoundError(f"{json_path} missing — check signal-sample name.")
    with open(json_path) as f:
        sample_dict = json.load(f)
    sublists = [list(v) for v in sample_dict.values() if isinstance(v, list)]
    if quick_files:
        files = round_robin_sample_lists(sublists, quick_files)
    else:
        files = [f for sub in sublists for f in sub]
    return files


def load_vh_components(year: str, quick_files):
    """{component key: [files]} for the hadronic-V VH samples of `year`."""
    comps = {}
    for js, keys in VH_COMPONENTS.items():
        with open(os.path.join(INFILES_DIR, year, f"{year}_{js}.json")) as f:
            d = json.load(f)
        for k in keys:
            files = list(d.get(k, []))
            if quick_files:
                files = files[:quick_files]
            if files:
                comps[k] = files
    return comps


def combine_weighted(outs):
    """Sum per-component weighted outputs, each scaled by xsec / sum(genWeight).

    Only the pieces write_outputs and downstream tools read are combined:
    counts (sumw), counts_w2 (sumw2), the hists and the per-event arrays.
    """
    comb = None
    for key, o in outs.items():
        k = VH_XSEC_PB[key] / float(o["sumw_all"].value)
        scaled = {
            "counts": {c: v * k for c, v in o["counts"].items()},
            "counts_w2": {c: v * k * k for c, v in o["counts_w2"].items()},
            **{h: o[h] * k for h in (f"h_{v}" for v in VAR_SPECS)},
            "arrays": {r: {c: {**{a: list(o["arrays"][r][c][a]) for a in ARR_KEYS},
                               "w": [w * k for w in o["arrays"][r][c]["w"]]}
                           for c in o["arrays"][r]} for r in o["arrays"]},
            "missing_triggers": dict(o["missing_triggers"]),
            "components": {key: {"xsec_pb": VH_XSEC_PB[key],
                                 "sumw_all": float(o["sumw_all"].value)}},
        }
        if comb is None:
            comb = scaled
            continue
        for c, v in scaled["counts"].items():
            comb["counts"][c] += v
            comb["counts_w2"][c] += scaled["counts_w2"][c]
        for h in (f"h_{v}" for v in VAR_SPECS):
            comb[h] = comb[h] + scaled[h]
        for r in comb["arrays"]:
            for c in comb["arrays"][r]:
                for a in comb["arrays"][r][c]:
                    comb["arrays"][r][c][a] += scaled["arrays"][r][c][a]
        for t, n in scaled["missing_triggers"].items():
            comb["missing_triggers"][t] = comb["missing_triggers"].get(t, 0) + n
        comb["components"].update(scaled["components"])
    return comb


# ---------------------------------------------------------------------------
# Output (CSV + plots), per region
# ---------------------------------------------------------------------------
def _r(x):
    try:
        return round(float(x), 4)
    except Exception:
        return 0.0


def write_outputs(out, year, sample, current_triggers, candidate_triggers, save_base):
    all_triggers = current_triggers + candidate_triggers

    for region in REGIONS:
        save_dir = os.path.join(save_base, region)
        os.makedirs(save_dir, exist_ok=True)
        weighted = "counts_w2" in out
        base = out["counts"].get(f"{region}/baseline", 0)
        base = float(base) if weighted else int(base)

        # ---- CSV ----
        # weighted (VH): pass/total are sums of normalised weights and the
        # error uses the Kish effective count of the denominator
        def row(label, k):
            if not base:
                e, ue = 0.0, 0.0
            elif weighted:
                kk, nn = binomial_inputs(np.array([k]), np.array([base]),
                                         np.array([out["counts_w2"][f"{region}/baseline"]]))
                e, ue = binomial_eff_err(kk, nn)
                e, ue = float(e[0]), float(ue[0])
            else:
                e, ue = binomial_eff_err(k, base)
            return {"label": label, "pass": (f"{float(k):.6g}" if weighted else int(k)),
                    "total": (f"{float(base):.6g}" if weighted else int(base)),
                    "eff": _r(e), "eff_err": _r(ue)}

        rows = []
        for t in all_triggers:
            tag = "current" if t in current_triggers else "candidate"
            rows.append({"group": tag, **row(t, out["counts"].get(f"{region}/trig_{t}", 0))})
        for name in ["current_OR", "augmented_OR", "gain_new_only"]:
            rows.append({"group": "summary", **row(name, out["counts"].get(f"{region}/{name}", 0))})

        csv_path = os.path.join(save_dir, "per_trigger_efficiency.csv")
        headers = ["group", "label", "pass", "total", "eff", "eff_err"]
        with open(csv_path, "w") as f:
            f.write(",".join(headers) + "\n")
            for r in rows:
                f.write(",".join(str(r[h]) for h in headers) + "\n")

        # Headline to stdout
        cur = next(r for r in rows if r["label"] == "current_OR")
        aug = next(r for r in rows if r["label"] == "augmented_OR")
        print(f"  [{region:9s}] base={base:10.4g}  current_OR={cur['eff']*100:6.2f}%  "
              f"augmented_OR={aug['eff']*100:6.2f}%  (+{(aug['eff']-cur['eff'])*100:.2f}%)")

        if base == 0:
            continue  # no plots for an empty region

        # ---- plots: eff vs each variable ----
        for vname, (vaxis, vlabel) in VAR_SPECS.items():
            h = out[f"h_{vname}"]
            edges = h.axes[2].edges
            centers = 0.5 * (edges[:-1] + edges[1:])
            base_h = h[{"region": region, "cat": "baseline"}]
            base_vals = base_h.values()
            if weighted:
                # effective entries per bin, so the error bars are right
                var = base_h.variances()
                with np.errstate(invalid="ignore", divide="ignore"):
                    neff = np.where(var > 0, base_vals ** 2 / var, 0.0)
            else:
                neff = base_vals
            fig, ax = plt.subplots(figsize=(8, 6))
            for cat, color, ls in [("current_OR", "C0", "-"),
                                    ("augmented_OR", "C3", "-"),
                                    ("gain_new_only", "C2", "--")]:
                num = h[{"region": region, "cat": cat}].values()
                with np.errstate(invalid="ignore", divide="ignore"):
                    eff = np.where(base_vals > 0, num / base_vals, 0.0)
                    err = np.where(base_vals > 0,
                                   np.sqrt(np.clip(eff * (1 - eff), 0, None) / np.maximum(neff, 1)),
                                   0.0)
                ax.errorbar(centers, eff, yerr=err,
                            fmt="o-" if ls == "-" else "o--",
                            color=color, label=cat, capsize=2)
            ax.set_xlabel(vlabel)
            ax.set_ylabel("Trigger efficiency")
            ax.set_title(f"{sample} {year} · {region} · baseline pT>450, mSD>40")
            ax.set_ylim(0, 1.05)
            ax.grid(alpha=0.3)
            ax.legend(loc="lower right", fontsize=9)
            fig.tight_layout()
            fig.savefig(os.path.join(save_dir, f"eff_vs_{vname}.png"), dpi=110)
            plt.close(fig)
        print(f"    wrote {save_dir}/{{per_trigger_efficiency.csv, eff_vs_pt.png, eff_vs_msd.png, eff_vs_score.png}}")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    p = argparse.ArgumentParser()
    p.add_argument("--year", required=True,
                   choices=list(CURRENT_TRIGGERS_BY_YEAR.keys()))
    p.add_argument("--sample", default="both",
                   choices=["ggF", "VBF", "VH", "WH", "ZH", "ttH", "both", "all3"],
                   help="Signal sample. 'both' = ggF + VBF in one job; 'all3' = "
                        "ggF + VBF + VH. VH = hadronic-V WH + ZH, xsec-weighted.")
    p.add_argument("--quick-files", type=int, default=None,
                   help="Limit to N files/sample (round-robin across JSON keys).")
    p.add_argument("--chunksize", type=int, default=100_000)
    p.add_argument("--workers", type=int, default=2)
    p.add_argument("--out-base", default="figures_signal_eff")
    p.add_argument("--infiles-dir", default="infiles",
                   help="input-list directory; infiles_v14 = private NanoAODv14 (GloParT) for 2022-2023")
    p.add_argument("--baseline-pt-min", type=float, default=450.0,
                   help="Candidate-jet pT floor for the signal baseline "
                        "(default 450). Lower it (e.g. 300) to enable an offline "
                        "pT-threshold scan on signal MC.")
    p.add_argument("--probe-pt-min", type=float, default=None)
    p.add_argument("--probe-ht-min", type=float, default=None)
    p.add_argument("--candidates", default=None,
                   help="Comma-separated trigger names (no HLT_ prefix) to use as the "
                        "candidate-OR overlay, replacing the default from study_extra_triggers.")
    args = p.parse_args()
    global INFILES_DIR
    INFILES_DIR = args.infiles_dir

    samples = {"both": ["ggF", "VBF"], "all3": ["ggF", "VBF", "VH"]}.get(
        args.sample, [args.sample])
    current_triggers = CURRENT_TRIGGERS_BY_YEAR[args.year]
    if args.candidates:
        candidate_triggers = [t.strip() for t in args.candidates.split(",") if t.strip()]
    else:
        candidate_triggers = CANDIDATE_TRIGGERS

    print(f"=== Signal-MC trigger eff: year={args.year}, samples={samples} ===")
    print(f"  current OR: {current_triggers}")
    print(f"  candidates: {candidate_triggers}")
    print(f"  regions:    {REGIONS}")
    print(f"  variables:  pT, mSD, Xbb+Xcc score")
    print(f"  baseline:   pT > 450, mSD > 40 (no muon veto, no ref trigger)")
    if args.probe_pt_min or args.probe_ht_min:
        print(f"  extra cuts: pT > {args.probe_pt_min}, HT > {args.probe_ht_min}")

    runner = processor.Runner(
        executor=processor.FuturesExecutor(
            compression=None, workers=args.workers, recoverable=True,
        ),
        schema=NanoAODSchema,
        skipbadfiles=True,
        savemetrics=True,
        chunksize=args.chunksize,
        xrootdtimeout=300,
    )

    def make_proc(weighted=False):
        return SignalEffProcessor(
            year=args.year,
            current_triggers=current_triggers,
            candidate_triggers=candidate_triggers,
            use_jetid_correction=True,
            probe_pt_min=args.probe_pt_min,
            probe_ht_min=args.probe_ht_min,
            baseline_pt_min=args.baseline_pt_min,
            weighted=weighted,
        )

    for sample in samples:
        save_base = os.path.join(args.out_base, args.year, sample)
        if sample == "VH":
            comps = load_vh_components(args.year, args.quick_files)
            print(f"\n--- VH: " + ", ".join(f"{k} ({len(v)} files)" for k, v in comps.items()) + " ---")
            outs = {}
            for key, files in comps.items():
                try:
                    o = runner({f"{key}_{args.year}": files}, treename="Events",
                               processor_instance=make_proc(weighted=True))
                except Exception as exc:
                    print(f"  ERROR running on {key}: {exc!r}")
                    continue
                if not isinstance(o, tuple) or o[0] is None or not o[0]["sumw_all"].value:
                    print(f"  WARNING: empty output for {key}")
                    continue
                outs[key] = o[0]
            missing = set(comps) - set(outs)
            if missing:
                # a component silently missing would bias the mix; stop instead
                print(f"  ERROR: VH components failed: {sorted(missing)}; not writing VH")
                sys.exit(3)
            out0 = combine_weighted(outs)
            write_outputs(out0, args.year, sample, current_triggers,
                          candidate_triggers, save_base=save_base)
            from coffea import util as _cutil
            _cof = os.path.join(save_base, f"sigeff_{args.year}_{sample}.coffea")
            os.makedirs(os.path.dirname(_cof), exist_ok=True)
            _cutil.save(out0, _cof)
            print(f"  Saved signal-eff accumulator -> {_cof}")
            continue

        files = load_signal_fileset(args.year, sample, args.quick_files)
        print(f"\n--- {sample}: {len(files)} files ---")
        if not files:
            print("  (no files; skipping)")
            continue

        proc = make_proc()
        try:
            out = runner({f"{sample}_{args.year}": files}, treename="Events",
                         processor_instance=proc)
        except Exception as exc:
            print(f"  ERROR running on {sample}: {exc!r}")
            continue
        if not isinstance(out, tuple) or out[0] is None:
            print(f"  WARNING: empty output for {sample} (all files failed metadata?)")
            continue

        write_outputs(out[0], args.year, sample, current_triggers,
                      candidate_triggers, save_base=save_base)

        # Persist the raw accumulator so downstream tools can apply the trigger
        # SF map per-event and re-scan the pT threshold without re-running.
        from coffea import util as _cutil
        _cof = os.path.join(save_base, f"sigeff_{args.year}_{sample}.coffea")
        os.makedirs(os.path.dirname(_cof), exist_ok=True)
        _cutil.save(out[0], _cof)
        print(f"  Saved signal-eff accumulator -> {_cof}")


if __name__ == "__main__":
    main()
