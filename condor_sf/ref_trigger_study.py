"""Reference-trigger and sample/era studies for the trigger SF (reviewer items 2, 6, 7).

Standalone on purpose: it imports the selection helpers from scale_factor_2d.py
but does not modify it, so it can run while production jobs use that file.

Unlike ScaleFactor2DProcessor, this processor does NOT pre-filter on the
single-muon reference trigger. For every event passing the SF baseline (candidate
AK8 pT > 450, mSD > 40, the loose FatJet preselection and at least one loose muon
with dR > 0.8 from the leading FatJet) it stores one compact record:

  * leading-FatJet pT / mSD  -- the (y, x) the SF is binned and windowed in
  * candidate-jet score, Xbb, Xcc -- for the fail / pass-bb / pass-cc split
  * pT and tight-ID flag of the leading such muon -- to tighten the muon offline
  * a bitmask of the individual reference muon triggers
  * a bitmask of the individual signal legs (the year's nominal OR, plus
    AK8PFJet380_SoftDropMass30 in 2024)
  * genWeight (1 for data)

Everything is then derived offline by analyze_ref_trigger_study.py:
  item 2: SF with offline muon pT > 25 (nominal) vs > 50 / 55, and the MC
          reference-trigger efficiency vs muon pT (plateau check)
  item 6: alpha = eff(sig) * eff(ref) / eff(sig AND ref) in MC, per leg and OR
  item 7: per-era SFs (with the golden-JSON lumimask) and ttbar vs QCD
          against an identical data side

Nominal-equivalence: requiring (ref fired) and (mu_pt > 25) reproduces exactly
the event selection of ScaleFactor2DProcessor, which is checked in the analysis.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time

import awkward as ak
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
_argv, sys.argv = sys.argv, sys.argv[:1]  # scale_factor_2d has module-level argparse users
import scale_factor_2d as sf  # noqa: E402
sys.argv = _argv

from coffea import processor, util  # noqa: E402
from coffea.nanoevents import NanoAODSchema  # noqa: E402
from corrections import get_lumimask  # noqa: E402

REF_TRIGGERS = ["Mu50", "CascadeMu100", "HighPtTkMu100", "IsoMu24"]
EXTRA_LEGS = {"2024": ["AK8PFJet380_SoftDropMass30"]}
COLUMNS = ["lead_pt", "lead_msd", "cand_pt", "cand_msd", "score", "xbb", "xcc",
           "mu_pt", "mu_tight", "ref_bits", "sig_bits", "weight", "run", "lumi", "tt_lepveto", "tt_btag",
           "cand_pt_orig"]
# --jec (2026-11-04): the analysis package (DAZSLE/hbb-run3 origin/main b93c8de, shipped as
# hbb_b93c8de.tar.gz) provides apply_jerc and the JEC era map
HBB_SRC = os.environ.get("HBB_SRC", os.path.join(os.path.dirname(os.path.abspath(__file__)), "hbb_b93c8de", "src"))


def jec_runkey(year, dataset, is_mc):
    """JEC key as in categorizer.process_shift: '<year>_mc', or '<year>_<era>' from run_map
    matched on the dataset name (our 2023 keys spell 'Run2023C-v4', the analysis 'Run2023Cv4')."""
    if is_mc:
        return f"{year}_mc"
    from hbb.jerc_eras import run_map
    name = dataset.replace("-v", "v")
    for keys, era in run_map.items():
        if any(k in name for k in keys):
            return f"{year}_{era}"
    raise RuntimeError(f"no JEC era for data dataset {dataset}")


def corrected_fatjets(events, year, dataset, is_mc):
    """AK8 jets as the analysis sees them: objects.set_ak8jets JERC fields, the v14/v15 subjet-index
    field drop, then apply_jerc (JEC; + JER in MC). pt_orig keeps the stored NanoAOD pT."""
    from hbb.corrections import apply_jerc
    fj = events.FatJet
    fj["pt_orig"] = fj.pt
    fj["pt_raw"] = (1 - fj.rawFactor) * fj.pt
    fj["mass_raw"] = (1 - fj.rawFactor) * fj.mass
    fj["event_rho"] = ak.broadcast_arrays(events.Rho.fixedGridRhoFastjetAll, fj.pt)[0]
    if is_mc:
        fj["pt_gen"] = ak.values_astype(ak.fill_none(fj.matched_gen.pt, 0), np.float32)
    keep = [f for f in fj.fields if ("nConstituents" not in f and "IdxG" not in f
                                     and "Idx1G" not in f and "Idx2G" not in f)]
    fj = ak.zip({f: fj[f] for f in keep}, with_name="FatJet", behavior=fj.behavior)
    return apply_jerc(fj, "AK8", year, jec_runkey(year, dataset, is_mc))


# --jec-pog (2026-12-22): JEC/JER evaluated directly from the POG file DAZSLE main uses (copied from
# /cvmfs/cms-griddata.cern.ch/cat/metadata/JME/<period>/latest/fatJet_jerc.json.gz). The b93c8de snapshot
# of --jec has older 2024 corrections.
POG_JERC = {"2024": ("data/fatJet_jerc_2024.json.gz", "Summer24Prompt24_V5", "Summer24Prompt24_JRV2")}


def corrected_fatjets_pog(events, year, is_mc):
    """AK8 pT = raw pT x L1L2L3Res; in MC also the hybrid JER smearing as in coffea's CorrectedJetsFactory
    (scaling with the matched gen jet, stochastic otherwise). Same jet order; pt_orig keeps the stored pT."""
    import correctionlib
    path, jec, jer = POG_JERC[year]
    cs = correctionlib.CorrectionSet.from_file(os.path.join(os.path.dirname(os.path.abspath(__file__)), path))
    fj = events.FatJet
    n = ak.num(fj.pt)
    flat = lambda x: ak.to_numpy(ak.flatten(x)).astype(np.float64)
    per_jet = lambda x: np.repeat(ak.to_numpy(x).astype(np.float64), ak.to_numpy(n))
    raw = flat(fj.pt) * (1.0 - flat(fj.rawFactor))
    X = {"JetA": flat(fj.area), "JetEta": flat(fj.eta), "JetPt": raw, "JetPhi": flat(fj.phi),
         "Rho": per_jet(events.Rho.fixedGridRhoFastjetAll), "run": per_jet(events.run)}
    c = cs.compound[f"{jec}_{'MC' if is_mc else 'DATA'}_L1L2L3Res_AK8PFPuppi"]
    pt = raw * c.evaluate(*[X[i.name] for i in c.inputs])
    if is_mc and len(pt):
        X["JetPt"] = pt
        res, scale = (cs[f"{jer}_MC_{k}_AK8PFPuppi"] for k in ("PtResolution", "ScaleFactor"))
        res, scale = (k.evaluate(*[X[i.name] for i in k.inputs]) for k in (res, scale))
        gen = flat(ak.fill_none(fj.matched_gen.pt, 0.0))
        rng = np.random.default_rng([int(events.event[0]), int(events.luminosityBlock[0]), len(events)])
        stoch = 1.0 + np.sqrt(np.maximum(scale**2 - 1.0, 0.0)) * res * rng.standard_normal(len(pt))
        pt = pt * np.maximum(np.where(gen > 0, 1.0 + (scale - 1.0) * (pt - gen) / pt, stoch), 1e-3)
    out = ak.with_field(fj, fj.pt, "pt_orig")
    return ak.with_field(out, ak.unflatten(pt.astype(np.float32), n), "pt")


def signal_legs(year):
    """Nominal OR legs (bit order = list order), then study-only legs."""
    return [t.replace("HLT_", "") for t in sf.trigger_dict_periods[year]] + EXTRA_LEGS.get(year, [])


def _bits(events, names):
    out = np.zeros(len(events), dtype=np.int32)
    for i, name in enumerate(names):
        if name in events.HLT.fields:
            out |= ak.to_numpy(events.HLT[name]).astype(np.int32) << i
    return out


class RefTrigStudyProcessor(processor.ProcessorABC):
    def __init__(self, year, apply_lumimask=True, muon_iso="iso", baseline_pt_min=450.0, jec=False):
        self.year = str(year)
        self.apply_lumimask = apply_lumimask
        self.jec = jec
        # "anti": the QCD-enriched region (non-isolated muon, isolated-muon
        # veto, reference OR without IsoMu24), as scale_factor_2d --muon-iso anti
        self.muon_iso = muon_iso
        self.baseline_pt_min = float(baseline_pt_min)
        self.legs = signal_legs(self.year)

    def process(self, events):
        dataset = events.metadata["dataset"]
        is_mc = hasattr(events, "genWeight")
        out = {dataset: {c: [] for c in COLUMNS}}
        out[dataset]["_n_input"] = len(events)

        if not is_mc and self.apply_lumimask:
            lm = get_lumimask(self.year)
            if lm is None:
                raise RuntimeError(f"no golden JSON for {self.year}; refusing to run data unmasked")
            events = events[np.asarray(lm(np.asarray(events.run),
                                          np.asarray(events.luminosityBlock)))]
            if len(events) == 0:
                return out

        if self.jec:  # every FatJet use below (baseline, candidate, leading jet) sees corrected jets
            events["FatJet"] = (corrected_fatjets_pog(events, self.year, is_mc) if self.jec == "pog"
                                else corrected_fatjets(events, self.year, dataset, is_mc))

        # Same baseline as production, minus the muon requirement (applied below
        # so its pT threshold can be varied offline) and minus the region split
        # (done offline from the stored candidate scores).
        base = sf.create_baseline_selection_mask_new(
            events, tag="Inclusive", year=self.year, txbb_region="inclusive",
            use_jetid_correction=True, require_muon=False, baseline_pt_min=self.baseline_pt_min)

        # Muon leg of the production baseline: >= 1 loose muon with dR > 0.8 from
        # the leading FatJet. Keep the pT of the leading such muon; production's
        # requirement is exactly mu_pt > 25.
        muons = events.Muon
        is_iso = muons.pfRelIso04_all < 0.25
        loose = muons[(muons.pt > 25) & (abs(muons.eta) < 2.4) & muons.looseId
                      & (is_iso if self.muon_iso == "iso" else ~is_iso)]
        lead_fj = ak.firsts(ak.pad_none(events.FatJet, 1, clip=True))
        # No FatJet at all -> production treats the muon as far; a far-away dummy
        # axis reproduces that without option-type lists.
        fj_eta = ak.fill_none(lead_fj.eta, 999.0)
        fj_phi = ak.fill_none(lead_fj.phi, 0.0)
        dphi = np.abs(((loose.phi - fj_phi + np.pi) % (2 * np.pi)) - np.pi)
        dr = np.sqrt(dphi ** 2 + (loose.eta - fj_eta) ** 2)
        far_mu = loose[dr > 0.8]
        lead_mu = ak.firsts(far_mu[ak.argmax(far_mu.pt, axis=1, keepdims=True)])
        mu_pt = ak.to_numpy(ak.fill_none(lead_mu.pt, -1.0))
        mu_tight = ak.to_numpy(ak.fill_none(lead_mu.tightId, False))

        # Candidate jet exactly as in ScaleFactor2DProcessor.process.
        fatjets = events.FatJet
        tight = sf.corrected_jetid_tight_mask(fatjets, jet_type="AK8", year=self.year,
                                              use_jetid_correction=True)
        cand = fatjets[(fatjets.pt > 200) & (abs(fatjets.eta) < 2.5) & tight][:, :2]
        cand = ak.firsts(cand[ak.argmax(sf.get_txbb_txcc_score(cand), axis=1, keepdims=True)])

        lead_pt = ak.to_numpy(ak.fill_none(ak.pad_none(events.FatJet.pt, 1, clip=True)[:, 0], np.nan))
        lead_msd = ak.to_numpy(ak.fill_none(ak.pad_none(events.FatJet.msoftdrop, 1, clip=True)[:, 0], np.nan))

        # Tight-ttbar selection (scale_factor_2d --ttbar-tight), stored as two flags so
        # nominal and tight ttbar SFs come from the same records (2026-10-23):
        #   tt_lepveto  no 2nd isolated loose muon and no loose electron, pT > 30
        #   tt_btag     a medium b-tagged AK4 jet (pT > 30, |eta| < 2.5, tight ID) with
        #               dR > 0.8 from the candidate and dR > 0.4 from the reference muon
        #               (leading isolated loose muon with pT > 55, as in the SF code)
        ref_mu = ak.firsts(muons[(muons.pt > 55) & (abs(muons.eta) < 2.4) & muons.looseId & is_iso])
        n_iso_mu = ak.to_numpy(ak.sum((muons.pt > 30) & (abs(muons.eta) < 2.4) & muons.looseId & is_iso, axis=1))
        ele = events.Electron
        n_ele = ak.to_numpy(ak.sum((ele.pt > 30) & (abs(ele.eta) < 2.5) & (ele.cutBased >= 2), axis=1))
        ak4 = events.Jet
        ak4 = ak4[(ak4.pt > 30) & (abs(ak4.eta) < 2.5)
                  & sf.corrected_jetid_tight_mask(ak4, jet_type="AK4", year=self.year, use_jetid_correction=True)]
        bfield, bwp = sf.TTBAR_TIGHT_BTAG[self.year]
        away = ((ak.fill_none(ak4.delta_r(cand), 0.0) > 0.8)
                & (ak.fill_none(ak4.delta_r(ref_mu), 9.0) > 0.4))
        tt_btag = ak.to_numpy(ak.fill_none(ak.any(away & (ak.fill_none(ak4[bfield], -1.0) >= bwp), axis=1), False))
        tt_lepveto = (n_iso_mu <= 1) & (n_ele == 0)

        sel = base & (mu_pt > 25) & np.isfinite(lead_pt) & np.isfinite(lead_msd)
        ref_bits = _bits(events, REF_TRIGGERS)
        if self.muon_iso == "anti":
            iso_mu = ak.to_numpy(ak.any((muons.pt > 25) & (abs(muons.eta) < 2.4)
                                        & muons.looseId & is_iso, axis=1))
            sel = sel & ~iso_mu
            # IsoMu24 cannot fire on a non-isolated muon by design: drop its bit
            # so ref_any() is the anti-mode reference OR
            ref_bits = ref_bits & ~np.int32(1 << REF_TRIGGERS.index("IsoMu24"))
        if not sel.any():
            return out

        cols = {
            "lead_pt": lead_pt, "lead_msd": lead_msd,
            "cand_pt": ak.to_numpy(ak.fill_none(cand.pt, -1.0)),
            "cand_msd": ak.to_numpy(ak.fill_none(cand.msoftdrop, -1.0)),
            "score": ak.to_numpy(ak.fill_none(sf.get_txbb_txcc_score(cand), -1.0)),
            "xbb": ak.to_numpy(ak.fill_none(sf.get_xbb_score(cand), -1.0)),
            "xcc": ak.to_numpy(ak.fill_none(sf.get_xcc_score(cand), -1.0)),
            "mu_pt": mu_pt, "mu_tight": mu_tight,
            "ref_bits": ref_bits,
            "sig_bits": _bits(events, self.legs),
            "weight": ak.to_numpy(events.genWeight) if is_mc else np.ones(len(events)),
            "run": ak.to_numpy(events.run), "lumi": ak.to_numpy(events.luminosityBlock),
            "tt_lepveto": tt_lepveto, "tt_btag": tt_btag,
            "cand_pt_orig": ak.to_numpy(ak.fill_none(cand.pt_orig if self.jec else cand.pt, -1.0)),
        }
        for c in COLUMNS:
            out[dataset][c] = list(np.asarray(cols[c])[sel])
        return out

    def postprocess(self, accumulator):
        return accumulator


def build_fileset(year, sample, keys, file_slice, infiles_dir="infiles"):
    """{dataset_key: [files]} for one job, bad files removed, then sliced."""
    jsonname = {"data": "MuonData", "ttbar": "ttbar", "qcd": "QCD_MuEnriched"}[sample]
    with open(os.path.join(infiles_dir, year, f"{year}_{jsonname}.json")) as fh:
        data = json.load(fh)
    bad = sf.load_bad_files(year)
    files = []  # (key, url), in a fixed order so slices are reproducible
    for k in keys:
        for u in sf.drop_bad_files(data.get(k, []), bad, label=k):
            files.append((k, u))
    i, n = (int(x) for x in file_slice.split("/"))
    mine = files[i::n]
    fileset = {}
    for k, u in mine:
        fileset.setdefault(k, []).append(u)
    return fileset


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", required=True)
    ap.add_argument("--sample", required=True, choices=["data", "ttbar", "qcd"])
    ap.add_argument("--keys", required=True, help="comma-separated infile keys")
    ap.add_argument("--file-slice", default="0/1", help="i/n: take every n-th file from i")
    ap.add_argument("--out", required=True)
    ap.add_argument("--muon-iso", choices=["iso", "anti"], default="iso")
    ap.add_argument("--baseline-pt-min", type=float, default=450.0)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--chunksize", type=int, default=100000)
    ap.add_argument("--max-files", type=int, default=0, help="debug: cap files per job")
    ap.add_argument("--infiles-dir", default="infiles",
                    help="input-list directory; infiles_v14 = private NanoAODv14 (GloParT) for 2022-2023")
    ap.add_argument("--jec", action="store_true",
                    help="apply the analysis AK8 JEC (+JER in MC) before any selection (needs HBB_SRC)")
    ap.add_argument("--jec-pog", action="store_true", help="apply the POG AK8 JEC (+JER in MC) of POG_JERC")
    args = ap.parse_args()
    if args.jec_pog:
        if args.year not in POG_JERC:
            raise SystemExit(f"no POG_JERC entry for {args.year}")
        args.jec = "pog"
    elif args.jec:
        sys.path.insert(0, HBB_SRC)

    fileset = build_fileset(args.year, args.sample, args.keys.split(","), args.file_slice, args.infiles_dir)
    if args.max_files:
        fileset = {k: v[:args.max_files] for k, v in fileset.items()}
    nfiles = sum(len(v) for v in fileset.values())
    print(f"[ref_trig_study] year={args.year} sample={args.sample} slice={args.file_slice} "
          f"files={nfiles} keys={ {k: len(v) for k, v in fileset.items()} }", flush=True)
    if nfiles == 0:
        util.save({}, args.out)
        return

    runner = processor.Runner(
        executor=processor.FuturesExecutor(compression=None, workers=args.workers,
                                           recoverable=True),
        schema=NanoAODSchema, skipbadfiles=True, savemetrics=True,
        chunksize=args.chunksize, xrootdtimeout=300,
    )
    t0 = time.time()
    # file by file with an entry check (sf.run_complete, 2026-10-05): skipbadfiles and
    # the recoverable executor otherwise drop unreadable files / failed chunks without
    # failing the job (2024 data lost ~13% that way). Exits non-zero, before saving,
    # if a file never completes.
    def make_processor():
        return RefTrigStudyProcessor(args.year, muon_iso=args.muon_iso,
                                     baseline_pt_min=args.baseline_pt_min, jec=args.jec)
    out = {}
    for ds, files in fileset.items():
        res = sf.run_complete(runner, ds, files, make_processor, "rts")
        if res:
            out.update(res)
    for ds, cols in out.items():
        # per-file counters were concatenated by the merge; sum them back
        cols["_n_input"] = int(np.sum(cols.get("_n_input", 0)))
    metrics = {"entries": sum(c["_n_input"] for c in out.values())}
    # list -> ndarray, plus bookkeeping so the analysis can see job coverage
    for ds, cols in out.items():
        for c in COLUMNS:
            cols[c] = np.asarray(cols.get(c, []))
    out["__meta__"] = {
        "year": args.year, "sample": args.sample, "keys": args.keys,
        "file_slice": args.file_slice, "files_requested": nfiles, "infiles_dir": args.infiles_dir,
        "jec": " ".join(POG_JERC[args.year]) if args.jec == "pog" else "hbb b93c8de apply_jerc" if args.jec else None,
        "legs": signal_legs(args.year), "ref_triggers": REF_TRIGGERS,
        "seconds": time.time() - t0,
        "metrics": {k: v for k, v in (metrics or {}).items() if isinstance(v, (int, float))},
    }
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    util.save(out, args.out)
    nsel = sum(len(c["lead_pt"]) for d, c in out.items() if d != "__meta__")
    print(f"[ref_trig_study] saved {nsel} selected events to {args.out} "
          f"({time.time() - t0:.0f}s)", flush=True)


if __name__ == "__main__":
    main()
