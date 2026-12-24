"""Dijet tag-and-probe trigger study -- the HH4b QCD control region (AN-2023/096,
Sec. 3.1.1) adapted to this analysis' trigger OR.

HH4b selection (JetMET data, QCD MC):
  * control trigger HLT_AK8PFJet230_SoftDropMass40
  * a "tag" AK8 jet with pT > 300, |eta| < 2.5, mSD > 80, matched (dR < 0.4) to
    a FatJet trigger object of the control path
  * the other AK8 jet (probe) with pT > 160, |eta| < 2.5; tag and probe
    back-to-back, dphi > 2.5; no third AK8 jet with pT > 160
Adaptation (see the notes in the study slides):
  * HH4b measures a PER-JET efficiency by matching the probe to the probed
    path's trigger object. NanoAODv15 FatJet trigger objects carry filter bits
    only for the PNetBB filters -- none for the AK8PFJet380/425 SoftDropMass
    filters that drive our threshold region -- so per-jet matching is not
    possible for our key leg. We instead measure the EVENT-level efficiency of
    our full OR (as our SF is defined), binned offline in the leading jet.
  * either of the two jets may be the tag, so the leading jet's mSD is not
    forced above 80 GeV.
  * the trigger object is matched as TrigObj id 6 (FatJet) with pT > 230 GeV
    (no filter bit exists for the control path's SoftDropMass filter).
Stored: data events with a valid tag; MC events with or without one (for
alpha). Both with leading-jet pT >= 300. One record per event (analyse_dijet_tp.py):
  lead/sub pt, msd; candidate (highest TXbbcc of the two) pt, msd, score, xbb,
  xcc; ref (control path fired AND a matched tag exists); sig_bits (one bit per
  leg of the year's OR); weight (genWeight, 1 for data); nb / nc (candidate-jet
  B / C hadron counts, MC only, -1 for data).

Usage (coffea apptainer):
  python3 dijet_tp_study.py --year 2024 --sample data --keys JetMET0_Run2024G \
      --file-slice 0/20 --out out.coffea
"""
from __future__ import annotations
import argparse, json, os, sys, time
import awkward as ak
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
_argv, sys.argv = sys.argv, sys.argv[:1]  # scale_factor_2d has module-level argparse users
import scale_factor_2d as sf  # noqa: E402  (also installs the list_accumulator fix)
sys.argv = _argv
from coffea import processor, util  # noqa: E402
from coffea.nanoevents import NanoAODSchema  # noqa: E402
from corrections import get_lumimask  # noqa: E402

CONTROL = {"2022": "AK8PFJet230_SoftDropMass40", "2022EE": "AK8PFJet230_SoftDropMass40",
           "2023": "AK8PFJet230_SoftDropMass40", "2023BPix": "AK8PFJet230_SoftDropMass40",
           "2024": "AK8PFJet230_SoftDropMass40"}
CONTROL_OBJ_PT = 230.0
COLUMNS = ["lead_pt", "lead_msd", "sub_pt", "sub_msd", "cand_pt", "cand_msd", "score",
           "xbb", "xcc", "ref", "sig_bits", "weight", "run", "lumi", "nb", "nc"]


def legs(year):
    return [t.replace("HLT_", "") for t in sf.trigger_dict_periods[year]]


def _bits(events, names):
    out = np.zeros(len(events), dtype=np.int32)
    for i, name in enumerate(names):
        if name in events.HLT.fields:
            out |= ak.to_numpy(events.HLT[name]).astype(np.int32) << i
    return out


class DijetTPProcessor(processor.ProcessorABC):
    def __init__(self, year):
        self.year = str(year)
        self.legs = legs(self.year)

    def process(self, events):
        dataset = events.metadata["dataset"]
        is_mc = hasattr(events, "genWeight")
        out = {dataset: {c: [] for c in COLUMNS}}
        out[dataset]["_n_input"] = len(events)
        out[dataset]["_sumw"] = float(ak.sum(events.genWeight)) if is_mc else float(len(events))
        if not is_mc:
            lm = get_lumimask(self.year)
            if lm is None:
                raise RuntimeError(f"no golden JSON for {self.year}")
            events = events[np.asarray(lm(np.asarray(events.run), np.asarray(events.luminosityBlock)))]
            if len(events) == 0:
                return out

        fj = events.FatJet
        tight = sf.corrected_jetid_tight_mask(fj, jet_type="AK8", year=self.year,
                                              use_jetid_correction=True)
        # no third AK8 jet above 160 GeV: count all central jets, not only tight ones
        central = (fj.pt > 160) & (abs(fj.eta) < 2.5)
        jets = fj[central & tight]
        two = (ak.num(fj[central]) == 2) & (ak.num(jets) == 2)
        ev, jets = events[two], jets[two]
        if len(ev) == 0:
            return out
        j0, j1 = jets[:, 0], jets[:, 1]
        dphi = np.abs(((j0.phi - j1.phi + np.pi) % (2 * np.pi)) - np.pi)
        b2b = ak.to_numpy(dphi > 2.5)

        # tag candidates: pT > 300, mSD > 80, matched to a FatJet trigger object (pT > 230)
        tobj = ev.TrigObj[(ev.TrigObj.id == 6) & (ev.TrigObj.pt > CONTROL_OBJ_PT)]

        def matched(j):
            dr = j.delta_r(tobj)
            return ak.to_numpy(ak.fill_none(ak.any(dr < 0.4, axis=1), False))

        def tag_ok(j):
            return ak.to_numpy((j.pt > 300) & (j.msoftdrop > 80)) & matched(j)

        ctrl = CONTROL[self.year]
        fired = (ak.to_numpy(ev.HLT[ctrl]).astype(bool) if ctrl in ev.HLT.fields
                 else np.zeros(len(ev), bool))
        ref = fired & (tag_ok(j0) | tag_ok(j1))

        # data: only tagged events can enter an efficiency; MC keeps untagged
        # ones too (needed for alpha). Both need a leading jet above 300 GeV.
        sel = b2b & ak.to_numpy(j0.pt >= 300) & (ref if not is_mc else True)
        if not sel.any():
            return out
        score = sf.get_txbb_txcc_score(jets)
        cidx = ak.argmax(score, axis=1, keepdims=True)
        cand = ak.firsts(jets[cidx])
        cols = {
            "lead_pt": ak.to_numpy(j0.pt), "lead_msd": ak.to_numpy(j0.msoftdrop),
            "sub_pt": ak.to_numpy(j1.pt), "sub_msd": ak.to_numpy(j1.msoftdrop),
            "cand_pt": ak.to_numpy(cand.pt), "cand_msd": ak.to_numpy(cand.msoftdrop),
            "score": ak.to_numpy(sf.get_txbb_txcc_score(cand)),
            "xbb": ak.to_numpy(sf.get_xbb_score(cand)), "xcc": ak.to_numpy(sf.get_xcc_score(cand)),
            "ref": ref, "sig_bits": _bits(ev, self.legs),
            "weight": ak.to_numpy(ev.genWeight) if is_mc else np.ones(len(ev)),
            "run": ak.to_numpy(ev.run), "lumi": ak.to_numpy(ev.luminosityBlock),
        }
        # candidate-jet hadron flavour (MC; -1 for data): NanoAODv12 stores
        # FatJet_nB/nCHadrons, v15 only on the matched GenJetAK8 (unmatched -> 0)
        if is_mc:
            src = cand if "nBHadrons" in cand.fields else cand.matched_gen
            cols["nb"] = ak.to_numpy(ak.fill_none(src.nBHadrons, 0)).astype(np.int8)
            cols["nc"] = ak.to_numpy(ak.fill_none(src.nCHadrons, 0)).astype(np.int8)
        else:
            cols["nb"] = cols["nc"] = np.full(len(ev), -1, np.int8)
        for c in COLUMNS:
            v = np.asarray(cols[c])[sel]
            if v.dtype == np.float64 and c not in ("weight",):
                v = v.astype(np.float32)
            out[dataset][c] = list(v)
        return out

    def postprocess(self, acc):
        return acc


def build_fileset(year, sample, keys, file_slice, infiles_dir="infiles"):
    jsonname = {"data": "JetData", "qcd": "QCD", "ttbar": "ttbar", "wjets": "Wjets",
                "zjets": "Zjets", "singlet": "singlet", "vv": "VV"}[sample]
    with open(os.path.join(infiles_dir, year, f"{year}_{jsonname}.json")) as fh:
        data = json.load(fh)
    bad = sf.load_bad_files(year)
    files = [(k, u) for k in keys for u in sf.drop_bad_files(data.get(k, []), bad, label=k)]
    i, n = (int(x) for x in file_slice.split("/"))
    fileset = {}
    for k, u in files[i::n]:
        fileset.setdefault(k, []).append(u)
    return fileset


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", required=True)
    ap.add_argument("--sample", required=True,
                    choices=["data", "qcd", "ttbar", "wjets", "zjets", "singlet", "vv"])
    ap.add_argument("--keys", required=True)
    ap.add_argument("--file-slice", default="0/1")
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--chunksize", type=int, default=100000)
    ap.add_argument("--max-files", type=int, default=0)
    ap.add_argument("--maxchunks", type=int, default=None)
    ap.add_argument("--infiles-dir", default="infiles", help="infiles_v14 = private NanoAODv14 (GloParT), 2022-2023")
    a = ap.parse_args()
    fileset = build_fileset(a.year, a.sample, a.keys.split(","), a.file_slice, a.infiles_dir)
    if a.max_files:
        fileset = {k: v[:a.max_files] for k, v in fileset.items()}
    nfiles = sum(len(v) for v in fileset.values())
    print(f"[dijet_tp] year={a.year} sample={a.sample} slice={a.file_slice} files={nfiles}", flush=True)
    if nfiles == 0:
        util.save({}, a.out); return
    run = processor.Runner(executor=processor.FuturesExecutor(compression=None, workers=a.workers,
                                                              recoverable=True),
                           schema=NanoAODSchema, skipbadfiles=True, savemetrics=True,
                           chunksize=a.chunksize, maxchunks=a.maxchunks, xrootdtimeout=300)
    t0 = time.time()
    res = run(fileset, treename="Events", processor_instance=DijetTPProcessor(a.year))
    out, _ = res if isinstance(res, tuple) else (res, {})
    out = out or {}
    for ds, cols in out.items():
        for c in COLUMNS:
            cols[c] = np.asarray(cols.get(c, []))
    out["__meta__"] = {"year": a.year, "sample": a.sample, "keys": a.keys, "file_slice": a.file_slice,
                       "files_requested": nfiles, "legs": legs(a.year), "control": CONTROL[a.year]}
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    util.save(out, a.out)
    nsel = sum(len(c["lead_pt"]) for d, c in out.items() if d != "__meta__")
    nref = sum(int(np.sum(c["ref"])) for d, c in out.items() if d != "__meta__")
    print(f"[dijet_tp] saved {nsel} dijet events ({nref} with ref) to {a.out} ({time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()
