"""Per-event columns of the nominal (isolated-muon) trigger-SF control region, for a
scan of HH4b-style tightening cuts that raise the ttbar purity of the ttbar method.

Selection = the SF production's exactly (as composition_cr.py, mode 'iso'):
muon reference OR, create_baseline_selection_mask_new(baseline 450, muon pT > 55,
isolated muon), AN leading-jet pT / mSD window. Stored per selected event:

  cand_pt, cand_msd, lead_pt, lead_msd, score, xbb, xcc, txbb   candidate / leading AK8
  orr          jet-trigger OR of the year fired
  weight       genWeight (1 for data)
  mu_pt, dphi_mu_cand, dr_mu_cand   leading selected muon (iso, looseId, pT > 55, |eta| < 2.4)
  met          PuppiMET pT;  mt  transverse mass (muon, PuppiMET)
  n_ak8        central AK8 jets with pT > 160 (any ID; candidate included)
  n_mu_iso     isolated loose muons, pT > 30;  n_ele  electrons cutBased >= loose, pT > 30, |eta| < 2.5
  b1_08, b2_08 highest / 2nd-highest AK4 b-score of tight-ID jets pT > 30, |eta| < 2.5,
               dR > 0.8 from the candidate and dR > 0.4 from the muon
  b1_15        same with dR > 1.5 from the candidate (HH4b)
               b-score: PNet B (2022-23), UParT B (2024) -- the eras' recommended taggers
  nb, nc       candidate-jet B / C hadrons (MC; -1 data);  topc  top-matching class (top MC; -1 else)
plus sumw_all (sum genWeight of all processed events) per dataset.

Usage (coffea apptainer):
  python3 ttbar_purity_study.py --year 2024 --spec tp_specs/2024/<name>.json --out <name>.coffea
"""
import argparse, json, os, sys
import numpy as np
import awkward as ak

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
_argv, sys.argv = sys.argv, sys.argv[:1]
import scale_factor_2d as sf  # noqa: E402  (also installs the list_accumulator fix)
sys.argv = _argv
from coffea import processor, util  # noqa: E402
from coffea.nanoevents import NanoAODSchema  # noqa: E402

COLS = ["cand_pt", "cand_msd", "lead_pt", "lead_msd", "score", "xbb", "xcc", "txbb", "orr", "weight",
        "mu_pt", "dphi_mu_cand", "dr_mu_cand", "met", "mt", "n_ak8", "n_mu_iso", "n_ele",
        "b1_08", "b2_08", "b1_15", "nb", "nc", "topc"]
TOPC = ("t_bqq", "W_qq", "bq", "b_only", "q_only", "none")


def _np(x, fill=-1.0):
    return ak.to_numpy(ak.fill_none(x, fill)).astype(np.float32)


class TTbarPurity(processor.ProcessorABC):
    def __init__(self, year, is_top, baseline_pt_min=450.0):
        self.year, self.is_top = str(year), is_top
        self.baseline_pt_min = float(baseline_pt_min)

    def process(self, events):
        ds = events.metadata["dataset"]
        is_mc = hasattr(events, "genWeight")
        out = {ds: {c: [] for c in COLS}}
        if is_mc:
            gw = ak.to_numpy(events.genWeight).astype(float)
        else:
            lm = sf.get_lumimask(self.year)
            events = events[lm(events.run, events.luminosityBlock)]
            gw = np.ones(len(events))
        out[ds]["_sumw"] = float(gw.sum())
        if len(events) == 0:
            return out

        ref = np.zeros(len(events), bool)
        for t in sf.muon_triggers[self.year]:
            f = t[4:] if t.startswith("HLT_") else t
            if f in events.HLT.fields:
                ref |= ak.to_numpy(events.HLT[f])
        ev, w = events[ref], gw[ref]
        if len(ev) == 0:
            return out
        base = sf.create_baseline_selection_mask_new(ev, tag="Inclusive", year=self.year, txbb_region="inclusive",
                                                     baseline_pt_min=self.baseline_pt_min, muon_pt_min=55.0, muon_iso="iso")
        v = sf.trig_vars_2d["pt_vs_msd"]
        msd, pt = ak.to_numpy(v["proc_x"](ev)), ak.to_numpy(v["proc_y"](ev))
        if self.baseline_pt_min < sf.PT_MIN_AN:
            # lowered baseline (350-450 category studies): no leading-jet pT window,
            # as in the reference-trigger records; bin offline in candidate pT
            sel = base & (msd >= sf.MSD_MIN_AN) & (msd < sf.MSD_MAX_AN)
        else:
            sel = base & (pt >= sf.PT_MIN_AN) & (pt < sf.PT_MAX_AN) & (msd >= sf.MSD_MIN_AN) & (msd < sf.MSD_MAX_AN)
        if not sel.any():
            return out
        ev, w = ev[sel], w[sel]

        fj = ev.FatJet
        tight = sf.corrected_jetid_tight_mask(fj, jet_type="AK8", year=self.year)
        cand = fj[(fj.pt > 200) & (abs(fj.eta) < 2.5) & tight][:, :2]
        cand = ak.firsts(cand[ak.argmax(sf.get_txbb_txcc_score(cand), axis=1, keepdims=True)])
        lead = ak.firsts(fj)

        orr = np.zeros(len(ev), bool)
        for t in sf.trigger_dict_periods[self.year]:
            f = t[4:] if t.startswith("HLT_") else t
            if f in ev.HLT.fields:
                orr |= ak.to_numpy(ev.HLT[f])

        mus = ev.Muon
        good_mu = mus[(mus.pt > 55) & (abs(mus.eta) < 2.4) & mus.looseId & (mus.pfRelIso04_all < 0.25)]
        mu = ak.firsts(good_mu)
        n_mu_iso = ak.sum((mus.pt > 30) & (abs(mus.eta) < 2.4) & mus.looseId & (mus.pfRelIso04_all < 0.25), axis=1)
        ele = ev.Electron
        n_ele = ak.sum((ele.pt > 30) & (abs(ele.eta) < 2.5) & (ele.cutBased >= 2), axis=1)
        met = ev.PuppiMET
        dphi_mm = np.abs(((mu.phi - met.phi + np.pi) % (2 * np.pi)) - np.pi)
        mt = np.sqrt(2 * mu.pt * met.pt * (1 - np.cos(dphi_mm)))
        dphi_mc = np.abs(((mu.phi - cand.phi + np.pi) % (2 * np.pi)) - np.pi)

        jets = ev.Jet
        jt = sf.corrected_jetid_tight_mask(jets, jet_type="AK4", year=self.year)
        jets = jets[(jets.pt > 30) & (abs(jets.eta) < 2.5) & jt]
        bfield = "btagUParTAK4B" if self.year == "2024" else "btagPNetB"
        bs = ak.fill_none(jets[bfield], -1.0)
        dr_c = ak.fill_none(jets.delta_r(cand), 0.0)
        dr_m = ak.fill_none(jets.delta_r(mu), 9.0)
        b08 = ak.sort(bs[(dr_c > 0.8) & (dr_m > 0.4)], axis=1, ascending=False)
        b15 = bs[(dr_c > 1.5) & (dr_m > 0.4)]

        cols = {
            "cand_pt": _np(cand.pt), "cand_msd": _np(cand.msoftdrop), "lead_pt": _np(lead.pt),
            "lead_msd": _np(lead.msoftdrop), "score": _np(sf.get_txbb_txcc_score(cand)),
            "xbb": _np(sf.get_xbb_score(cand)), "xcc": _np(sf.get_xcc_score(cand)),
            "txbb": _np(sf.get_txbb_score(cand)), "orr": orr.astype(np.int8), "weight": w,
            "mu_pt": _np(mu.pt), "dphi_mu_cand": _np(dphi_mc), "dr_mu_cand": _np(mu.delta_r(cand)),
            "met": _np(met.pt), "mt": _np(mt),
            "n_ak8": ak.to_numpy(ak.sum((fj.pt > 160) & (abs(fj.eta) < 2.5), axis=1)).astype(np.int8),
            "n_mu_iso": ak.to_numpy(n_mu_iso).astype(np.int8), "n_ele": ak.to_numpy(n_ele).astype(np.int8),
            "b1_08": _np(ak.firsts(b08)), "b2_08": _np(ak.firsts(b08[:, 1:])), "b1_15": _np(ak.max(b15, axis=1)),
        }
        n = len(ev)
        cols["nb"] = cols["nc"] = cols["topc"] = np.full(n, -1, np.int8)
        if is_mc:
            src = cand if "nBHadrons" in ev.FatJet.fields else cand.matched_gen
            cols["nb"] = ak.to_numpy(ak.fill_none(src.nBHadrons, 0)).astype(np.int8)
            cols["nc"] = ak.to_numpy(ak.fill_none(src.nCHadrons, 0)).astype(np.int8)
            if self.is_top:
                gp = ev.GenPart
                hard = gp.hasFlags(["fromHardProcess", "isLastCopy"])
                mom = abs(gp.distinctParent.pdgId)
                bq = gp[hard & (abs(gp.pdgId) == 5) & (mom == 6)]
                wq = gp[hard & (abs(gp.pdgId) <= 5) & (mom == 24)]

                def n_in(parts):
                    return ak.to_numpy(ak.fill_none(ak.sum(parts.delta_r(cand) < 0.8, axis=1), 0))
                nbq, nwq = n_in(bq), n_in(wq)
                tc = [(nbq >= 1) & (nwq >= 2), (nbq == 0) & (nwq >= 2), (nbq >= 1) & (nwq == 1),
                      (nbq >= 1) & (nwq == 0), (nbq == 0) & (nwq == 1), (nbq == 0) & (nwq == 0)]
                cols["topc"] = np.select(tc, list(range(len(TOPC))), -1).astype(np.int8)
        for c in COLS:
            out[ds][c] = list(np.asarray(cols[c]))
        return out

    def postprocess(self, acc):
        return acc


def _merge(outs):
    """Concatenate per-file outputs: column lists joined, _sumw added."""
    res = {}
    for o in outs:
        for ds, c in o.items():
            r = res.setdefault(ds, {"_sumw": 0.0, **{k: [] for k in COLS}})
            r["_sumw"] += c.get("_sumw", 0.0)
            for k in COLS:
                r[k].append(np.asarray(c.get(k, [])))
    return {ds: {**{k: np.concatenate(v) if v else np.array([]) for k, v in c.items() if k != "_sumw"},
                 "_sumw": c["_sumw"]} for ds, c in res.items()}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", default="2024")
    ap.add_argument("--spec", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--chunksize", type=int, default=100000)
    ap.add_argument("--maxchunks", type=int, default=None)
    ap.add_argument("--baseline-pt-min", type=float, default=450.0,
                    help="candidate-pT baseline; below 450 the leading-jet pT window is dropped")
    a = ap.parse_args()
    spec = json.load(open(a.spec))
    is_top = spec["name"].startswith(("TT", "TW", "TbarW", "TBbar", "TbarB"))
    files = sf.drop_bad_files(spec["files"], sf.load_bad_files(a.year), spec["name"])
    run = processor.Runner(executor=processor.IterativeExecutor(compression=None), schema=NanoAODSchema,
                           skipbadfiles=True, savemetrics=True, chunksize=a.chunksize,
                           maxchunks=a.maxchunks, xrootdtimeout=300)
    # file by file, each retried until all its entries are processed (skipbadfiles
    # otherwise drops unreadable files silently: 2022EE Muon F lost 14% that way);
    # sf.run_complete exits non-zero if a file never completes
    if a.maxchunks is None:
        res = sf.run_complete(run, spec["name"], files, lambda: TTbarPurity(a.year, is_top, a.baseline_pt_min), "tp")
        # run_complete concatenates leaves, so the per-file _sumw became an array
        res = {ds: {**c, "_sumw": float(np.sum(c["_sumw"]))} for ds, c in (res or {}).items()}
    else:  # smoke tests
        out = run({spec["name"]: files}, treename="Events", processor_instance=TTbarPurity(a.year, is_top, a.baseline_pt_min))
        res = _merge([out[0]]) if out and out[0] else {}
    res = dict(res)
    for ds, c in res.items():
        for k in COLS:
            c[k] = np.asarray(c.get(k, []))
    res["__meta__"] = {"name": spec["name"], "xsec": spec.get("xsec"), "nfiles": len(files), "year": a.year}
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    util.save(res, a.out)
    n = sum(len(c["weight"]) for k, c in res.items() if k != "__meta__")
    print(f"wrote {a.out}: {n} selected events")


if __name__ == "__main__":
    main()
