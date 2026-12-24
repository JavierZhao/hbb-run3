"""Process composition of the single-muon trigger-SF control region.

Question from the 2026-09-25 meeting: is the muon-triggered data sample the SF
is measured in mostly ttbar?  For each MC dataset this records, after the SF
measurement's exact selection (muon reference-trigger OR, baseline with
muon pT > 55 and candidate pT > 450, AN leading-jet pT/mSD window), per region
(fail / pass_bb / pass_cc):

  sumw, sumw2, n            selected yield (genWeight)
  pass_sumw                 same, jet-trigger OR fired  -> per-process efficiency
  flav:<cls>                candidate-jet hadron flavour (nB/nC hadrons of the
                            matched GenJetAK8)
  top:<cls>                 top samples only: which hadronic-top decay
                            products lie inside the candidate jet (dR < 0.8)

plus sumw_all = sum genWeight over every processed event (for xsec*lumi/sumw
normalisation, so a file subset is normalised correctly).

Two muon selections are evaluated in the same pass, stored under out[mode]:
  iso   the nominal SF control region (isolated muon, full reference OR)
  anti  the QCD-enriched test region: non-isolated muon, isolated-muon veto,
        reference OR without IsoMu24 (it has online isolation)
Data specs (no genWeight) get the golden-JSON lumimask and unit weights; the
flavour / top-matching fields are simulation-only.

Usage (coffea apptainer):
  python3 composition_cr.py --year 2024 --spec comp_specs/<name>.json --out comp_out/<name>.json
spec = {"name":..., "xsec":pb, "files":[...]}
"""
import argparse, json, os, sys
import numpy as np
import awkward as ak
from coffea import processor
from coffea.nanoevents import NanoAODSchema

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import scale_factor_2d as sf  # noqa: E402  (also installs the list_accumulator fix)

REGIONS = ("fail", "pass_bb", "pass_cc")
MODES = ("iso", "anti")
FLAV = ("bb", "b", "cc", "c", "light")
TOPC = ("t_bqq", "W_qq", "bq", "b_only", "q_only", "none")


def _blank(is_top):
    r = {"sumw": 0.0, "sumw2": 0.0, "n": 0.0, "pass_sumw": 0.0}
    r.update({f"flav:{c}": 0.0 for c in FLAV})
    if is_top:
        r.update({f"top:{c}": 0.0 for c in TOPC})
    return r


class Composition(processor.ProcessorABC):
    def __init__(self, year, is_top):
        self.year, self.is_top = str(year), is_top

    def process(self, events):
        is_mc = hasattr(events, "genWeight")
        topinfo = self.is_top and is_mc
        out = {"sumw_all": 0.0,
               **{m: {r: _blank(topinfo) for r in REGIONS} for m in MODES}}
        if is_mc:
            gw = ak.to_numpy(events.genWeight).astype(float)
        else:
            lm = sf.get_lumimask(self.year)
            if lm is None:
                raise RuntimeError(f"no golden JSON for {self.year}")
            events = events[lm(events.run, events.luminosityBlock)]
            gw = np.ones(len(events))
        out["sumw_all"] = float(gw.sum())

        def fired(ev, paths):
            m = np.zeros(len(ev), bool)
            for t in paths:
                f = t[4:] if t.startswith("HLT_") else t
                if f in ev.HLT.fields:
                    m |= ak.to_numpy(ev.HLT[f])
            return m

        refs = {"iso": sf.muon_triggers[self.year],
                "anti": [t for t in sf.muon_triggers[self.year] if "IsoMu" not in t]}
        v = sf.trig_vars_2d["pt_vs_msd"]
        for mode in MODES:
            ref = fired(events, refs[mode])
            ev, w = events[ref], gw[ref]
            if len(ev) == 0:
                continue
            base = sf.create_baseline_selection_mask_new(
                ev, tag="Inclusive", year=self.year, txbb_region="inclusive",
                baseline_pt_min=450.0, muon_pt_min=55.0, muon_iso=mode)
            msd, pt = ak.to_numpy(v["proc_x"](ev)), ak.to_numpy(v["proc_y"](ev))
            win = ((pt >= sf.PT_MIN_AN) & (pt < sf.PT_MAX_AN)
                   & (msd >= sf.MSD_MIN_AN) & (msd < sf.MSD_MAX_AN))
            sel = base & win
            if not sel.any():
                continue
            self._fill(out[mode], ev[sel], w[sel], is_mc, topinfo)
        return out

    def _fill(self, out, ev, w, is_mc, topinfo):
        # candidate jet, exactly as in create_baseline_selection_mask_new
        fj = ev.FatJet
        tight = sf.corrected_jetid_tight_mask(fj, jet_type="AK8", year=self.year)
        cand = fj[(fj.pt > 200) & (abs(fj.eta) < 2.5) & tight][:, :2]
        cand = ak.firsts(cand[ak.argmax(sf.get_txbb_txcc_score(cand), axis=1, keepdims=True)])
        score = ak.to_numpy(ak.fill_none(sf.get_txbb_txcc_score(cand), -1))
        xbb = ak.to_numpy(ak.fill_none(sf.get_xbb_score(cand), -1))
        xcc = ak.to_numpy(ak.fill_none(sf.get_xcc_score(cand), -1))
        passed = score >= sf.TXBB_WP
        reg = {"fail": ~passed, "pass_bb": passed & (xbb > xcc), "pass_cc": passed & (xcc > xbb)}

        orr = np.zeros(len(ev), bool)
        for t in sf.trigger_dict_periods[self.year]:
            f = t[4:] if t.startswith("HLT_") else t
            if f in ev.HLT.fields:
                orr |= ak.to_numpy(ev.HLT[f])

        fl = {}
        if is_mc:
            # NanoAODv12 (2022-23) stores FatJet_nB/nCHadrons; v15 (2024) dropped
            # them, so there take them from the matched GenJetAK8 (unmatched
            # jets count as light)
            if "nBHadrons" in ev.FatJet.fields:
                src = cand
            else:
                src = cand.matched_gen
            nb = ak.to_numpy(ak.fill_none(src.nBHadrons, 0))
            nc = ak.to_numpy(ak.fill_none(src.nCHadrons, 0))
            fl = {"bb": nb >= 2, "b": nb == 1, "cc": (nb == 0) & (nc >= 2),
                  "c": (nb == 0) & (nc == 1), "light": (nb == 0) & (nc == 0)}

        tc = {}
        if topinfo:
            gp = ev.GenPart
            hard = gp.hasFlags(["fromHardProcess", "isLastCopy"])
            mom = abs(gp.distinctParent.pdgId)
            bq = gp[hard & (abs(gp.pdgId) == 5) & (mom == 6)]
            wq = gp[hard & (abs(gp.pdgId) <= 5) & (mom == 24)]
            def n_in(parts):
                return ak.to_numpy(ak.fill_none(ak.sum(parts.delta_r(cand) < 0.8, axis=1), 0))
            nbq, nwq = n_in(bq), n_in(wq)
            tc = {"t_bqq": (nbq >= 1) & (nwq >= 2), "W_qq": (nbq == 0) & (nwq >= 2),
                  "bq": (nbq >= 1) & (nwq == 1), "b_only": (nbq >= 1) & (nwq == 0),
                  "q_only": (nbq == 0) & (nwq == 1), "none": (nbq == 0) & (nwq == 0)}

        for r, m in reg.items():
            o = out[r]
            o["sumw"] += float(w[m].sum()); o["sumw2"] += float((w[m] ** 2).sum())
            o["n"] += float(m.sum()); o["pass_sumw"] += float(w[m & orr].sum())
            for c, fm in fl.items():
                o[f"flav:{c}"] += float(w[m & fm].sum())
            for c, tm in tc.items():
                o[f"top:{c}"] += float(w[m & tm].sum())

    def postprocess(self, acc):
        return acc


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", default="2024")
    ap.add_argument("--spec", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--chunksize", type=int, default=100000)
    ap.add_argument("--maxchunks", type=int, default=None)
    a = ap.parse_args()
    spec = json.load(open(a.spec))
    is_top = spec["name"].startswith(("TT", "TW", "TbarW", "TBbar", "TbarB"))
    run = processor.Runner(executor=processor.IterativeExecutor(compression=None),
                           schema=NanoAODSchema, skipbadfiles=True, chunksize=a.chunksize,
                           maxchunks=a.maxchunks, xrootdtimeout=300)
    res = run({spec["name"]: spec["files"]}, treename="Events",
              processor_instance=Composition(a.year, is_top))
    res = dict(res) if res else {}
    res.update(name=spec["name"], xsec=spec.get("xsec"), nfiles=len(spec["files"]))
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    json.dump(res, open(a.out, "w"), indent=1, default=float)
    print(f"wrote {a.out}: sumw_all={res.get('sumw_all')}  "
          + "  ".join(f"{m}/{r}: n={res[m][r]['n']:.0f}"
                      for m in MODES if m in res for r in REGIONS))


if __name__ == "__main__":
    main()
