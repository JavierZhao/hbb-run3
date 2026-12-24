"""Process composition of the two single-muon SF control regions (iso / anti-iso)
in TXbb categories, for the TXbb-binned SF-method comparison.

Same selection and bookkeeping as composition_cr.py (it is imported and only the
categorisation is extended), with the regions
  fail / pass_bb / pass_cc                 (TXbbcc 0.82; cross-check vs comp2/comp3)
  txbb_lt04 / txbb_04to06 / txbb_ge06      (TXbb = Xbb / (Xbb + QCD) of the candidate)
and per region additionally
  flavpass:<cls>   jet-trigger-OR-passing sumw per candidate-jet flavour class
so the MC efficiency of b-like vs light probe jets can be compared.

Usage (coffea apptainer):
  python3 composition_txbb.py --year 2024 --spec comp4_specs/2024/<name>.json --out <name>.json
"""
import os, sys
import numpy as np
import awkward as ak

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import composition_cr as CC  # noqa: E402
import scale_factor_2d as sf  # noqa: E402

CC.REGIONS = ("fail", "pass_bb", "pass_cc", "txbb_lt04", "txbb_04to06", "txbb_ge06")
_blank0 = CC._blank


def _blank(is_top):
    r = _blank0(is_top)
    r.update({f"flavpass:{c}": 0.0 for c in CC.FLAV})
    return r


CC._blank = _blank


class CompositionTXbb(CC.Composition):
    def _fill(self, out, ev, w, is_mc, topinfo):
        fj = ev.FatJet
        tight = sf.corrected_jetid_tight_mask(fj, jet_type="AK8", year=self.year)
        cand = fj[(fj.pt > 200) & (abs(fj.eta) < 2.5) & tight][:, :2]
        cand = ak.firsts(cand[ak.argmax(sf.get_txbb_txcc_score(cand), axis=1, keepdims=True)])
        score = ak.to_numpy(ak.fill_none(sf.get_txbb_txcc_score(cand), -1))
        xbb = ak.to_numpy(ak.fill_none(sf.get_xbb_score(cand), -1))
        xcc = ak.to_numpy(ak.fill_none(sf.get_xcc_score(cand), -1))
        txbb = ak.to_numpy(ak.fill_none(sf.get_txbb_score(cand), -1))
        passed = score >= sf.TXBB_WP
        reg = {"fail": ~passed, "pass_bb": passed & (xbb > xcc), "pass_cc": passed & (xcc > xbb),
               "txbb_lt04": (txbb >= 0) & (txbb < 0.4), "txbb_04to06": (txbb >= 0.4) & (txbb < 0.6),
               "txbb_ge06": txbb >= 0.6}

        orr = np.zeros(len(ev), bool)
        for t in sf.trigger_dict_periods[self.year]:
            f = t[4:] if t.startswith("HLT_") else t
            if f in ev.HLT.fields:
                orr |= ak.to_numpy(ev.HLT[f])

        fl = {}
        if is_mc:
            src = cand if "nBHadrons" in ev.FatJet.fields else cand.matched_gen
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
                o[f"flavpass:{c}"] += float(w[m & fm & orr].sum())
            for c, tm in tc.items():
                o[f"top:{c}"] += float(w[m & tm].sum())


CC.Composition = CompositionTXbb

if __name__ == "__main__":
    CC.main()
