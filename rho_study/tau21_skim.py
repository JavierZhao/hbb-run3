#!/usr/bin/env python3
"""
Light NanoAOD skim (2024: v15; 2022-23: private v14 PFNano) for the rho / tau21 low-pT study.

Re-implements the categorizer signal-ggf preselection (DAZSLE/hbb-run3
origin/main b93c8de) with NO rho / mass cut, and stores the candidate-jet
N-subjettiness (tau1..3) that the analysis skims do not keep:

  trigger OR | lumimask (data) | MET filters | ak4 jet-veto map
  candidate = good AK8 (tight ID, pT>200, |eta|<2.5) with max ParT XbbXcc
  300 <= pT < 1200, |eta| < 2.5 | anti-btag (UParTAK4B M 2024 / PNetB M 2022-23, first 4 AK4, dR>0.8)
  PuppiMET < 140 | 0 loose mu, 0 electrons | not VBF | nFatJet != 2

Differences w.r.t. the analysis: stored NanoAOD jet pT (no JEC/JER re-application),
raw PuppiMET, no event weights other than genWeight (xsec/sumw applied downstream).
"""
import argparse
import json

import awkward as ak
import correctionlib
import numpy as np
import pandas as pd
import uproot

POG = "/cvmfs/cms-griddata.cern.ch/cat/metadata/JME"
_MET_2223 = ["goodVertices", "globalSuperTightHalo2016Filter", "EcalDeadCellTriggerPrimitiveFilter",
             "BadPFMuonFilter", "BadPFMuonDzFilter", "hfNoisyHitsFilter", "eeBadScFilter"]
_JET_2223 = ["HLT_AK8PFJet425_SoftDropMass40", "HLT_PFJet500", "HLT_PFHT1050"]
_BB_2022 = ["HLT_AK8PFJet250_SoftDropMass40_PFAK8ParticleNetBB0p35",
            "HLT_QuadPFJet70_50_40_35_PFBTagParticleNet_2BTagSum0p65"]
_BB_2023 = ["HLT_AK8PFJet250_SoftDropMass40_PNetBB0p06", "HLT_PFHT340_QuadPFJet70_50_40_40_PNet2BTagMean0p70"]
# per-year settings, copied from the categorizer (triggers.json, metfilters.json, taggers.py, corrections.py)
YEARS = {
    "2024": dict(pog="Run3-24CDEReprocessingFGHIPrompt-Summer24-NanoAODv15", veto="Summer24Prompt24_RunBCDEFGHI_V1",
                 golden="Cert_Collisions2024_378981_386951_Golden.json", btag=("btagUParTAK4B", 0.1272),
                 bb=["HLT_AK8PFJet250_SoftDropMass40_PNetBB0p06"],
                 jet=["HLT_AK8PFJet425_SoftDropMass30", "HLT_PFJet500", "HLT_PFHT1050"],
                 met=_MET_2223 + ["ecalBadCalibFilter"]),
    "2022": dict(pog="Run3-22CDSep23-Summer22-NanoAODv12", veto="Summer22_23Sep2023_RunCD_V1",
                 golden="Cert_Collisions2022_355100_362760_Golden.json", btag=("btagPNetB", 0.245),
                 bb=_BB_2022, jet=_JET_2223, met=_MET_2223),
    "2022EE": dict(pog="Run3-22EFGSep23-Summer22EE-NanoAODv12", veto="Summer22EE_23Sep2023_RunEFG_V1",
                   golden="Cert_Collisions2022_355100_362760_Golden.json", btag=("btagPNetB", 0.2605),
                   bb=_BB_2022, jet=_JET_2223, met=_MET_2223),
    "2023": dict(pog="Run3-23CSep23-Summer23-NanoAODv12", veto="Summer23Prompt23_RunC_V1",
                 golden="Cert_Collisions2023_366442_370790_Golden.json", btag=("btagPNetB", 0.1917),
                 bb=_BB_2023, jet=_JET_2223, met=_MET_2223),
    "2023BPix": dict(pog="Run3-23DSep23-Summer23BPix-NanoAODv12", veto="Summer23BPixPrompt23_RunD_V1",
                     golden="Cert_Collisions2023_366442_370790_Golden.json", btag=("btagPNetB", 0.1919),
                     bb=_BB_2023, jet=_JET_2223, met=_MET_2223),
}
CFG = YEARS["2024"]  # set in main()

FJ = ["pt", "eta", "phi", "mass", "msoftdrop", "n2b1", "tau1", "tau2", "tau3", "rawFactor",
      "globalParT3_Xbb", "globalParT3_Xcc", "globalParT3_QCD", "globalParT3_massCorrGeneric",
      "chHEF", "neHEF", "chEmEF", "neEmEF", "muEF", "chMultiplicity", "neMultiplicity"]
AK4 = ["pt", "eta", "phi", "mass", "btagUParTAK4B", "btagPNetB",
       "chHEF", "neHEF", "chEmEF", "neEmEF", "muEF", "chMultiplicity", "neMultiplicity"]
MU = ["pt", "eta", "looseId", "pfRelIso04_all", "dxy", "dz"]
EL = ["pt", "eta", "pfRelIso03_all", "mvaNoIso_WP90", "dxy", "dz"]

jetid = vetomap = None  # set in main()


def jet_id(j, name):
    flat, n = ak.flatten(j), ak.num(j)
    clip = lambda x, lo, hi: np.clip(ak.to_numpy(x), lo, hi)  # noqa: E731
    chm, nem = clip(flat.chMultiplicity, 0, 100), clip(flat.neMultiplicity, 0, 100)
    v = jetid[name].evaluate(clip(flat.eta, -4.7, 4.7), clip(flat.chHEF, 0, 1), clip(flat.neHEF, 0, 1),
                             clip(flat.chEmEF, 0, 1), clip(flat.neEmEF, 0, 1), clip(flat.muEF, 0, 1),
                             chm, nem, chm + nem)
    return ak.unflatten(v.astype(bool), n)


def lumimask(run, lumi):
    with open(CFG["golden"]) as f:
        golden = json.load(f)
    ok = np.zeros(len(run), bool)
    for r in np.unique(run):
        sel = run == r
        rng = golden.get(str(r), [])
        if rng:
            ls = lumi[sel]
            ok[sel] = np.any([(ls >= a) & (ls <= b) for a, b in rng], axis=0)
    return ok


def dphi(a, b):
    return (a - b + np.pi) % (2 * np.pi) - np.pi


def process(path, is_data):
    t = uproot.open(path, timeout=300)["Events"]
    keys = set(t.keys())
    hlt = [b for b in CFG["bb"] + CFG["jet"] if b in keys]
    hlt_jet = [b for b in CFG["jet"] if b in keys]
    ak4 = [b for b in AK4 if f"Jet_{b}" in keys]
    branches = (["run", "luminosityBlock", "PuppiMET_pt"] + hlt + [f"Flag_{f}" for f in CFG["met"]]
                + [f"FatJet_{b}" for b in FJ] + [f"Jet_{b}" for b in ak4]
                + [f"Muon_{b}" for b in MU] + [f"Electron_{b}" for b in EL]
                + ([] if is_data else ["genWeight"]))
    branches = [b for b in branches if b in keys]
    sumw = 0.0
    out = []
    for ev in t.iterate(branches, step_size="400 MB", library="ak"):
        if not is_data:
            sumw += float(ak.sum(ev.genWeight))
        mask = np.zeros(len(ev), bool)
        for h in hlt:
            mask |= ak.to_numpy(ev[h])
        for f in CFG["met"]:
            if f"Flag_{f}" in ev.fields:
                mask &= ak.to_numpy(ev[f"Flag_{f}"])
        if is_data:
            mask &= lumimask(ak.to_numpy(ev.run), ak.to_numpy(ev.luminosityBlock))
        ev = ev[mask]
        if len(ev) == 0:
            continue

        fj = ak.zip({b: ev[f"FatJet_{b}"] for b in FJ})
        fj = fj[jet_id(fj, "AK8PUPPI_Tight") & (fj.pt > 200) & (abs(fj.eta) < 2.5)]
        fj = ak.with_field(fj, (fj.globalParT3_Xbb + fj.globalParT3_Xcc)
                           / (fj.globalParT3_Xbb + fj.globalParT3_Xcc + fj.globalParT3_QCD), "xbbxcc")
        cand = ak.firsts(fj[ak.argmax(fj.xbbxcc, axis=1, keepdims=True)])
        nfj = ak.num(fj)

        j = ak.zip({b: ev[f"Jet_{b}"] for b in ak4})
        tight, tlv = jet_id(j, "AK4PUPPI_Tight"), jet_id(j, "AK4PUPPI_TightLeptonVeto")
        j = ak.with_field(j, tlv, "tlv")
        good = j[(j.pt > 30) & tight & tlv & (abs(j.eta) < 5.0)
                 & ~((j.pt <= 50) & (abs(j.eta) > 2.5) & (abs(j.eta) < 3.0))]
        gf, gn = ak.flatten(good), ak.num(good)
        veto = vetomap.evaluate("jetvetomap", np.clip(ak.to_numpy(gf.eta), -4.7, 4.7),
                                np.clip(ak.to_numpy(gf.phi), -3.1415, 3.1415)) > 0
        jetveto = ~ak.any((good.pt > 15) & good.tlv & ak.unflatten(veto, gn), axis=1)

        j4 = good[:, :4]
        dr = np.sqrt((j4.eta - cand.eta) ** 2 + dphi(j4.phi, cand.phi) ** 2)
        away = j4[dr > 0.8]
        btagger, btag_m = CFG["btag"]
        antib = ak.fill_none(ak.max(away[btagger], axis=1), -1) < btag_m
        j1, j2 = ak.firsts(away[:, 0:1]), ak.firsts(away[:, 1:2])
        e = lambda x: np.sqrt((x.pt * np.cosh(x.eta)) ** 2 + x.mass ** 2)  # noqa: E731
        px = j1.pt * np.cos(j1.phi) + j2.pt * np.cos(j2.phi)
        py = j1.pt * np.sin(j1.phi) + j2.pt * np.sin(j2.phi)
        pz = j1.pt * np.sinh(j1.eta) + j2.pt * np.sinh(j2.eta)
        mjj = ak.fill_none(np.sqrt(np.maximum((e(j1) + e(j2)) ** 2 - px**2 - py**2 - pz**2, 0)), -1)
        deta = ak.fill_none(abs(j1.eta - j2.eta), -1)
        notvbf = ~((deta > 3.5) & (mjj > 1000))

        mu = ak.zip({b: ev[f"Muon_{b}"] for b in MU})
        nmu = ak.sum((mu.pt > 10) & (abs(mu.eta) < 2.4) & mu.looseId & (mu.pfRelIso04_all < 0.15)
                     & (((abs(mu.eta) < 1.479) & (abs(mu.dz) < 0.1) & (abs(mu.dxy) < 0.05))
                        | ((abs(mu.eta) >= 1.479) & (abs(mu.dz) < 0.2) & (abs(mu.dxy) < 0.1))), axis=1)
        el = ak.zip({b: ev[f"Electron_{b}"] for b in EL})
        nel = ak.sum((el.pt > 10) & (abs(el.eta) < 2.5) & (el.pfRelIso03_all < 0.15) & el.mvaNoIso_WP90
                     & (((abs(el.eta) < 1.479) & (abs(el.dz) < 0.1) & (abs(el.dxy) < 0.05))
                        | ((abs(el.eta) >= 1.479) & (abs(el.dz) < 0.2) & (abs(el.dxy) < 0.1))), axis=1)

        sel = (ak.fill_none((cand.pt >= 300) & (cand.pt < 1200), False) & jetveto & antib
               & (ev.PuppiMET_pt < 140) & (nmu == 0) & (nel == 0) & notvbf & (nfj != 2))
        sel = ak.to_numpy(sel)
        c = cand[sel]
        trig_jet = np.zeros(int(sel.sum()), bool)
        for h in hlt_jet:
            trig_jet |= ak.to_numpy(ev[h][sel])
        parT_mass = c.globalParT3_massCorrGeneric * (1 - c.rawFactor) * c.mass
        df = pd.DataFrame({
            "pt": ak.to_numpy(c.pt), "eta": ak.to_numpy(c.eta), "msd": ak.to_numpy(c.msoftdrop),
            "mParT": ak.to_numpy(parT_mass), "n2b1": ak.to_numpy(c.n2b1),
            "tau1": ak.to_numpy(c.tau1), "tau2": ak.to_numpy(c.tau2), "tau3": ak.to_numpy(c.tau3),
            "xbbxcc": ak.to_numpy(c.xbbxcc),
            "genWeight": np.ones(int(sel.sum())) if is_data else ak.to_numpy(ev.genWeight[sel]),
        }).astype("float32")
        df["trig_jet"] = trig_jet  # a jet/HT path fired (False: only an online-b-tag path)
        out.append(df)
    df = pd.concat(out) if out else pd.DataFrame()
    return df, sumw


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--files", required=True, help="json list of input files")
    ap.add_argument("--data", action="store_true")
    ap.add_argument("--out", required=True)
    ap.add_argument("--year", default="2024", choices=list(YEARS))
    args = ap.parse_args()
    global CFG, jetid, vetomap  # noqa: PLW0603
    CFG = YEARS[args.year]
    jetid = correctionlib.CorrectionSet.from_file(f"{POG}/{CFG['pog']}/latest/jetid.json.gz")
    vetomap = correctionlib.CorrectionSet.from_file(f"{POG}/{CFG['pog']}/latest/jetvetomaps.json.gz")[CFG["veto"]]
    with open(args.files) as f:
        files = json.load(f)
    dfs, sumw, nbad = [], 0.0, 0
    for p in files:
        try:
            df, sw = process(p, args.data)
        except Exception as e:  # noqa: BLE001
            print(f"FAILED {p}: {e!r}")
            nbad += 1
            continue
        dfs.append(df)
        sumw += sw
        print(f"{p}: {len(df)} selected")
    if nbad == len(files):
        raise SystemExit(1)
    df = pd.concat(dfs) if dfs else pd.DataFrame()
    df.attrs = {}
    df.to_parquet(args.out, index=False)
    with open(args.out.replace(".parquet", "_meta.json"), "w") as f:
        json.dump({"sumw": sumw, "nfiles": len(files), "nbad": nbad}, f)


if __name__ == "__main__":
    main()
