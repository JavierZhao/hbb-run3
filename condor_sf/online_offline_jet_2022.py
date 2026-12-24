"""Online/offline AK8 jet pT ratio and offline JEC factor per 2022 era (2 files each)."""
import json, numpy as np, uproot, awkward as ak
def files(path, key, n=2):
    v = json.load(open(path))[key]; idx = np.linspace(0, len(v) - 1, n).astype(int)
    return [v[i] if v[i].startswith("root://") else "root://cms-xrd-global.cern.ch/" + v[i] for i in idx]
S = [("2022C", files("infiles/2022/2022_JetData.json", "JetMET_Run2022C")),
     ("2022D", files("infiles/2022/2022_JetData.json", "JetMET_Run2022D")),
     ("2022E", files("infiles/2022EE/2022EE_JetData.json", "JetMET_Run2022E")),
     ("2022F", files("infiles/2022EE/2022EE_JetData.json", "JetMET_Run2022F")),
     ("2022G", files("infiles/2022EE/2022EE_JetData.json", "JetMET_Run2022G")),
     ("MC 2022 QCD", files("infiles/2022/2022_QCD.json", "QCD_HT1200to1500")),
     ("MC 2022EE QCD", files("infiles/2022EE/2022EE_QCD.json", "QCD_HT1200to1500"))]
br = ["FatJet_pt", "FatJet_eta", "FatJet_phi", "FatJet_rawFactor", "Jet_pt", "Jet_eta", "Jet_phi", "Jet_rawFactor",
      "TrigObj_pt", "TrigObj_eta", "TrigObj_phi", "TrigObj_id", "run"]
def match(jpt, jeta, jphi, o, oid, ptmin):
    sel = o["TrigObj_id"] == oid
    tp, te, tf = o["TrigObj_pt"][sel], o["TrigObj_eta"][sel], o["TrigObj_phi"][sel]
    j = (jpt[:, :1] > ptmin) & (abs(jeta[:, :1]) < 2.4)
    pj, ej, fj = jpt[:, :1][j], jeta[:, :1][j], jphi[:, :1][j]
    pairs = ak.cartesian([ak.zip({"p": pj, "e": ej, "f": fj}), ak.zip({"p": tp, "e": te, "f": tf})], nested=True)
    dphi = (pairs["0"].f - pairs["1"].f + np.pi) % (2 * np.pi) - np.pi
    dr = np.sqrt((pairs["0"].e - pairs["1"].e) ** 2 + dphi ** 2)
    best = ak.argmin(dr, axis=-1, keepdims=True)
    drb = ak.flatten(dr[best], axis=-1); r = ak.flatten((pairs["1"].p / pairs["0"].p)[best], axis=-1)
    x = ak.to_numpy(ak.flatten(r[ak.fill_none(drb < 0.2, False)]), allow_missing=True)
    return np.asarray(x, dtype=float)[np.isfinite(np.asarray(x, dtype=float))]
for name, fl in S:
    R8, R4, J8 = [], [], []
    for f in fl:
        try:
            o = uproot.open(f, timeout=120)["Events"].arrays(br, entry_stop=150000)
        except Exception as e:
            print(name, "FAIL", f[-50:], e); continue
        R8.append(match(o["FatJet_pt"], o["FatJet_eta"], o["FatJet_phi"], o, 6, 450))
        R4.append(match(o["Jet_pt"], o["Jet_eta"], o["Jet_phi"], o, 1, 450))
        lead = (o["FatJet_pt"][:, :1] > 450)
        J8.append(ak.to_numpy(ak.flatten(1 / (1 - o["FatJet_rawFactor"][:, :1][lead]))))
    r8, r4, j8 = (np.concatenate(x) if x else np.array([]) for x in (R8, R4, J8))
    print(f"{name:14s} AK8 online/offline median {np.nanmedian(r8):.3f} (N={len(r8)})   AK4 {np.nanmedian(r4):.3f} (N={len(r4)})   "
          f"offline AK8 JEC factor median {np.median(j8):.3f}")
