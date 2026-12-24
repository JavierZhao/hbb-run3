"""Input lists for the 2022-2023 trigger SF on the analysis's private NanoAODv14
PFNano (GloParT), from main-hbb-run3/data/nanoindex_v14_private.json.

Keys mirror the central-NanoAODv12 lists in infiles/ (Muon0_Run2023C-v4, ...)
so scale_factor_2d.py / submit_mu55_rerun.sh / per-era bookkeeping work unchanged
with --infiles-dir infiles_v14. The v14 index merges Muon0 and Muon1 (and, for
2023BPix, the D-v1 / D-v2 processings) under one key; they are split back here
by path. 2023C-v4 Muon1 is the _v4-v2 processing (the v12 _v4-v1 one is gone).

    python3 make_v14_infiles.py [--index ...]  -> infiles_v14/<year>/<year>_{MuonData,ttbar,ggF,VBF,WH,ZH}.json
"""
import argparse, json, os, re

INDEX = "/uscms_data/d3/zzhao2/main-hbb-run3/data/nanoindex_v14_private.json"


def split(files, pattern_to_key):
    out = {}
    for f in files:
        for pat, key in pattern_to_key:
            if re.search(pat, f):
                out.setdefault(key, []).append(f)
                break
        else:
            raise ValueError(f"unmatched file {f}")
    return out


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--index", default=INDEX); ap.add_argument("--out", default="infiles_v14")
    a = ap.parse_args()
    d = json.load(open(a.index))
    muon = {
        "2022": {"Muon_Run2022C": d["2022"]["Muon"]["Muon_Run2022C"],
                 "Muon_Run2022D": d["2022"]["Muon"]["Muon_Run2022D"]},
        "2022EE": {k: d["2022EE"]["Muon"][k] for k in ("Muon_Run2022E", "Muon_Run2022F", "Muon_Run2022G")},
        "2023": {}, "2023BPix": {},
    }
    for v in ("v3", "v4"):
        muon["2023"].update(split(d["2023"]["Muon"][f"Muon_Run2023C{v}"],
                                  [(r"/Muon0/", f"Muon0_Run2023C-{v}"), (r"/Muon1/", f"Muon1_Run2023C-{v}")]))
    muon["2023BPix"] = split(d["2023BPix"]["Muon"]["Muon_Run2023D"],
                             [(r"/Muon0/Run2023D-22Sep2023_v1-", "Muon0_Run2023D-v1"),
                              (r"/Muon0/Run2023D-22Sep2023_v2-", "Muon0_Run2023D-v2"),
                              (r"/Muon1/Run2023D-22Sep2023_v1-", "Muon1_Run2023D-v1"),
                              (r"/Muon1/Run2023D-22Sep2023_v2-", "Muon1_Run2023D-v2")])
    for y, keys in muon.items():
        os.makedirs(os.path.join(a.out, y), exist_ok=True)
        json.dump(keys, open(os.path.join(a.out, y, f"{y}_MuonData.json"), "w"), indent=1)
        tt = {k: d[y]["TT"][k] for k in ("TTtoLNu2Q", "TTto2L2Nu", "TTto4Q")}
        json.dump(tt, open(os.path.join(a.out, y, f"{y}_ttbar.json"), "w"), indent=1)
        print(y, {k: len(v) for k, v in keys.items()}, "| ttbar", {k: len(v) for k, v in tt.items()})
        # signal, with the v12 key names study_signal_eff.py expects
        H = d[y]["Hbb"]
        sig = {"ggF": {"GluGlu_Hto2B": H["GluGluHto2B_PT-200_M-125"]},
               "VBF": {"VBF_Hto2B": H["VBFHto2B_M-125_dipoleRecoilOn"]},
               "WH": {k: H[f"{k}_M-125"] for k in ("WminusH_Hto2B_Wto2Q", "WplusH_Hto2B_Wto2Q",
                                                  "WminusH_Hto2B_WtoLNu", "WplusH_Hto2B_WtoLNu")},
               "ZH": {k: H[f"{k}_M-125"] for k in ("ZH_Hto2B_Zto2Q", "ggZH_Hto2B_Zto2Q", "ZH_Hto2B_Zto2L",
                                                  "ggZH_Hto2B_Zto2L", "ZH_Hto2B_Zto2Nu", "ggZH_Hto2B_Zto2Nu")}}
        for name, dd in sig.items():
            json.dump(dd, open(os.path.join(a.out, y, f"{y}_{name}.json"), "w"), indent=1)
        print("   signal", {n: {k: len(v) for k, v in dd.items()} for n, dd in sig.items()})


if __name__ == "__main__":
    main()
