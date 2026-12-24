"""v14 (private PFNano, GloParT) inputs for the 2022-2023 composition and dijet runs.

  infiles_v14/<Y>/<Y>_{JetData,QCD,Wjets,Zjets,singlet,VV}.json
      with the central-v12 key names dijet_tp_study.py / analyze_dijet_tp.py use
      (QCD_HT1000to1200, Wto2Q_HT800toInf, TWminus_semilep, JetMET0_Run2023C-v4, ...);
      same generator samples as v12, so the v12 cross-section keys apply.
  comp5_specs/<Y>/<name>_jNN.json + comp5_specs/jobs.txt
      composition_cr.py specs (both muon selections), cross sections from
      main-hbb-run3/src/hbb/xsecs.py (the analysis's), QCD from the HT-binned
      samples (no QCD mu-enriched exists in v14), data = 20% of the SF data keys.
  dijet_tp_jobs_v14.txt   job list for dijet_tp_study.py --infiles-dir infiles_v14
      (MC: all files; data: every 5th slice = 20%).

    python3 make_v14_comp_dijet.py
"""
import importlib.util, json, math, os, random, re

INDEX = "/uscms_data/d3/zzhao2/main-hbb-run3/data/nanoindex_v14_private.json"
spec = importlib.util.spec_from_file_location("xs", "/uscms_data/d3/zzhao2/main-hbb-run3/src/hbb/xsecs.py")
XSM = importlib.util.module_from_spec(spec); spec.loader.exec_module(XSM)
XS = dict(XSM.xsecs)
# no 2022-23 value for the 4-jet bin in the analysis table: borrow the 2024 Bin-4J one (approximation)
XS.setdefault("WtoLNu-4Jets_4J", XS["WtoLNu-4Jets_Bin-4J"])
YEARS = ["2022", "2022EE", "2023", "2023BPix"]


def split(files, rules):
    out = {}
    for f in files:
        for pat, key in rules:
            if re.search(pat, f):
                out.setdefault(key, []).append(f); break
        else:
            raise ValueError(f"unmatched {f}")
    return out


def jetdata(d, y):
    J = d[y]["JetMET"]
    if y == "2022":
        return {"JetHT_Run2022C": J["JetMET_Run2022C_single"], "JetMET_Run2022C": J["JetMET_Run2022C"],
                "JetMET_Run2022D": J["JetMET_Run2022D"]}
    if y == "2022EE":
        return {k: J[k] for k in ("JetMET_Run2022E", "JetMET_Run2022F", "JetMET_Run2022G")}
    if y == "2023":
        out = {}
        for v in ("v1", "v2", "v3", "v4"):
            out.update(split(J[f"JetMET_Run2023C{v}"], [(r"/JetMET0/", f"JetMET0_Run2023C-{v}"), (r"/JetMET1/", f"JetMET1_Run2023C-{v}")]))
        return out
    return split(J["JetMET_Run2023D"], [(rf"/JetMET{s}/Run2023D-22Sep2023_{v}-", f"JetMET{s}_Run2023D-{v}")
                                        for s in "01" for v in ("v1", "v2")])


def mc_lists(d, y):
    Q = d[y]["QCD"]; H = d[y]["VJets_had_LO"]; S = d[y]["SingleTop"]; V = d[y]["Diboson"]
    qcd = {re.sub(r"QCD_HT-(\d+)to(\d+)", r"QCD_HT\1to\2", k).replace("QCD_HT-2000", "QCD_HT2000toInf"): v
           for k, v in Q.items() if int(re.search(r"HT-(\d+)", k).group(1)) >= 400}
    w = {re.sub(r"Wto2Q-3Jets_HT-(\d+)to(\d+)", r"Wto2Q_HT\1to\2", k).replace("Wto2Q-3Jets_HT-800", "Wto2Q_HT800toInf"): v
         for k, v in H.items() if k.startswith("Wto2Q")}
    z = {re.sub(r"Zto2Q-4Jets_HT-(\d+)to(\d+)", r"Zto2Q_HT\1to\2", k).replace("Zto2Q-4Jets_HT-800", "Zto2Q_HT800toInf"): v
         for k, v in H.items() if k.startswith("Zto2Q")}
    st = {"TWminus_fullhad": S["TWminusto4Q"], "TWminus_semilep": S["TWminustoLNu2Q"],
          "TbarWplus_fullhad": S["TbarWplusto4Q"], "TbarWplus_semilep": S["TbarWplustoLNu2Q"],
          "TBbar_tchannel": S["TBbarQ_t-channel_4FS"], "TbarB_tchannel": S["TbarBQ_t-channel_4FS"]}
    vv = {k: V[k] for k in ("WW", "WZ", "ZZ") if k in V}
    return {"QCD": qcd, "Wjets": w, "Zjets": z, "singlet": st, "VV": vv}


# composition spec name -> (v14 index group, v14 key, xsec key)
COMP_MC = [("TTtoLNu2Q", "TT", "TTtoLNu2Q"), ("TTto2L2Nu", "TT", "TTto2L2Nu"), ("TTto4Q", "TT", "TTto4Q"),
           ("TWminus_fullhad", "SingleTop", "TWminusto4Q"), ("TWminus_semilep", "SingleTop", "TWminustoLNu2Q"),
           ("TbarWplus_fullhad", "SingleTop", "TbarWplusto4Q"), ("TbarWplus_semilep", "SingleTop", "TbarWplustoLNu2Q"),
           ("TBbar_tchannel", "SingleTop", "TBbarQ_t-channel_4FS"), ("TbarB_tchannel", "SingleTop", "TbarBQ_t-channel_4FS"),
           ("WW", "Diboson", "WW"), ("WZ", "Diboson", "WZ"), ("ZZ", "Diboson", "ZZ"),
           ("WtoLNu_4J_1J", "VJets_lep_LO", "WtoLNu-4Jets_1J"), ("WtoLNu_4J_2J", "VJets_lep_LO", "WtoLNu-4Jets_2J"),
           ("WtoLNu_4J_3J", "VJets_lep_LO", "WtoLNu-4Jets_3J"), ("WtoLNu_4J_4J", "VJets_lep_LO", "WtoLNu-4Jets_4J"),
           ("DYto2L_1J", "VJets_lep_NLO", "DYto2L-2Jets_MLL-50_1J"), ("DYto2L_2J", "VJets_lep_NLO", "DYto2L-2Jets_MLL-50_2J")]
COMP_QCD = ["QCD_HT-400to600", "QCD_HT-600to800", "QCD_HT-800to1000", "QCD_HT-1000to1200",
            "QCD_HT-1200to1500", "QCD_HT-1500to2000", "QCD_HT-2000"]
SF_DATA_KEYS = {"2022": ["Muon_Run2022C", "Muon_Run2022D"], "2022EE": ["Muon_Run2022E", "Muon_Run2022F", "Muon_Run2022G"],
                "2023": ["Muon0_Run2023C-v3", "Muon0_Run2023C-v4", "Muon1_Run2023C-v3", "Muon1_Run2023C-v4"],
                "2023BPix": ["Muon0_Run2023D-v1", "Muon0_Run2023D-v2", "Muon1_Run2023D-v1", "Muon1_Run2023D-v2"]}
FILES_PER_JOB = 60


def main():
    d = json.load(open(INDEX))
    comp_jobs, dij_jobs = [], []
    for y in YEARS:
        od = f"infiles_v14/{y}"; os.makedirs(od, exist_ok=True)
        lists = {"JetData": jetdata(d, y), **mc_lists(d, y)}
        for name, dd in lists.items():
            json.dump(dd, open(f"{od}/{y}_{name}.json", "w"), indent=1)
        print(y, {n: sum(len(v) for v in dd.values()) for n, dd in lists.items()})
        # dijet job list: MC all files (~60 per job), data every 5th of ~60-file slices
        for sample, js in (("qcd", "QCD"), ("ttbar", "ttbar"), ("wjets", "Wjets"), ("zjets", "Zjets"), ("singlet", "singlet"), ("vv", "VV")):
            dd = json.load(open(f"{od}/{y}_{js}.json"))
            for k, v in dd.items():
                if sample == "ttbar" and k not in ("TTtoLNu2Q", "TTto2L2Nu", "TTto4Q"):
                    continue
                n = max(1, math.ceil(len(v) / FILES_PER_JOB))
                dij_jobs += [f"{y}, {sample}, {k}, {i}/{n}, {k}_{i}" for i in range(n)]
        for k, v in lists["JetData"].items():
            n = max(1, math.ceil(len(v) / FILES_PER_JOB))
            dij_jobs += [f"{y}, data, {k}, {i}/{n}, {k}_{i}" for i in range(0, n, 5)]
        # composition specs
        cd = f"comp5_specs/{y}"; os.makedirs(cd, exist_ok=True)
        rng = random.Random(f"7-{y}")
        def write(name, xs, files, per):
            for j in range(0, len(files), per):
                tag = f"{name}_j{j // per:02d}"
                json.dump({"name": name, "xsec": xs, "files": files[j:j + per]}, open(f"{cd}/{tag}.json", "w"), indent=1)
                comp_jobs.append(f"{y}, {tag}")
        for name, grp, key in COMP_MC:
            files = d[y].get(grp, {}).get(key, [])
            if files:
                write(name, XS[key], files, FILES_PER_JOB)
        for key in COMP_QCD:
            files = d[y]["QCD"].get(key, [])
            if files:
                write(key.replace("QCD_HT-", "QCD_HT_"), XS[key], files, FILES_PER_JOB)
        mu = json.load(open(f"infiles_v14/{y}/{y}_MuonData.json"))
        for k in SF_DATA_KEYS[y]:
            fl = sorted(mu[k]); rng.shuffle(fl)
            write(f"data_{k}", None, fl[:max(1, round(0.2 * len(fl)))], FILES_PER_JOB)
    open("comp5_specs/jobs.txt", "w").write("\n".join(comp_jobs) + "\n")
    open("dijet_tp_jobs_v14.txt", "w").write("\n".join(dij_jobs) + "\n")
    print(f"composition jobs {len(comp_jobs)}, dijet jobs {len(dij_jobs)}")


if __name__ == "__main__":
    main()
