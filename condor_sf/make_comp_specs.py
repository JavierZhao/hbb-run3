"""Build composition_cr.py job specs for 2022 / 2022EE / 2023 / 2023BPix.

Mirrors the 2024 comp2_specs run (same sample set, same xsecs, same number of
files per sample, ~20% random subset of the Muon data with seed 7), so the five
years can be summarised the same way.

MC file lists come from DAS (exact nominal dataset names, ext samples merged);
QCD muon-enriched comes from infiles/<Y>/<Y>_QCD_MuEnriched.json, data from
infiles/<Y>/<Y>_MuonData.json. Differences from 2024, forced by what exists in
the 2022-23 campaigns:
  - DY: DYto2L-2Jets_MLL-50_{1J,2J} (all lepton flavours, xsec = 3x the 2024
    DYto2Mu value), named DYto2L_{1J,2J}
  - t-channel single top: TBbarQ / TbarBQ _t-channel_4FS (2024 used TbarBQto2Q
    for both names)

Output: comp3_specs/<Y>/<tag>.json and comp3_specs/jobs.txt ("<year>, <tag>").

Usage:  python3 make_comp_specs.py --years 2022,2022EE,2023,2023BPix
"""
import argparse, json, os, random, subprocess

DAS = "/cvmfs/cms.cern.ch/common/dasgoclient"
REDIR = "root://cmsxrootd.fnal.gov/"
CAMPAIGN = {"2022": "Run3Summer22NanoAODv12", "2022EE": "Run3Summer22EENanoAODv12",
            "2023": "Run3Summer23NanoAODv12", "2023BPix": "Run3Summer23BPixNanoAODv12"}
PW = "_TuneCP5_13p6TeV_powheg-pythia8"
NLO = "_TuneCP5_13p6TeV_amcatnloFXFX-pythia8"
# name, DAS primary dataset, xsec [pb], number of files (as in the 2024 run)
MC = [
    ("TTtoLNu2Q", "TTtoLNu2Q" + PW, 410.2834392000001, 120),
    ("TTto2L2Nu", "TTto2L2Nu" + PW, 102.41708040000002, 60),
    ("TTto4Q", "TTto4Q" + PW, 410.8994804, 40),
    ("TWminus_fullhad", "TWminusto4Q" + PW, 19.816703400000005, 20),
    ("TWminus_fulllep", "TWminusto2L2Nu" + PW, 4.741853400000001, 20),
    ("TWminus_semilep", "TWminustoLNu2Q" + PW, 24.558556800000005, 20),
    ("TbarWplus_fullhad", "TbarWplusto4Q" + PW, 19.816703400000005, 20),
    ("TbarWplus_fulllep", "TbarWplusto2L2Nu" + PW, 4.741853400000001, 20),
    ("TbarWplus_semilep", "TbarWplustoLNu2Q" + PW, 24.558556800000005, 20),
    ("TBbar_tchannel", "TBbarQ_t-channel_4FS_TuneCP5_13p6TeV_powheg-madspin-pythia8", 145.0, 20),
    ("TbarB_tchannel", "TbarBQ_t-channel_4FS_TuneCP5_13p6TeV_powheg-madspin-pythia8", 87.2, 20),
    ("WW", "WW_TuneCP5_13p6TeV_pythia8", 116.8, 20),
    ("WZ", "WZ_TuneCP5_13p6TeV_pythia8", 54.3, 20),
    ("ZZ", "ZZ_TuneCP5_13p6TeV_pythia8", 16.7, 20),
    ("WtoLNu_1J-PTLNu-100to200", "WtoLNu-2Jets_PTLNu-100to200_1J" + NLO, 342.3, 60),
    ("WtoLNu_1J-PTLNu-200to400", "WtoLNu-2Jets_PTLNu-200to400_1J" + NLO, 21.84, 60),
    ("WtoLNu_1J-PTLNu-400to600", "WtoLNu-2Jets_PTLNu-400to600_1J" + NLO, 0.6845, 60),
    ("WtoLNu_1J-PTLNu-600", "WtoLNu-2Jets_PTLNu-600_1J" + NLO, 0.07753, 60),
    ("WtoLNu_2J-PTLNu-100to200", "WtoLNu-2Jets_PTLNu-100to200_2J" + NLO, 411.1, 60),
    ("WtoLNu_2J-PTLNu-200to400", "WtoLNu-2Jets_PTLNu-200to400_2J" + NLO, 53.59, 60),
    ("WtoLNu_2J-PTLNu-400to600", "WtoLNu-2Jets_PTLNu-400to600_2J" + NLO, 3.099, 60),
    ("WtoLNu_2J-PTLNu-600", "WtoLNu-2Jets_PTLNu-600_2J" + NLO, 0.5259, 60),
    ("DYto2L_1J", "DYto2L-2Jets_MLL-50_1J" + NLO, 3 * 339.0, 40),
    ("DYto2L_2J", "DYto2L-2Jets_MLL-50_2J" + NLO, 3 * 128.5, 40),
]
QCD = {"QCD_MuEnriched_PT_120to170": (22980.0, 40), "QCD_MuEnriched_PT_170to300": (7763.0, 60),
       "QCD_MuEnriched_PT_300to470": (699.1, 60), "QCD_MuEnriched_PT_470to600": (68.24, 60),
       "QCD_MuEnriched_PT_600to800": (21.37, 60), "QCD_MuEnriched_PT_800to1000": (3.913, 60),
       "QCD_MuEnriched_PT_1000": (1.323, 60)}
# data keys used by the SF production (scale_factor_2d.main: muon_keys_by_period);
# the subset must match it, since its lumi fraction is taken from that production
DATA_KEYS = {"2022": ["Muon_Run2022C", "Muon_Run2022D"],
             "2022EE": ["Muon_Run2022E", "Muon_Run2022F", "Muon_Run2022G"],
             "2023": ["Muon0_Run2023C-v3", "Muon0_Run2023C-v4", "Muon1_Run2023C-v3", "Muon1_Run2023C-v4"],
             "2023BPix": ["Muon0_Run2023D-v1", "Muon0_Run2023D-v2", "Muon1_Run2023D-v1", "Muon1_Run2023D-v2"]}
FILES_PER_JOB, DATA_FILES_PER_JOB, DATA_FRAC, SEED = 20, 15, 0.20, 7


def das(q):
    r = subprocess.run([DAS, f"-query={q}"], capture_output=True, text=True, timeout=600)
    return [l.strip() for l in r.stdout.splitlines() if l.strip()]


def das_files(primary, campaign):
    dsets = [d for d in das(f"dataset dataset=/{primary}/{campaign}*/NANOAODSIM")
             if d.split("/")[1] == primary]
    files = [REDIR + f for d in dsets for f in das(f"file dataset={d}")]
    return dsets, files


def redir(f):
    return f if f.startswith("root://") else REDIR + f


def write_jobs(out_dir, name, xsec, files, per_job, jobs, year):
    for j in range(0, len(files), per_job):
        tag = f"{name}_j{j // per_job:02d}"
        json.dump({"name": name, "xsec": xsec, "files": files[j:j + per_job]},
                  open(os.path.join(out_dir, tag + ".json"), "w"), indent=1)
        jobs.append(f"{year}, {tag}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--years", default="2022,2022EE,2023,2023BPix")
    ap.add_argument("--out", default="comp3_specs")
    a = ap.parse_args()
    jobs, report = [], []
    for y in a.years.split(","):
        od = os.path.join(a.out, y); os.makedirs(od, exist_ok=True)
        rng = random.Random(f"{SEED}-{y}")
        for name, prim, xs, nf in MC:
            dsets, files = das_files(prim, CAMPAIGN[y])
            if not files:
                report.append(f"{y} {name}: NOT FOUND ({prim})"); continue
            files = sorted(files); rng.shuffle(files); files = files[:nf]
            write_jobs(od, name, xs, files, FILES_PER_JOB, jobs, y)
            report.append(f"{y} {name}: {len(files)} files from {len(dsets)} dataset(s)")
        qj = json.load(open(f"infiles/{y}/{y}_QCD_MuEnriched.json"))
        for name, (xs, nf) in QCD.items():
            files = sorted(redir(f) for f in qj.get(name, [])); rng.shuffle(files); files = files[:nf]
            if not files:
                report.append(f"{y} {name}: NOT FOUND"); continue
            write_jobs(od, name, xs, files, FILES_PER_JOB, jobs, y)
            report.append(f"{y} {name}: {len(files)} files")
        dj = json.load(open(f"infiles/{y}/{y}_MuonData.json"))
        for key, fl in dj.items():
            if not fl or key not in DATA_KEYS[y]:
                continue
            fl = sorted(redir(f) for f in fl); rng.shuffle(fl)
            pick = fl[:max(1, round(DATA_FRAC * len(fl)))]
            write_jobs(od, f"data_{key}", None, pick, DATA_FILES_PER_JOB, jobs, y)
            report.append(f"{y} data_{key}: {len(pick)}/{len(fl)} files")
    open(os.path.join(a.out, "jobs.txt"), "w").write("\n".join(jobs) + "\n")
    print("\n".join(report)); print(f"{len(jobs)} jobs -> {a.out}/jobs.txt")


if __name__ == "__main__":
    main()
