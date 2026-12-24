"""Task-level overlap of the v14 QCD mu-enriched CRAB outputs (from make_v14_qcdmu_infiles.py's
v14_qcdmu_lumis/<Y>_<bin>.{npz,json}), against the parent MiniAOD in DAS.

Per sample and task: files, events (genEventCount), lumis; pairwise lumi overlap; union;
DAS MiniAOD nevents / nlumis. A task whose lumis contain every other task's is a superset.

With --write: per sample keep ONE task -- one whose lumis equal the union and that has no
lumi in two of its own files (closest to the DAS event count if several) -- and rewrite
infiles_v14/<Y>/<Y>_QCD_MuEnriched.json and qcd_muenriched_sumw_<Y>_v14.json to that task.

Usage (host, needs dasgoclient + a proxy; numpy only): python3 v14_qcdmu_task_overlap.py [--das] [--write]
"""
import argparse, glob, json, os, subprocess
import numpy as np

DAS = "/cvmfs/cms.cern.ch/common/dasgoclient"
CAMPAIGN = {"2022": "Run3Summer22MiniAODv4", "2022EE": "Run3Summer22EEMiniAODv4",
            "2023": "Run3Summer23MiniAODv4", "2023BPix": "Run3Summer23BPixMiniAODv4"}


def das_summary(y, b):
    q = f"dataset=/QCD_PT-{b}_MuEnrichedPt5_TuneCP5_13p6TeV_pythia8/{CAMPAIGN[y]}*/MINIAODSIM"
    ds = subprocess.run([DAS, f"-query={q}"], capture_output=True, text=True).stdout.split()
    out = []
    for d in ds:
        s = json.loads(subprocess.run([DAS, f"-query=summary dataset={d}"], capture_output=True, text=True).stdout)[0]
        out.append((d, s["nevents"], s["nlumis"]))
    return out


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--das", action="store_true"); ap.add_argument("--write", action="store_true")
    a = ap.parse_args()
    res = {}
    for meta_p in sorted(glob.glob("v14_qcdmu_lumis/*.json")):
        y, b = os.path.basename(meta_p)[:-5].split("_", 1)
        meta = json.load(open(meta_p)); arr = np.load(meta_p[:-5] + ".npz")
        tasks = {}
        for i, (t, u, s, n) in enumerate(meta):
            T = tasks.setdefault(t, dict(files=0, nev=0, lumis=set(), lumi_mult=0))
            ls = arr[f"f{i}"].tolist(); T["files"] += 1; T["nev"] += n; T["lumi_mult"] += len(ls); T["lumis"] |= set(ls)
        names = sorted(tasks); union = set().union(*(tasks[t]["lumis"] for t in names))
        row = dict(tasks={t: dict(files=tasks[t]["files"], nev=tasks[t]["nev"], nlumis=len(tasks[t]["lumis"]),
                                  dup_within=tasks[t]["lumi_mult"] - len(tasks[t]["lumis"])) for t in names},
                   union_lumis=len(union))
        if len(names) == 2:
            l1, l2 = tasks[names[0]]["lumis"], tasks[names[1]]["lumis"]
            row.update(overlap=len(l1 & l2), only1=len(l1 - l2), only2=len(l2 - l1))
        if a.das:
            row["das"] = das_summary(y, b)
        res[f"{y} {b}"] = row
        das = " | DAS " + "; ".join(f"{n} ev {l} lumis" for _, n, l in row.get("das", [])) if a.das else ""
        tt = "  ".join(f"{t}: {v['files']} f {v['nev']} ev {v['nlumis']} l (dup {v['dup_within']})" for t, v in row["tasks"].items())
        ov = f"  overlap {row['overlap']} only1 {row['only1']} only2 {row['only2']}" if "overlap" in row else ""
        print(f"{y:8s} {b:10s} {tt}  union {len(union)}{ov}{das}")
        cand = [t for t, v in row["tasks"].items() if v["nlumis"] == len(union) and v["dup_within"] == 0]
        das_n = row["das"][0][1] if row.get("das") else None
        row["chosen"] = (min(cand, key=lambda t: abs(row["tasks"][t]["nev"] - das_n)) if das_n
                         else max(cand, key=lambda t: row["tasks"][t]["nev"])) if cand else None
        print(f"{'':20s} -> chosen {row['chosen']}" + ("" if row["chosen"] else "   NO SINGLE COMPLETE TASK"))
    json.dump(res, open("v14_qcdmu_task_overlap.json", "w"), indent=1)
    if not a.write:
        return
    bad = [k for k, r in res.items() if not r["chosen"]]
    if bad:
        raise SystemExit(f"no single complete task for {bad}; not writing")
    for y in sorted({k.split()[0] for k in res}):
        fs = json.load(open(f"infiles_v14/{y}/{y}_QCD_MuEnriched.json"))
        sw = json.load(open(f"qcd_muenriched_sumw_{y}_v14.json"))
        for k, r in res.items():
            yy, b = k.split()
            if yy != y:
                continue
            meta = json.load(open(f"v14_qcdmu_lumis/{y}_{b}.json"))
            keep = [(u, s, n) for t, u, s, n in meta if t == r["chosen"]]
            fs[f"QCD_MuEnriched_PT_{b}"] = [u for u, _, _ in keep]
            sw["bins"][f"PT_{b}"] = dict(sumw=sum(s for _, s, _ in keep), nevents=sum(n for _, _, n in keep),
                                         nfiles=len(keep), nfailed=0, failed=[], task=r["chosen"],
                                         per_file={u: [s, n] for u, s, n in keep})
        json.dump(fs, open(f"infiles_v14/{y}/{y}_QCD_MuEnriched.json", "w"), indent=1)
        json.dump(sw, open(f"qcd_muenriched_sumw_{y}_v14.json", "w"), indent=1)
        print(y, {k: len(v) for k, v in fs.items()})


if __name__ == "__main__":
    main()
