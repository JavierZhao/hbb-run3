"""Input lists + sum-of-genWeights for the private NanoAODv14 (GloParT) QCD MuEnriched
samples on LPC EOS (lzygala, 25v2), 2022-2023, bins 120to170 ... 1000.

Thirteen of the 28 samples were written by two CRAB tasks (260728_* and 260803_*);
others by one later task (260921_*). File names (tree_<job>.root) repeat across tasks,
so overlap is checked on content: the (run, luminosityBlock) pairs of every file's
LuminosityBlocks tree. A file whose lumis are all already covered by an earlier-listed
file is dropped; a partial overlap is reported and aborts (needs a human decision).

Outputs (keys mirror the v12 lists so submit_mu55_rerun.sh / the merges work unchanged):
    infiles_v14/<year>/<year>_QCD_MuEnriched.json
    qcd_muenriched_sumw_<year>_v14.json   (compute_qcd_sumw.py format, per_file kept)
    v14_qcdmu_dedup_report.json

Usage (coffea container, from condor_sf):  python3 make_v14_qcdmu_infiles.py [--years 2022 ...]
"""
import argparse, json, os, subprocess, time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import uproot

EOS = "root://cmseos.fnal.gov"
BASE = "/store/user/lpcpfnano/PFNano_Run3/25v2/lzygala/mc_{y}/QCD_PT-{b}_MuEnrichedPt5_TuneCP5_13p6TeV_pythia8"
BINS = ["120to170", "170to300", "300to470", "470to600", "600to800", "800to1000", "1000"]
YEARS = ["2022", "2022EE", "2023", "2023BPix"]


def eos_ls(path):
    r = subprocess.run(["xrdfs", EOS, "ls", path], capture_output=True, text=True)
    return [x.rsplit("/", 1)[-1] for x in r.stdout.split("\n") if x]


def list_files(y, b):
    """[(task, url)] sorted by task timestamp then name."""
    base = BASE.format(y=y, b=b)
    out = []
    for p in eos_ls(base):
        for t in sorted(eos_ls(f"{base}/{p}")):
            for s in sorted(eos_ls(f"{base}/{p}/{t}")):
                for f in sorted(eos_ls(f"{base}/{p}/{t}/{s}")):
                    if f.endswith(".root"):
                        out.append((t, f"{EOS}/{base}/{p}/{t}/{s}/{f}"))
    return out


def read_one(url, tries=3):
    for i in range(tries):
        try:
            with uproot.open(url, timeout=120) as fh:
                runs = fh["Runs"]
                sumw = float(runs["genEventSumw"].array(library="np").sum())
                nev = int(runs["genEventCount"].array(library="np").sum())
                lb = fh["LuminosityBlocks"].arrays(["run", "luminosityBlock"], library="np")
                nent = nev  # the Events tree header is expensive to parse; genEventCount suffices
            lumis = (lb["run"].astype(np.int64) << 32) | lb["luminosityBlock"].astype(np.int64)
            return url, sumw, nev, nent, lumis
        except Exception as e:  # noqa: BLE001
            err = e
            time.sleep(3 * (i + 1))
    print(f"   FAIL {url}: {type(err).__name__}: {err}", flush=True)
    return url, None, None, None, None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--years", nargs="+", default=YEARS)
    ap.add_argument("--workers", type=int, default=32)
    a = ap.parse_args()
    report = json.load(open("v14_qcdmu_dedup_report.json")) if os.path.exists("v14_qcdmu_dedup_report.json") else {}
    for y in a.years:
        fileset, sumw = {}, {"year": y, "source": "private NanoAODv14 lzygala 25v2", "bins": {}}
        for b in BINS:
            files = list_files(y, b)
            with ProcessPoolExecutor(a.workers) as pool:
                res = list(pool.map(read_one, [u for _, u in files], chunksize=4))
            failed = [u for u, s, *_ in res if s is None]
            seen, keep, dropped, partial = set(), [], [], []
            for (task, _), (url, s, n, nent, lumis) in zip(files, res):
                if s is None:
                    continue
                ls = set(lumis.tolist())
                ov = len(ls & seen)
                if ov and ov == len(ls):
                    dropped.append(url); continue
                if ov:
                    partial.append((url, ov, len(ls)))
                seen |= ls
                keep.append((url, s, n, nent))
            tasks = sorted({t for t, _ in files})
            rep = dict(tasks={t: sum(1 for tt, _ in files if tt == t) for t in tasks}, nfiles=len(files),
                       kept=len(keep), dropped_dup=len(dropped), partial_overlap=partial, failed=failed,
                       zero_event_files=sum(1 for k in keep if k[3] == 0))
            report.setdefault(y, {})[b] = rep
            print(f"{y} {b:10s} tasks {rep['tasks']} kept {len(keep)} dup {len(dropped)} "
                  f"partial {len(partial)} failed {len(failed)}", flush=True)
            # per-file lumis, for the task-level overlap analysis
            os.makedirs("v14_qcdmu_lumis", exist_ok=True)
            ok = [(t, u, s, n, l) for (t, _), (u, s, n, _, l) in zip(files, res) if s is not None]
            np.savez_compressed(f"v14_qcdmu_lumis/{y}_{b}.npz", **{f"f{i}": x[4] for i, x in enumerate(ok)})
            json.dump([x[:4] for x in ok], open(f"v14_qcdmu_lumis/{y}_{b}.json", "w"))
            fileset[f"QCD_MuEnriched_PT_{b}"] = [k[0] for k in keep]
            sumw["bins"][f"PT_{b}"] = dict(sumw=sum(k[1] for k in keep), nevents=sum(k[2] for k in keep),
                                           nfiles=len(keep), nfailed=len(failed), failed=failed,
                                           per_file={k[0]: [k[1], k[2]] for k in keep})
        os.makedirs(f"infiles_v14/{y}", exist_ok=True)
        json.dump(fileset, open(f"infiles_v14/{y}/{y}_QCD_MuEnriched.json", "w"), indent=1)
        json.dump(sumw, open(f"qcd_muenriched_sumw_{y}_v14.json", "w"), indent=1)
        json.dump(report, open("v14_qcdmu_dedup_report.json", "w"), indent=1)


if __name__ == "__main__":
    main()
