"""Scan 2024 QCD MuEnriched files for the corrupt-basket failure mode.

2024 NanoAODv15 has no jetId branch, so tight JetID is computed from the jet
energy fractions. If one of those branches fails to decompress the processor
raises and (with the sequential executor) the whole sub-job dies. This checks
how widespread that is.
"""
import json, sys
from concurrent.futures import ThreadPoolExecutor, as_completed
import uproot

BRANCHES = ["FatJet_neHEF", "FatJet_chHEF", "FatJet_neEmEF", "FatJet_chEmEF", "FatJet_muEF"]

def check(url):
    try:
        e = uproot.open(url, timeout=120)["Events"]
        for b in BRANCHES:
            if b in e.keys():
                e[b].array(library="np")
        return url, None
    except Exception as ex:
        return url, f"{type(ex).__name__}: {str(ex)[:60]}"

bins = sys.argv[1].split(",")
per_bin = int(sys.argv[2]) if len(sys.argv) > 2 else 40
d = json.load(open("infiles/2024/2024_QCD_MuEnriched.json"))
bad = {}
for b in bins:
    key = f"QCD_MuEnriched_{b}"
    urls = d[key][:per_bin]
    nbad = 0
    with ThreadPoolExecutor(max_workers=16) as pool:
        for fut in as_completed([pool.submit(check, u) for u in urls]):
            u, err = fut.result()
            if err:
                nbad += 1
                bad.setdefault(b, []).append((u, err))
    print(f"{b}: {nbad}/{len(urls)} files with unreadable jet-energy-fraction branches", flush=True)

print("\n=== bad files ===")
for b, lst in bad.items():
    for u, err in lst:
        print(f"{b}  {err}\n    {u}")
