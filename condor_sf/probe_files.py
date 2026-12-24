"""Generic per-file health probe: open each file, read a few branches, time it.

Used to isolate genuinely bad files inside a batch that repeatedly fails the SF
pipeline (as opposed to the transient chunk-drop failures that clear on retry).

Usage:
    python3 probe_files.py --json infiles/2024/2024_QCD_MuEnriched.json \
        --key QCD_MuEnriched_PT_800to1000 --slice 0:25
"""
from __future__ import annotations
import argparse
import json
import os
import time

import uproot

print = lambda *a, _p=print, **kw: _p(*a, **{**kw, "flush": True})

# Branches the SF processor actually touches — a file can open fine yet still
# break the processor if any of these are absent (e.g. tagger or JetID inputs).
BRANCHES = ["run", "event", "FatJet_pt", "FatJet_msoftdrop", "FatJet_eta",
            "FatJet_globalParT3_Xbb", "FatJet_globalParT3_Xcc", "FatJet_globalParT3_QCD",
            "FatJet_chHEF", "FatJet_neHEF", "FatJet_chMultiplicity", "FatJet_neMultiplicity",
            "Jet_pt", "Jet_eta", "Muon_pt"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", required=True)
    ap.add_argument("--key", required=True)
    ap.add_argument("--slice", default=":")
    ap.add_argument("--nevents", type=int, default=2000)
    ap.add_argument("--timeout", type=int, default=120)
    args = ap.parse_args()

    files = json.load(open(args.json))[args.key]
    sp = args.slice.split(":")
    a = int(sp[0]) if sp[0] else None
    b = int(sp[1]) if len(sp) > 1 and sp[1] else None
    files = files[slice(a, b)]
    print(f"{args.key} slice {args.slice}: probing {len(files)} files\n")

    bad = []
    for i, url in enumerate(files):
        base = os.path.basename(url)
        t0 = time.time()
        try:
            f = uproot.open(url, timeout=args.timeout)
            ev = f["Events"]
            n = ev.num_entries
            have = [br for br in BRANCHES if br in ev.keys()]
            missing = [br for br in BRANCHES if br not in ev.keys()]
            _ = ev.arrays(have, entry_stop=min(args.nevents, n), library="np")
            dt = time.time() - t0
            flag = ""
            if missing:
                flag = f"  MISSING BRANCHES: {missing}"
                bad.append((base, f"missing {missing}"))
            if n == 0:
                flag += "  ZERO ENTRIES"
                bad.append((base, "zero entries"))
            print(f"  [{i:>3}] {base[:46]:46s} N={n:>9,d} {dt:>6.1f}s{flag}")
            f.close()
        except Exception as exc:
            dt = time.time() - t0
            msg = f"{exc.__class__.__name__}: {str(exc)[:90]}"
            print(f"  [{i:>3}] {base[:46]:46s} FAILED @{dt:>6.1f}s  {msg}")
            bad.append((base, msg))

    print(f"\n=== {len(bad)} problem file(s) of {len(files)} ===")
    for b_, why in bad:
        print(f"  {b_}\n     {why}")


if __name__ == "__main__":
    main()
