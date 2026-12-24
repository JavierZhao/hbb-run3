"""Raw xrootd timing probe for 2024 Muon0 files.

Bypass coffea entirely: open a handful of 2024F Muon0 URLs via uproot,
read a modest number of events, and report the wall time. Repeat with
each candidate redirector so we can tell whether the "cmsxrootd.fnal.gov"
URLs really route to fast FNAL storage or fall back to slow WAN.

2024F failed catastrophically in every SF run so far (Preprocessing
took 2h53m for 1132 files under cmsxrootd.fnal.gov — 9 s/file, WAN-like).
If this probe shows those same files opening in <1 s each, then coffea
has some other bug and the redirector is fine. If it still shows
seconds-per-file, we know we haven't actually moved routing to FNAL and
need to try another approach (Rucio pin, or the direct dCache path).
"""
from __future__ import annotations
import argparse
import json
import os
import re
import sys
import time

import uproot

print = lambda *a, _p=print, **kw: _p(*a, **{**kw, "flush": True})

INFILES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "infiles")

# Which target era to probe.
TARGET_KEY = "Muon0_Run2024F"

# What each URL will be rewritten to for each redirector variant.
REDIRECTORS = [
    ("cmsxrootd.fnal.gov (FNAL local)", "root://cmsxrootd.fnal.gov/"),
    ("cms-xrd-global.cern.ch (global)", "root://cms-xrd-global.cern.ch/"),
]

# How many files, and how many events per file to read.
N_FILES = 6
N_EVENTS = 5000


LFN_RE = re.compile(r".*?(/store/.+)$")


def to_lfn(url):
    m = LFN_RE.match(url)
    return m.group(1) if m else None


def probe_file(url, timeout=60):
    """Time uproot.open + iterate over a small chunk. Returns dict of timings."""
    r = {"url": url}
    t0 = time.time()
    try:
        f = uproot.open(url, timeout=timeout)
        r["open_s"] = time.time() - t0
    except Exception as exc:
        r["error"] = f"open failed: {exc.__class__.__name__}: {str(exc)[:80]}"
        r["total_s"] = time.time() - t0
        return r
    try:
        events = f["Events"]
        r["nentries"] = int(events.num_entries)
        # Read a small vertical slice of common branches
        t1 = time.time()
        _ = events.arrays(
            ["run", "luminosityBlock", "event", "PV_npvsGood"],
            entry_stop=min(N_EVENTS, r["nentries"]),
            library="np",
        )
        r["read_s"] = time.time() - t1
    except Exception as exc:
        r["error"] = f"read failed: {exc.__class__.__name__}: {str(exc)[:80]}"
    finally:
        try:
            f.close()
        except Exception:
            pass
    r["total_s"] = time.time() - t0
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-files", type=int, default=N_FILES)
    ap.add_argument("--timeout", type=int, default=60)
    args = ap.parse_args()

    # Grab file list from the 2024 MuonData JSON, extract LFN, then re-prefix per redirector.
    with open(os.path.join(INFILES, "2024", "2024_MuonData.json")) as f:
        d = json.load(f)
    urls = d.get(TARGET_KEY, [])
    if not urls:
        sys.exit(f"no files under {TARGET_KEY}")
    lfns = [to_lfn(u) for u in urls[:args.n_files]]
    lfns = [x for x in lfns if x]
    print(f"Target: {TARGET_KEY}  ({len(urls)} files in JSON; probing {len(lfns)})")
    print(f"N_events per file: {N_EVENTS}   timeout: {args.timeout} s")
    print()

    for label, prefix in REDIRECTORS:
        print("=" * 72)
        print(f"  redirector: {label}")
        print("=" * 72)
        n_ok, tot_open, tot_read = 0, 0.0, 0.0
        for lfn in lfns:
            full_url = prefix + lfn
            r = probe_file(full_url, timeout=args.timeout)
            base = os.path.basename(lfn)[:50]
            if "error" in r:
                print(f"  {base:55s}  FAILED @ {r['total_s']:5.1f}s  {r['error']}")
            else:
                print(f"  {base:55s}  open {r['open_s']:5.1f}s  read {r['read_s']:5.1f}s  "
                      f"(N={r['nentries']:,})")
                n_ok += 1
                tot_open += r["open_s"]
                tot_read += r["read_s"]
        print(f"  --- summary: {n_ok}/{len(lfns)} ok, mean open {tot_open/max(n_ok,1):.1f}s, "
              f"mean read {tot_read/max(n_ok,1):.1f}s ---")
        print()


if __name__ == "__main__":
    main()
