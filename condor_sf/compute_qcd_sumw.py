"""Sum the generator weights of the QCD MuEnriched pT bins, per period.

The pT-binned QCD MC can only be stitched into a single "QCD" denominator after
each bin is scaled by xsec / sum-of-genWeights (see qcd_muenriched_xsecs.py for
the cross sections and the provenance of this whole exercise). The cross
sections are now in hand; the sum-of-genWeights is what this script produces.

It reads only the tiny `Runs` tree of every NanoAOD file in the period's
QCD_MuEnriched infile JSON, so it is XRootD-latency bound rather than
bandwidth bound -- hence the thread pool.

Output: qcd_muenriched_sumw_<year>.json

    {
      "year": "2024",
      "bins": {
        "PT_300to470": {
          "sumw": 1.234e7, "nevents": 12340000, "nfiles": 591, "nfailed": 0,
          "per_file": {"<url>": [sumw, nevents], ...}
        }, ...
      }
    }

`per_file` is kept so a bin can be renormalised over the exact subset of files a
sub-job actually managed to read, instead of assuming every job ran to
completion.

Usage (needs a valid grid proxy and the coffea container):
    voms-proxy-init --voms cms --valid 168:00
    ./shell coffeateam/coffea-almalinux9:2026.7.0-py3.12 \
        'python compute_qcd_sumw.py --year 2024'

    # only the bins that survive the pT > 450 GeV SF baseline (much faster):
    ./shell coffeateam/coffea-almalinux9:2026.7.0-py3.12 \
        'python compute_qcd_sumw.py --year 2024 --relevant-only'
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

import uproot

from qcd_muenriched_xsecs import RELEVANT_BINS, bin_label


def read_one(url, retries=2):
    """Return (url, sumw, nevents) for one NanoAOD file, or (url, None, None)."""
    last = None
    for attempt in range(retries + 1):
        try:
            with uproot.open(url, timeout=120) as fh:
                runs = fh["Runs"]
                sumw = float(runs["genEventSumw"].array(library="np").sum())
                nev = int(runs["genEventCount"].array(library="np").sum())
            return url, sumw, nev
        except Exception as exc:  # noqa: BLE001 - any XRootD/IO failure is retryable
            last = exc
            if attempt < retries:
                time.sleep(2 * (attempt + 1))
    print(f"    FAIL {url}\n      {type(last).__name__}: {last}", flush=True)
    return url, None, None


def sum_bin(key, urls, nworkers):
    """Sum genEventSumw over every file of one pT bin."""
    per_file = {}
    failed = []
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=nworkers) as pool:
        futures = [pool.submit(read_one, u) for u in urls]
        done = 0
        for fut in as_completed(futures):
            url, sumw, nev = fut.result()
            done += 1
            if sumw is None:
                failed.append(url)
            else:
                per_file[url] = [sumw, nev]
            if done % 100 == 0 or done == len(urls):
                print(f"    {key}: {done}/{len(urls)} files "
                      f"({len(failed)} failed, {time.time() - t0:.0f}s)", flush=True)

    total_sumw = sum(v[0] for v in per_file.values())
    total_nev = sum(v[1] for v in per_file.values())
    return {
        "sumw": total_sumw,
        "nevents": total_nev,
        "nfiles": len(per_file),
        "nfailed": len(failed),
        "failed": failed,
        "per_file": per_file,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", required=True,
                    help="2022 | 2022EE | 2023 | 2023BPix | 2024")
    ap.add_argument("--relevant-only", action="store_true",
                    help="only the bins that survive the pT > 450 GeV SF baseline "
                         f"({', '.join(RELEVANT_BINS)})")
    ap.add_argument("--bins", nargs="*", default=None,
                    help="explicit bin labels/keys to process (overrides --relevant-only)")
    ap.add_argument("--workers", type=int, default=16,
                    help="XRootD read threads (default 16)")
    ap.add_argument("--out", default=None,
                    help="output JSON (default qcd_muenriched_sumw_<year>.json)")
    args = ap.parse_args()

    here = os.path.dirname(os.path.abspath(__file__))
    infile = os.path.join(here, "infiles", args.year, f"{args.year}_QCD_MuEnriched.json")
    if not os.path.exists(infile):
        sys.exit(f"ERROR: {infile} not found -- run make_qcd_muenriched_infiles.py first")

    with open(infile) as fh:
        fileset = json.load(fh)

    if args.bins:
        wanted = {bin_label(b) for b in args.bins}
    elif args.relevant_only:
        wanted = set(RELEVANT_BINS)
    else:
        wanted = None

    keys = [k for k in fileset if wanted is None or bin_label(k) in wanted]
    if not keys:
        sys.exit(f"ERROR: no bins selected out of {list(fileset)}")

    out_path = args.out or os.path.join(here, f"qcd_muenriched_sumw_{args.year}.json")

    # Resume: keep bins already computed in a previous (possibly partial) run.
    payload = {"year": args.year, "bins": {}}
    if os.path.exists(out_path):
        with open(out_path) as fh:
            payload = json.load(fh)
        payload.setdefault("bins", {})
        print(f"Resuming from {out_path} "
              f"(already have {sorted(payload['bins'])})")

    print(f"Summing genEventSumw for {args.year}, {len(keys)} bin(s), "
          f"{sum(len(fileset[k]) for k in keys)} files, {args.workers} threads")

    for key in keys:
        label = bin_label(key)
        if label in payload["bins"] and not payload["bins"][label].get("nfailed"):
            print(f"  {label}: already complete -- skip")
            continue
        print(f"  {label}: {len(fileset[key])} files")
        payload["bins"][label] = sum_bin(label, fileset[key], args.workers)
        # Checkpoint after every bin so a timeout doesn't lose finished work.
        with open(out_path, "w") as fh:
            json.dump(payload, fh, indent=1)

    print(f"\nWrote {out_path}\n")
    print(f"{'bin':>14} {'sumw':>16} {'nevents':>14} {'files':>7} {'failed':>7}")
    for label, rec in sorted(payload["bins"].items()):
        print(f"{label:>14} {rec['sumw']:>16.6g} {rec['nevents']:>14d} "
              f"{rec['nfiles']:>7d} {rec['nfailed']:>7d}")

    nfailed = sum(r["nfailed"] for r in payload["bins"].values())
    if nfailed:
        print(f"\nWARNING: {nfailed} file(s) unreadable. Re-run to retry just those bins; "
              "sumw is under-counted until they succeed.")


if __name__ == "__main__":
    main()
