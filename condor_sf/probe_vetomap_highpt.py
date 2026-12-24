"""Test whether the unapplied jet veto map explains the 2024I high-pT trigger loss.

Finding under test: in the 2024 fail region the combined-OR efficiency collapses
to 0.665 for 800 < pT < 1000 in era 2024I only, with ALL five legs failing on the
same events, and 2024I carrying a ~60% excess of events in that bin. That is the
signature of fake / mismeasured jets from a bad detector region: no real energy,
so nothing fires at L1 or HLT, yet the jet is reconstructed offline.

scale_factor_2d.py imports event_passes_jet_veto_map but never calls it, so no
veto map (and no lumimask) is applied anywhere in the SF pipeline.

This probe reprocesses muon data with the same baseline selection and splits
high-pT events by the veto-map decision. If the hypothesis holds, events failing
the veto map should have near-zero trigger efficiency while events passing it sit
on the plateau.

Files are read in entry chunks: loading a whole NanoAOD Muon file eagerly needs
well over 8 GB and gets the job OOM-killed, while only a handful of events per
file survive the pT cut.

Usage:
    python3 probe_vetomap_highpt.py --year 2024 --key Muon0_Run2024I --nfiles 200
"""
from __future__ import annotations
import argparse
import json
import os
import sys

import awkward as ak
import numpy as np
import uproot

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from coffea.nanoevents import NanoEventsFactory, NanoAODSchema  # noqa: E402
import scale_factor_2d as sf  # noqa: E402
from corrections import correct_jetid, event_passes_jet_veto_map  # noqa: E402

NanoAODSchema.warn_missing_crossrefs = False


def accumulate_chunk(ev, args, trigs, tot, perleg):
    """Fold one entry-chunk of events into the running totals."""
    base = np.asarray(sf.create_baseline_selection_mask_new(
        ev, "Inclusive", args.year, txbb_region=args.region,
        use_jetid_correction=True, require_muon=True,
        baseline_pt_min=args.pt_lo))

    fj = ev.FatJet
    tight = sf.corrected_jetid_tight_mask(
        fj, jet_type="AK8", year=args.year, use_jetid_correction=True)
    cand = fj[(fj.pt > 200) & (abs(fj.eta) < 2.5) & tight][:, :2]
    scores = sf.get_txbb_txcc_score(cand)
    cand = ak.firsts(cand[ak.argmax(scores, axis=1, keepdims=True)])
    pt = ak.to_numpy(ak.fill_none(cand.pt, -1.0))

    sel = base & (pt >= args.pt_lo) & (pt < args.pt_hi)
    if not sel.any():
        return

    orm = np.zeros(len(ev), dtype=bool)
    for t in trigs:
        f = t[4:] if t.startswith("HLT_") else t
        if f in ev.HLT.fields:
            orm |= np.asarray(ev.HLT[f])

    # Count the OR first, so a veto-map failure cannot silently zero the sample.
    tot["n"] += int(sel.sum())
    tot["k"] += int((sel & orm).sum())

    # The veto map needs a tightLepVeto jet ID. NanoAOD v15 (2024) ships neither
    # `jetId` nor `jetidtightlepveto` on AK4 jets -- correct_jetid() is what
    # creates them from the POG jetid.json, and nothing in the pipeline calls it
    # for AK4. Without this the veto map raises AttributeError on every event.
    jets = ev.Jet
    flds = ak.fields(jets)
    if "jetId" not in flds and "jetidtightlepveto" not in flds:
        jets = correct_jetid(jets, "AK4", args.year)
    try:
        veto_ok = np.asarray(event_passes_jet_veto_map(jets, args.year))
    except Exception as exc:
        tot["veto_error"] = tot.get("veto_error", 0) + int(sel.sum())
        print(f"    veto map failed: {type(exc).__name__}: {str(exc)[:70]}", flush=True)
        return

    vp, vf = sel & veto_ok, sel & ~veto_ok
    tot["veto_pass_n"] += int(vp.sum())
    tot["veto_pass_k"] += int((vp & orm).sum())
    tot["veto_fail_n"] += int(vf.sum())
    tot["veto_fail_k"] += int((vf & orm).sum())
    for t in trigs:
        f = t[4:] if t.startswith("HLT_") else t
        if f in ev.HLT.fields:
            tm = np.asarray(ev.HLT[f])
            perleg[t]["vp"] += int((vp & tm).sum())
            perleg[t]["vf"] += int((vf & tm).sum())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", default="2024")
    ap.add_argument("--key", default="Muon0_Run2024I")
    ap.add_argument("--nfiles", type=int, default=200)
    ap.add_argument("--pt-lo", type=float, default=800.0)
    ap.add_argument("--pt-hi", type=float, default=1000.0)
    ap.add_argument("--region", default="fail")
    ap.add_argument("--chunk", type=int, default=250000,
                    help="entries read at a time; bounds peak memory")
    args = ap.parse_args()

    here = os.path.dirname(os.path.abspath(__file__))
    fj = os.path.join(here, "infiles", args.year, f"{args.year}_MuonData.json")
    files = json.load(open(fj))[args.key][:args.nfiles]
    trigs = sf.trigger_dict_periods[args.year]
    tot = dict(n=0, k=0, veto_pass_n=0, veto_pass_k=0, veto_fail_n=0, veto_fail_k=0)
    perleg = {t: dict(vp=0, vf=0) for t in trigs}
    print(f"{args.key}: {len(files)} files, chunk={args.chunk}", flush=True)

    for i, url in enumerate(files):
        try:
            nent = uproot.open(url, timeout=180)["Events"].num_entries
        except Exception as exc:
            print(f"  [{i}] open failed: {type(exc).__name__}", flush=True)
            continue
        for start in range(0, nent, args.chunk):
            stop = min(start + args.chunk, nent)
            try:
                ev = NanoEventsFactory.from_root(
                    {url: "Events"}, schemaclass=NanoAODSchema, mode="eager",
                    entry_start=start, entry_stop=stop).events()
                accumulate_chunk(ev, args, trigs, tot, perleg)
                del ev
            except Exception as exc:
                print(f"  [{i}] chunk {start}:{stop} failed: "
                      f"{type(exc).__name__}: {str(exc)[:80]}", flush=True)
        if (i + 1) % 10 == 0:
            print(f"  [{i+1}/{len(files)}] n={tot['n']} k={tot['k']} "
                  f"vetofail={tot['veto_fail_n']}", flush=True)

    def eff(k, n):
        return (k / n) if n else float("nan")

    print(f"\n=== {args.key}, candidate pT in "
          f"[{args.pt_lo:.0f}, {args.pt_hi:.0f}), region {args.region} ===")
    print(f"  all events    : {tot['k']}/{tot['n']} = {eff(tot['k'], tot['n']):.4f}")
    print(f"  PASS veto map : {tot['veto_pass_k']}/{tot['veto_pass_n']} "
          f"= {eff(tot['veto_pass_k'], tot['veto_pass_n']):.4f}")
    print(f"  FAIL veto map : {tot['veto_fail_k']}/{tot['veto_fail_n']} "
          f"= {eff(tot['veto_fail_k'], tot['veto_fail_n']):.4f}")
    if tot["n"]:
        print(f"\n  veto-map failures are "
              f"{100*tot['veto_fail_n']/tot['n']:.1f}% of the selected sample")
    print(f"\n  per-leg efficiency{'':>28}veto-PASS  veto-FAIL")
    for t in trigs:
        print(f"    {t[:44]:>44}  {eff(perleg[t]['vp'], tot['veto_pass_n']):>9.4f}  "
              f"{eff(perleg[t]['vf'], tot['veto_fail_n']):>9.4f}")


if __name__ == "__main__":
    main()
