"""Where, in eta-phi, are the high-pT jets that fire no trigger?

Diagnosis for the 2024I anomaly: in the fail region the combined-OR efficiency
drops to 0.665 for 800 < pT < 1000 in era 2024I only, all five legs failing on
the same events, with a ~60% excess of events in that bin. The hypothesis is
fake / mismeasured jets from a bad detector region -- no real energy, so nothing
fires at L1 or HLT -- which the jet veto map would remove but which the SF
pipeline never applies (and, on v15 NanoAOD, could not apply: AK4 jets carry no
jetId and correct_jetid() is never called for them).

Design note: this deliberately does NOT reproduce the full SF baseline. Building
the baseline needs correct_jetid over every jet in every event, which made the
previous probe ~40 h per era. The question here -- are the trigger-failing
high-pT jets concentrated in a bad detector region? -- does not need the muon
control-region selection, and dropping it buys a much larger sample. Only the
handful of branches required are read, via uproot.

Outputs the eta-phi of high-pT jets split by trigger-OR pass/fail, and evaluates
the POG jet veto map at each jet's position.

Usage:
    python3 probe_highpt_etaphi.py --year 2024 --key Muon0_Run2024I --nfiles 60
"""
from __future__ import annotations
import argparse
import json
import os
import sys

import numpy as np
import uproot

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import scale_factor_2d as sf  # noqa: E402
from corrections import JET_VETOMAP_KEYS, _load_correctionset  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", default="2024")
    ap.add_argument("--key", default="Muon0_Run2024I")
    ap.add_argument("--nfiles", type=int, default=60)
    ap.add_argument("--pt-lo", type=float, default=800.0)
    ap.add_argument("--pt-hi", type=float, default=1e9)
    ap.add_argument("--out", default=None)
    ap.add_argument("--candidate", choices=["leading_pt", "max_score"],
                    default="leading_pt",
                    help="leading_pt: highest-pT FatJet (inclusive view). "
                         "max_score: highest TXbbcc among the leading two, which "
                         "is what the SF processor actually uses as the candidate.")
    ap.add_argument("--region", choices=["inclusive", "fail", "pass"],
                    default="inclusive",
                    help="apply the AN tagger split on the candidate jet")
    ap.add_argument("--require-ref-trigger", action="store_true",
                    help="require the muon reference trigger OR, as the SF does")
    ap.add_argument("--require-muon", action="store_true",
                    help="require a loose muon with dR>0.8 from the leading FatJet")
    args = ap.parse_args()

    here = os.path.dirname(os.path.abspath(__file__))
    files = json.load(open(os.path.join(
        here, "infiles", args.year, f"{args.year}_MuonData.json")))[args.key][:args.nfiles]
    trigs = [t[4:] if t.startswith("HLT_") else t for t in sf.trigger_dict_periods[args.year]]
    veto = _load_correctionset("jetvetomap", args.year)[JET_VETOMAP_KEYS[args.year]]

    BR = ["FatJet_pt", "FatJet_eta", "FatJet_phi", "FatJet_msoftdrop",
          "FatJet_globalParT3_Xbb", "FatJet_globalParT3_Xcc", "FatJet_globalParT3_QCD"]
    MUB = ["Muon_pt", "Muon_eta", "Muon_phi", "Muon_looseId", "Muon_pfRelIso04_all"]
    REF = [t if t.startswith("HLT_") else f"HLT_{t}"
           for t in sf.muon_triggers.get(args.year, [])]
    rec = {k: [] for k in ("pt", "eta", "phi", "msd", "orpass", "veto", "run")}

    for i, url in enumerate(files):
        try:
            t = uproot.open(url, timeout=180)["Events"]
            have = [b for b in BR if b in t.keys()]
            htr = [f"HLT_{x}" for x in trigs if f"HLT_{x}" in t.keys()]
            extra = [b for b in MUB if b in t.keys()] if args.require_muon else []
            refs = [b for b in REF if b in t.keys()] if args.require_ref_trigger else []
            a = t.arrays(have + htr + refs + extra + ["run"], library="np")
        except Exception as exc:
            print(f"  [{i}] failed: {type(exc).__name__}", flush=True)
            continue

        pt, eta = a["FatJet_pt"], a["FatJet_eta"]
        phi, msd = a["FatJet_phi"], a["FatJet_msoftdrop"]
        orm = np.zeros(len(pt), dtype=bool)
        for h in htr:
            orm |= a[h].astype(bool)

        refm = np.ones(len(pt), dtype=bool)
        if args.require_ref_trigger:
            refm = np.zeros(len(pt), dtype=bool)
            for b in refs:
                refm |= a[b].astype(bool)
        has_sc = all(f"FatJet_globalParT3_{x}" in a for x in ("Xbb", "Xcc", "QCD"))
        for ev in range(len(pt)):
            p = pt[ev]
            if p.size == 0 or not refm[ev]:
                continue
            if args.require_muon:
                mp = a["Muon_pt"][ev]
                good = ((mp > 25) & (np.abs(a["Muon_eta"][ev]) < 2.4)
                        & a["Muon_looseId"][ev].astype(bool)
                        & (a["Muon_pfRelIso04_all"][ev] < 0.25))
                if not good.any():
                    continue
                dphi = np.abs(((a["Muon_phi"][ev][good] - phi[ev][0] + np.pi)
                               % (2 * np.pi)) - np.pi)
                deta = a["Muon_eta"][ev][good] - eta[ev][0]
                if not (np.sqrt(dphi**2 + deta**2) > 0.8).any():
                    continue
            if has_sc:
                xbb = a["FatJet_globalParT3_Xbb"][ev]
                xcc = a["FatJet_globalParT3_Xcc"][ev]
                qcd = a["FatJet_globalParT3_QCD"][ev]
                den = xbb + xcc + qcd
                sc = np.where(den > 0, (xbb + xcc) / np.where(den > 0, den, 1), -1.0)
            else:
                sc = np.full(p.shape, -1.0)
            if args.candidate == "max_score":
                # the SF processor takes the highest-score jet among the leading two
                k = min(2, p.size)
                j = int(np.argmax(sc[:k]))
            else:
                j = int(np.argmax(p))
            if args.region == "fail" and not (sc[j] < sf.TXBB_WP):
                continue
            if args.region == "pass" and not (sc[j] >= sf.TXBB_WP):
                continue
            if not (args.pt_lo <= p[j] < args.pt_hi):
                continue
            if abs(eta[ev][j]) >= 2.5:
                continue
            if not (40.0 <= msd[ev][j] < 300.0):
                continue
            rec["pt"].append(float(p[j])); rec["eta"].append(float(eta[ev][j]))
            rec["phi"].append(float(phi[ev][j])); rec["msd"].append(float(msd[ev][j]))
            rec["orpass"].append(bool(orm[ev])); rec["run"].append(int(a["run"][ev]))
        if (i + 1) % 10 == 0:
            print(f"  [{i+1}/{len(files)}] selected={len(rec['pt'])}", flush=True)

    n = len(rec["pt"])
    if n == 0:
        sys.exit("no events selected")
    for k in ("pt", "eta", "phi", "msd"):
        rec[k] = np.asarray(rec[k])
    rec["orpass"] = np.asarray(rec["orpass"]); rec["run"] = np.asarray(rec["run"])
    # veto map evaluated at each jet's own position
    v = np.empty(n)
    for i in range(n):
        v[i] = float(veto.evaluate("jetvetomap", float(np.clip(rec["eta"][i], -5.19, 5.19)),
                                   float(rec["phi"][i])))
    rec["veto"] = v > 0.0

    op, vt = rec["orpass"], rec["veto"]
    print(f"\n=== {args.key}: leading FatJet pT in [{args.pt_lo:.0f}, {args.pt_hi:.0g}), "
          f"|eta|<2.5, 40<mSD<300 ===")
    print(f"  selected jets            : {n}")
    print(f"  fire the trigger OR      : {op.sum()}  ({100*op.mean():.1f}%)")
    print(f"  fire NOTHING             : {(~op).sum()}  ({100*(~op).mean():.1f}%)")
    print(f"\n  in a jet-veto-map region : {vt.sum()}  ({100*vt.mean():.1f}%)")
    print(f"    of those, fire nothing : {(vt & ~op).sum()}/{vt.sum()}"
          f"  -> OR eff {(vt & op).sum()/max(vt.sum(),1):.3f}")
    print(f"    NOT in veto region     : {(~vt).sum()}"
          f"  -> OR eff {(~vt & op).sum()/max((~vt).sum(),1):.3f}")

    if (~op).sum():
        print(f"\n  eta-phi of the {(~op).sum()} jets that fire nothing:")
        he, xe, ye = np.histogram2d(rec["eta"][~op], rec["phi"][~op],
                                    bins=[np.linspace(-2.5, 2.5, 11),
                                          np.linspace(-np.pi, np.pi, 13)])
        hp, _, _ = np.histogram2d(rec["eta"][op], rec["phi"][op], bins=[xe, ye])
        top = np.dstack(np.unravel_index(np.argsort(he.ravel())[::-1][:6], he.shape))[0]
        print(f"    {'eta':>14} {'phi':>16} {'fail':>6} {'pass':>6}")
        for a_, b_ in top:
            if he[a_, b_] == 0:
                continue
            print(f"    [{xe[a_]:>5.2f},{xe[a_+1]:>5.2f}] "
                  f"[{ye[b_]:>6.2f},{ye[b_+1]:>6.2f}] {int(he[a_,b_]):>6d} {int(hp[a_,b_]):>6d}")
        ru, rc = np.unique(rec["run"][~op], return_counts=True)
        o = np.argsort(rc)[::-1][:6]
        print(f"\n    top runs among failures: "
              + ", ".join(f"{int(ru[i])}({int(rc[i])})" for i in o))

    if args.out:
        np.savez(args.out, **{k: rec[k] for k in rec})
        print(f"\n  wrote {args.out}")


if __name__ == "__main__":
    main()
