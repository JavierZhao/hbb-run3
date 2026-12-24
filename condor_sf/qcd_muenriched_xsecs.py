"""Cross sections for the QCD_MuEnrichedPt5 pT-binned samples (Run 3, 13.6 TeV).

Why this file exists
--------------------
The trigger-SF measurement uses the pT-binned QCD muon-enriched MC as its
denominator (jet flavour mix much closer to the single-muon reference data than
TTtoLNu2Q). Those 12 pT bins are *separate datasets*: they can only be summed
into one "QCD MC" after each is scaled by xsec / sum-of-genWeights. Without the
cross sections the per-bin merge (merge_sf_2d_qcd_ptbin.py) was adding raw event
counts, which mis-weights the pT spectrum and therefore the MC efficiency.

Provenance
----------
Values are from XSDB, as already collected and validated by the HH4b analysis:
    https://github.com/LPC-HH/HH4b/blob/main/src/HH4b/xsecs.py#L72-L78
Per the Higgs conveners (2026-08): these cross sections are *the same across all
Run 3 campaigns* (2022 / 2022EE / 2023 / 2023BPix / 2024), despite the dataset
naming change in RunIII2024Summer24NanoAODv15
    2022/23:  /QCD_PT-<bin>_MuEnrichedPt5_TuneCP5_13p6TeV_pythia8/...
    2024:     /QCD_Bin-PT-<bin>_Fil-MuEnriched_TuneCP5_13p6TeV_pythia8/...
so a single bin-label-keyed table covers every period.

Coverage caveat
---------------
XSDB / HH4b only document the bins from PT-120to170 upward. The five lower bins
(15to20 ... 80to120) have no published 13.6 TeV MuEnriched cross section. They
are irrelevant here: the SF probe baseline is leading-jet pT > 450 GeV, and every
sub-job below PT-170to300 returned an empty (skeleton) coffea. They are listed
below as None so that a caller which *does* need them fails loudly instead of
silently dropping or mis-weighting a bin.

Normalisation note
------------------
genWeight is identically 1.0 in these pythia8 samples (verified: the Runs tree
has genEventSumw == genEventCount), so sum-of-genWeights == number of generated
events. The per-event weight for bin b is therefore

    w_b = xsec_b / sumw_b

The integrated luminosity is deliberately NOT applied: the SF is a ratio of
efficiencies built from the same MC in numerator and denominator, so any factor
common to all bins cancels. Only the *relative* bin weighting matters.
"""
from __future__ import annotations

import json
import os
import re

# ---------------------------------------------------------------------------
# Cross sections in pb, keyed by pT-bin label (campaign independent).
# Source: XSDB via https://github.com/LPC-HH/HH4b/blob/main/src/HH4b/xsecs.py#L72-L78
# ---------------------------------------------------------------------------
XSEC_PB = {
    "PT_15to20":    None,      # not in XSDB/HH4b; empty after the pT > 450 baseline
    "PT_20to30":    None,      # idem
    "PT_30to50":    None,      # idem
    "PT_50to80":    None,      # idem
    "PT_80to120":   None,      # idem
    "PT_120to170":  22980.0,
    "PT_170to300":  7763.0,
    "PT_300to470":  699.1,
    "PT_470to600":  68.24,
    "PT_600to800":  21.37,
    "PT_800to1000": 3.913,
    "PT_1000":      1.323,
}

# The bins that actually populate the SF measurement (leading-jet pT > 450 GeV).
# Everything below PT-170to300 produced an empty coffea in every period.
RELEVANT_BINS = [
    "PT_170to300", "PT_300to470", "PT_470to600",
    "PT_600to800", "PT_800to1000", "PT_1000",
]


def bin_label(key: str) -> str:
    """Normalise any of the naming conventions in play to a 'PT_<bin>' label.

    Accepts the framework infile key ('QCD_MuEnriched_PT_300to470'), the coffea
    filename tag ('PT_300to470'), the HH4b xsec key
    ('QCD_PT-300to470_MuEnrichedPt5'), the legacy DAS primary dataset name, and
    the 2024 v15 DAS name ('QCD_Bin-PT-300to470_Fil-MuEnriched_...').
    """
    m = re.search(r"PT[-_](\d+(?:to\d+)?)", key)
    if not m:
        raise ValueError(f"cannot extract a pT-bin label from {key!r}")
    return f"PT_{m.group(1)}"


def xsec(key: str) -> float:
    """Cross section in pb for any spelling of a QCD MuEnriched pT bin."""
    label = bin_label(key)
    if label not in XSEC_PB:
        raise KeyError(f"{key!r} -> {label!r} is not a known QCD MuEnriched pT bin")
    value = XSEC_PB[label]
    if value is None:
        raise KeyError(
            f"no published 13.6 TeV cross section for {label} "
            "(XSDB/HH4b only cover PT-120to170 and above). "
            "This bin is empty after the pT > 450 GeV SF baseline, so it should "
            "not be reaching the weighting step -- check the caller."
        )
    return value


def _bad_basenames(year, base_dir=None) -> set:
    """Basenames quarantined in bad_files.json for `year` (empty if absent)."""
    if base_dir is None:
        base_dir = os.path.dirname(os.path.abspath(__file__))
    path = os.path.join(base_dir, "bad_files.json")
    if not os.path.exists(path):
        return set()
    with open(path) as fh:
        return set(json.load(fh).get(str(year), {}))


def load_sumw(year, sumw_dir=None) -> dict:
    """Load the per-bin sum-of-genWeights written by compute_qcd_sumw.py.

    Returns {'PT_<bin>': {'sumw': float, 'nevents': int, 'nfiles': int, ...}}.
    """
    if sumw_dir is None:
        sumw_dir = os.path.dirname(os.path.abspath(__file__))
    # QCD_SUMW_SUFFIX=_v14 selects the private-NanoAODv14 sums (make_v14_qcdmu_infiles.py)
    path = os.path.join(sumw_dir, f"qcd_muenriched_sumw_{year}{os.environ.get('QCD_SUMW_SUFFIX', '')}.json")
    if not os.path.exists(path):
        raise FileNotFoundError(
            f"{path} not found -- run:\n"
            f"    ./shell coffeateam/coffea-almalinux9:2026.7.0-py3.12 "
            f"'python compute_qcd_sumw.py --year {year}'"
        )
    with open(path) as fh:
        payload = json.load(fh)
    return payload["bins"]


def bin_weights(year, bins=None, sumw_dir=None) -> dict:
    """Per-event MC weight xsec/sumw for each requested pT bin.

    `bins` is any iterable of bin keys/labels/filenames (default: RELEVANT_BINS).
    Bins with no entry in the sumw file are skipped with a warning rather than
    aborting, so a partially-computed sumw file still lets the rest merge.
    """
    sumw_table = load_sumw(year, sumw_dir=sumw_dir)
    labels = [bin_label(b) for b in (bins if bins is not None else RELEVANT_BINS)]

    # Files quarantined in bad_files.json never reach the processor, so their
    # generator weights must come back out of the denominator too -- otherwise
    # the bin is normalised to more events than were actually processed and its
    # yield is biased low.
    bad = _bad_basenames(year)

    weights = {}
    for label in labels:
        if label not in sumw_table:
            print(f"  WARN: no sumw entry for {label} in {year} sumw file -- skipping")
            continue
        rec = sumw_table[label]
        s = float(rec["sumw"])
        if bad:
            per_file = rec.get("per_file", {})
            dropped = [(u, v) for u, v in per_file.items()
                       if os.path.basename(u) in bad]
            if dropped:
                removed = sum(v[0] for v in (d[1] for d in dropped))
                s -= removed
                print(f"  {label}: excluded {len(dropped)} quarantined file(s) "
                      f"from sumw ({removed:.6g}, {removed / float(rec['sumw']):.3%})")
        if s <= 0:
            print(f"  WARN: sumw <= 0 for {label} -- skipping")
            continue
        weights[label] = xsec(label) / s
    return weights


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--year", help="print xsec/sumw weights for this period")
    args = ap.parse_args()

    print(f"{'bin':>14}  {'xsec [pb]':>12}")
    for label, value in XSEC_PB.items():
        print(f"{label:>14}  {('--' if value is None else f'{value:g}'):>12}")

    if args.year:
        print(f"\nPer-event weights (xsec / sumw) for {args.year}:")
        for label, w in bin_weights(args.year).items():
            print(f"{label:>14}  {w:.6e}")
