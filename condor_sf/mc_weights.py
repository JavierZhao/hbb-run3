"""Per-event MC weight plumbing for the coffea outputs of scale_factor_2d.py.

Background
----------
ScaleFactor2DProcessor stores bare per-event arrays (x / y / score for the
denominator, pass_x / pass_y / pass_score for each numerator). Nothing was
weighted, which is fine for a single dataset -- a common factor cancels in the
data/MC efficiency ratio -- but *not* for the pT-binned QCD MuEnriched sample,
where each pT bin is a separate dataset that must enter with its own
xsec / sum-of-genWeights before the bins are summed.

merge_sf_2d_qcd_ptbin.py now injects a per-event weight array alongside every
value array ('w' next to 'x', 'pass_w' next to 'pass_x'). This module is the
single place that reads them back out, so every consumer -- the 2D SF, the 1D
projections, the per-trigger CSVs, the kinematic overlays -- weights the same
way, and so that an *older* unweighted coffea still works untouched
(weights_for returns None and callers fall back to plain counts).

Weighted statistical uncertainties
----------------------------------
With per-event weights a bin's content is sumw, not a count, so a binomial
error on the raw entry count would be wrong. The efficiency is still the ratio
of sums of weights,

    eff = sumw_pass / sumw_base

but its uncertainty must be driven by the *effective* number of entries behind
the denominator,

    n_eff = (sumw_base)^2 / (sumw2_base)        [ == the plain count if all w = 1 ]

giving sigma(eff) = sqrt(eff (1 - eff) / n_eff).

Do NOT feed (eff_counts(pass), eff_counts(base)) into a binomial formula: their
ratio is not the efficiency -- for a sample dominated by one weight it tends to
1 regardless of eff, which silently collapses the error bar to zero.

binomial_inputs() is the safe interface. It returns a (k, n) pair chosen so that
k / n reproduces the true weighted efficiency *and* n carries the effective
statistics, so the existing unweighted binomial_eff_err / sf_err_from_counts
helpers can be used unchanged.
"""
from __future__ import annotations

import numpy as np

# Key naming: denominator leaves carry 'w', numerator leaves carry 'pass_w'.
DEN_WEIGHT_KEY = "w"
NUM_WEIGHT_KEY = "pass_w"

# Metadata block merge_sf_2d_qcd_ptbin.py drops at the top level of the merged
# MC output, recording exactly which xsec/sumw went into each pT bin.
META_KEY = "__mcweights__"


def weights_for(leaf, value_array, weight_key):
    """Per-event weights aligned with `value_array`, or None if unweighted.

    `leaf` is the accumulator dict holding the value arrays (e.g.
    output['Baseline']['pt_vs_msd']). A length mismatch is treated as "not
    weighted" plus a loud warning rather than a crash, so a half-migrated set of
    coffea files degrades to the old behaviour instead of producing silently
    wrong numbers.
    """
    if not isinstance(leaf, dict):
        return None
    w = leaf.get(weight_key)
    if w is None:
        return None
    w = np.asarray(w, dtype=float)
    n = len(value_array)
    if w.size != n:
        print(f"  WARN: {weight_key} has {w.size} entries but the value array has "
              f"{n} -- ignoring weights for this leaf")
        return None
    return w


def den_weights(leaf, value_array):
    """Weights for a Baseline (denominator) leaf."""
    return weights_for(leaf, value_array, DEN_WEIGHT_KEY)


def num_weights(leaf, value_array):
    """Weights for a Numerator / AugmentedNumerator / PerTrigger leaf."""
    return weights_for(leaf, value_array, NUM_WEIGHT_KEY)


def apply_mask(weights, mask):
    """Apply the same boolean mask to a (possibly None) weight array."""
    return None if weights is None else weights[mask]


def hist1d(values, bins, weights=None):
    """(sumw, sumw2) for a 1D histogram. sumw2 == sumw when unweighted."""
    sumw, _ = np.histogram(values, bins=bins, weights=weights)
    if weights is None:
        return sumw.astype(float), sumw.astype(float)
    sumw2, _ = np.histogram(values, bins=bins, weights=weights ** 2)
    return sumw, sumw2


def hist2d(x, y, bins, weights=None):
    """(sumw, sumw2, xedges, yedges) for a 2D histogram."""
    sumw, xedges, yedges = np.histogram2d(x, y, bins=bins, weights=weights)
    if weights is None:
        return sumw.astype(float), sumw.astype(float), xedges, yedges
    sumw2, _, _ = np.histogram2d(x, y, bins=bins, weights=weights ** 2)
    return sumw, sumw2, xedges, yedges


def eff_counts(sumw, sumw2):
    """Effective entry count (sumw)^2 / (sumw^2) for binomial error formulas.

    Returns 0 where sumw2 == 0 (empty bin). Identical to sumw for unit weights.
    """
    sumw = np.asarray(sumw, dtype=float)
    sumw2 = np.asarray(sumw2, dtype=float)
    return np.divide(
        sumw ** 2, sumw2,
        out=np.zeros_like(sumw, dtype=float),
        where=sumw2 > 0,
    )


def binomial_inputs(sumw_pass, sumw_base, sumw2_base):
    """(k, n) reproducing the weighted efficiency with effective statistics.

    n = (sumw_base)^2 / sumw2_base is the effective entry count of the
    denominator; k = sumw_pass * (n / sumw_base) keeps k / n == the true
    efficiency sumw_pass / sumw_base. Feed the pair to binomial_eff_err() or
    sf_err_from_counts() and both the value and the uncertainty come out right.

    With unit weights n == sumw_base and k == sumw_pass, so unweighted results
    are unchanged.
    """
    sumw_pass = np.asarray(sumw_pass, dtype=float)
    sumw_base = np.asarray(sumw_base, dtype=float)
    n_eff = eff_counts(sumw_base, sumw2_base)
    scale = np.divide(
        n_eff, sumw_base,
        out=np.zeros_like(n_eff, dtype=float),
        where=sumw_base > 0,
    )
    return sumw_pass * scale, n_eff


def sum_in_mask(values, mask, weights=None):
    """(sumw, sumw2) of the entries selected by `mask`. Used by the CSV paths."""
    if weights is None:
        n = float(np.count_nonzero(mask))
        return n, n
    w = weights[mask]
    return float(w.sum()), float((w ** 2).sum())


def describe(output):
    """One-line summary of the weight provenance stored in a merged MC output."""
    meta = output.get(META_KEY) if isinstance(output, dict) else None
    if not meta:
        return "unweighted (no __mcweights__ block)"
    bins = meta.get("bins", {})
    return (f"weighted: {len(bins)} pT bin(s), "
            f"xsec source {meta.get('xsec_source', '?')}, "
            f"norm scale {meta.get('norm_scale', 1.0):.6g}")
