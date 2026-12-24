"""Which region definition gives more internally-uniform scale factors?

Compares the two ways of splitting the sample into three categories:

  TXbbcc scheme (the AN)   fail / pass-bb / pass-cc, split at TXbbcc = 0.82
  TXbb scheme (proposed)   TXbb < 0.4 / 0.4-0.6 / >= 0.6

A region is only well described by the single SF quoted for it if the SF is
flat across the region. So for both schemes the *same* measurement is made:
inside each region, bin the events in TXbb (common 0.1-wide bins) and look at
how much the SF moves across those bins.

Two dispersion measures are reported, because they fail in opposite ways:

  max-min   the full range. Simple, but grows mechanically with the number of
            populated bins, which favours the narrower TXbb regions unfairly.
  wRMS      event-weighted RMS of the per-bin SF about the region's own
            integrated SF. Weighting by occupancy stops a thin edge bin from
            dominating, and it does not grow with bin count.

TXbb is the binning variable for both schemes because it is what drives the
trigger response (the b-tagged legs of the OR); using each scheme's own
defining score instead would not be comparable between them.

Usage (in the coffea apptainer):
    python3 compare_region_uniformity.py --years 2024
    python3 compare_region_uniformity.py            # all five
"""
from __future__ import annotations

import argparse
import contextlib
import csv
import io
import os

import numpy as np

import txbb_study as t
import scale_factor_2d as sfm

BINS = np.array([0, .1, .2, .3, .4, .5, .6, .7, .8, .9, 1.0 + 1e-9])
WINDOWS = [(450, 1000, "nominal >=450"), (350, 450, "350-450")]
MIN_EVENTS = 20

SCHEMES = {
    "TXbbcc (AN)": [("fail", "fail"), ("pass_bb", "pass-bb"), ("pass_cc", "pass-cc")],
    "TXbb": [("lt04", "TXbb<0.4"), ("04to06", "0.4-0.6"), ("ge06", "TXbb>=0.6")],
}


def mask_for(d, region):
    wp = sfm.TXBB_WP
    if region == "fail":
        return d["bbcc"] < wp
    if region == "pass_bb":
        return (d["bbcc"] >= wp) & (d["bb"] > d["cc"])
    if region == "pass_cc":
        return (d["bbcc"] >= wp) & (d["cc"] > d["bb"])
    if region == "lt04":
        return d["bb"] < 0.4
    if region == "04to06":
        return (d["bb"] >= 0.4) & (d["bb"] < 0.6)
    return d["bb"] >= 0.6


def _sel(d, region, lo, hi):
    return (mask_for(d, region)
            & (d["msd"] >= t.MSD_LO) & (d["msd"] < t.MSD_HI)
            & (d["pt"] >= lo) & (d["pt"] < hi))


def region_numbers(S, region, lo, hi):
    """Integrated SF plus the per-TXbb-bin SFs and their occupancies."""
    out = {}
    for key in ("data", "ttbar"):
        s = S[key]
        mb, mp = _sel(s.b, region, lo, hi), _sel(s.p, region, lo, hi)
        wb = s.b["w"][mb]
        out[key] = (
            np.histogram(s.p["bb"][mp], BINS, weights=s.p["w"][mp])[0],
            np.histogram(s.b["bb"][mb], BINS, weights=wb)[0],
            np.histogram(s.b["bb"][mb], BINS, weights=wb ** 2)[0],
            np.array([s.p["w"][mp].sum()]), np.array([wb.sum()]),
            np.array([(wb ** 2).sum()]),
        )
    d, m = out["data"], out["ttbar"]
    sf_bins, _ = t.scale_factor((d[0], d[1], d[2]), (m[0], m[1], m[2]))
    sf_int, _ = t.scale_factor((d[3], d[4], d[5]), (m[3], m[4], m[5]))
    ok = (d[1] >= MIN_EVENTS) & (m[1] >= 5) & np.isfinite(sf_bins)
    return float(sf_int[0]), sf_bins, d[1], ok


def dispersion(sf_int, sf_bins, n_bins, ok):
    if ok.sum() < 2:
        return None
    v, w = sf_bins[ok], n_bins[ok]
    wrms = float(np.sqrt(np.sum(w * (v - sf_int) ** 2) / np.sum(w)))
    return dict(nbins=int(ok.sum()), lo=float(v.min()), hi=float(v.max()),
                rng=float(v.max() - v.min()), wrms=wrms)


def neutral_dispersion(S, region, lo, hi, bb_edges, cc_edges):
    """Within-region SF dispersion over a 2D (TXbb, TXcc) grid.

    Binning in TXbb alone is not neutral: it is exactly the variable the TXbb
    scheme cuts on, so that scheme is uniform in it by construction. A 2D grid
    of the tagger plane is defined by neither scheme, so both are measured on
    the same footing.
    """
    per = {}
    for key in ("data", "ttbar"):
        s = S[key]
        mb, mp = _sel(s.b, region, lo, hi), _sel(s.p, region, lo, hi)
        wb = s.b["w"][mb]
        E = [np.asarray(bb_edges, float), np.asarray(cc_edges, float)]
        sb, _, _ = np.histogram2d(s.b["bb"][mb], s.b["cc"][mb], bins=E, weights=wb)
        s2b, _, _ = np.histogram2d(s.b["bb"][mb], s.b["cc"][mb], bins=E, weights=wb ** 2)
        sp, _, _ = np.histogram2d(s.p["bb"][mp], s.p["cc"][mp], bins=E,
                                  weights=s.p["w"][mp])
        per[key] = (sp.ravel(), sb.ravel(), s2b.ravel())
        if key == "data":
            tot = (np.array([s.p["w"][mp].sum()]), np.array([wb.sum()]),
                   np.array([(wb ** 2).sum()]))
            d_tot = tot
        else:
            m_tot = (np.array([s.p["w"][mp].sum()]), np.array([wb.sum()]),
                     np.array([(wb ** 2).sum()]))
    sf_cells, _ = t.scale_factor(per["data"], per["ttbar"])
    sf_int, _ = t.scale_factor(d_tot, m_tot)
    n = per["data"][1]
    ok = (n >= MIN_EVENTS) & (per["ttbar"][1] >= 5) & np.isfinite(sf_cells)
    if ok.sum() < 2:
        return None
    v, w = sf_cells[ok], n[ok]
    return dict(ncells=int(ok.sum()),
                wrms=float(np.sqrt(np.sum(w * (v - sf_int[0]) ** 2) / np.sum(w))),
                rng=float(v.max() - v.min()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--years", default=",".join(t.YEARS))
    ap.add_argument("--out", default="figures_txbb_study/region_uniformity.csv")
    a = ap.parse_args()
    years = [y.strip() for y in a.years.split(",") if y.strip()]

    rows = []
    for year in years:
        with contextlib.redirect_stdout(io.StringIO()):
            S, _ = t.load_year(year, t.HERE, False)
        if S is None:
            print(f"[{year}] incomplete -- skip")
            continue
        for lo, hi, wlab in WINDOWS:
            print(f"\n=== {year}   pT {wlab} ===")
            print(f"{'scheme':<13}{'region':<11}{'SF':>8}{'bins':>6}"
                  f"{'SF range':>17}{'max-min':>9}{'wRMS':>8}")
            for sname, regs in SCHEMES.items():
                for rkey, rlab in regs:
                    sf_int, sf_bins, nb, ok = region_numbers(S, rkey, lo, hi)
                    d = dispersion(sf_int, sf_bins, nb, ok)
                    if d is None:
                        print(f"{sname:<13}{rlab:<11}{sf_int:>8.3f}   (too few populated bins)")
                        continue
                    rows.append(dict(year=year, window=wlab, scheme=sname, region=rlab,
                                     sf=sf_int, **d))
                    rng_txt = f"[{d['lo']:.3f}, {d['hi']:.3f}]"
                    print(f"{sname:<13}{rlab:<11}{sf_int:>8.3f}{d['nbins']:>6}"
                          f"{rng_txt:>17}{d['rng']:>9.3f}{d['wrms']:>8.3f}")

    if rows:
        os.makedirs(os.path.dirname(a.out), exist_ok=True)
        with open(a.out, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
        print(f"\nCSV -> {a.out}")
        for wlab in [x[2] for x in WINDOWS]:
            print(f"\nmean over years/regions, pT {wlab}:")
            for sname in SCHEMES:
                sub = [r for r in rows if r["scheme"] == sname and r["window"] == wlab]
                if sub:
                    print(f"  {sname:<13} max-min {np.mean([r['rng'] for r in sub]):.3f}"
                          f"   wRMS {np.mean([r['wrms'] for r in sub]):.3f}"
                          f"   (worst wRMS {max(r['wrms'] for r in sub):.3f})")

    # neutral cross-check: same dispersion measured on a (TXbb, TXcc) grid that
    # neither scheme is defined by
    BB = [0, 0.4, 0.6, 0.8, 1.0001]
    CC = [0, 0.4, 0.6, 0.8, 1.0001]
    print("\n--- neutral check: dispersion over a (TXbb, TXcc) grid ---")
    for lo, hi, wlab in WINDOWS:
        agg = {}
        for year in years:
            with contextlib.redirect_stdout(io.StringIO()):
                S, _ = t.load_year(year, t.HERE, False)
            if S is None:
                continue
            for sname, regs in SCHEMES.items():
                for rkey, _ in regs:
                    r = neutral_dispersion(S, rkey, lo, hi, BB, CC)
                    if r:
                        agg.setdefault(sname, []).append(r)
        print(f"  pT {wlab}:")
        for sname in SCHEMES:
            v = agg.get(sname, [])
            if v:
                print(f"    {sname:<13} wRMS {np.mean([x['wrms'] for x in v]):.3f}"
                      f"   max-min {np.mean([x['rng'] for x in v]):.3f}"
                      f"   (mean {np.mean([x['ncells'] for x in v]):.1f} cells)")


if __name__ == "__main__":
    main()
