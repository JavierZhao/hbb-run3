"""Analyse the ref_trigger_study.py outputs (reviewer items 2, 6, 7).

Reads ref_trig_study/<year>/*.coffea and writes plain-text tables to
ref_trig_study/results/:

  validation.txt  -- job coverage, and the nominal SF this study reproduces
  item2_ref_plateau.txt -- SF vs offline muon pT cut; MC ref-trigger eff vs muon pT
  item6_correlation.txt -- alpha = eff(sig) eff(ref) / eff(sig AND ref), MC
  item7_era_sample.txt  -- per-era SFs; ttbar vs QCD against the same data

Conventions (identical to scale_factor_2d.py):
  window  450 <= leading-FatJet pT < 1000, 40 <= leading-FatJet mSD < 300
  regions on the candidate jet: fail score < WP; pass-bb score >= WP & Xbb > Xcc;
          pass-cc score >= WP & Xcc > Xbb
  nominal selection = (any reference trigger) & (offline muon pT > 25)
  efficiencies are sums of weights; uncertainties use the effective count of
  the denominator (mc_weights.binomial_inputs)

QCD weighting: genWeight is 1 in these samples, so each pT bin is normalised to
the events this study actually processed in that bin (sum of _n_input), not to
the full-dataset sumw. That stays exact even if some files were skipped.
"""
from __future__ import annotations

import glob
import os
import sys
from collections import defaultdict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
_argv, sys.argv = sys.argv, sys.argv[:1]
import scale_factor_2d as sf  # noqa: E402
sys.argv = _argv
import mc_weights  # noqa: E402
import qcd_muenriched_xsecs as qx  # noqa: E402
from coffea import util  # noqa: E402

YEARS = os.environ.get("RTS_YEARS", "2022,2022EE,2023,2023BPix,2024").split(",")
REGIONS = ["fail", "pass_bb", "pass_cc"]
COLS = ["lead_pt", "lead_msd", "cand_pt", "score", "xbb", "xcc", "mu_pt", "mu_tight",
        "ref_bits", "sig_bits", "weight"]
BASE = os.environ.get("RTS_BASE", "ref_trig_study")  # override for tests
# QCD pT bins to leave out of the stitched denominator, e.g. "PT_170to300"
# (dropped: a handful of surviving events carrying up to 9% of the weight).
DROP_QCD_BINS = {b for b in os.environ.get("DROP_QCD_BINS", "").split(",") if b}
OUT = os.path.join(BASE, os.environ.get("RTS_OUT", "results"))
N_BOOT = 200
RNG = np.random.default_rng(20260918)


# ----------------------------------------------------------------------------
# loading
# ----------------------------------------------------------------------------
def load_year(year):
    """{'data': {era: cols}, 'ttbar': cols, 'qcd': cols(weighted)} plus coverage."""
    per_ds = defaultdict(lambda: {c: [] for c in COLS})
    n_input = defaultdict(int)
    jobs = defaultdict(lambda: [0, 0])  # sample -> [found, expected]
    legs = None
    for f in sorted(glob.glob(os.path.join(BASE, year, "*.coffea"))):
        o = util.load(f)
        meta = o.get("__meta__", {})
        if meta.get("legs"):
            legs = meta["legs"]
        for ds, cols in o.items():
            if ds == "__meta__":
                continue
            n_input[ds] += int(cols.get("_n_input", 0))
            for c in COLS:
                per_ds[ds][c].append(np.asarray(cols.get(c, [])))
    # A job slice with no selected events stores empty float arrays, which would
    # promote the bitmask columns to float on concatenation -- restore dtypes.
    dtypes = {"ref_bits": np.int64, "sig_bits": np.int64, "mu_tight": bool}
    for ds in per_ds:
        per_ds[ds] = {c: (np.concatenate(v) if v else np.array([])).astype(dtypes.get(c, float))
                      for c, v in per_ds[ds].items()}

    out = {"data": defaultdict(lambda: {c: [] for c in COLS}), "ttbar": None, "qcd": None,
           "legs": legs, "n_input": dict(n_input)}
    qcd_parts = []
    for ds, cols in per_ds.items():
        if ds.startswith("QCD_MuEnriched_"):
            label = qx.bin_label(ds)
            if label in DROP_QCD_BINS:
                continue
            w = cols["weight"] * qx.xsec(label) / max(n_input[ds], 1)
            qcd_parts.append({**cols, "weight": w})
        elif ds.startswith("TT"):
            out["ttbar"] = cols
        else:
            era = sf._era_from_key(ds)
            for c in COLS:
                out["data"][era][c].append(cols[c])
    out["data"] = {e: {c: np.concatenate(v) for c, v in d.items()} for e, d in out["data"].items()}
    if qcd_parts:
        out["qcd"] = {c: np.concatenate([p[c] for p in qcd_parts]) for c in COLS}
    out["data_all"] = ({c: np.concatenate([d[c] for d in out["data"].values()]) for c in COLS}
                       if out["data"] else None)
    return out


def job_coverage():
    """(done, expected) per (year, sample) from the job list and output files."""
    exp = defaultdict(int)
    done = defaultdict(int)
    for line in open(os.environ.get("RTS_JOBS", "ref_trigger_study_jobs_all.txt")):
        y, s, _k, _sl, name = [x.strip() for x in line.split(",")]
        exp[(y, s)] += 1
        if os.path.exists(os.path.join(BASE, y, name + ".coffea")):
            done[(y, s)] += 1
    return {k: (done[k], exp[k]) for k in exp}


# ----------------------------------------------------------------------------
# selections and efficiencies
# ----------------------------------------------------------------------------
def region_mask(c, region):
    wp = sf.TXBB_WP
    if region == "fail":
        return c["score"] < wp
    if region == "pass_bb":
        return (c["score"] >= wp) & (c["xbb"] > c["xcc"])
    return (c["score"] >= wp) & (c["xcc"] > c["xbb"])


def window(c):
    return ((c["lead_pt"] >= 450) & (c["lead_pt"] < 1000)
            & (c["lead_msd"] >= 40) & (c["lead_msd"] < 300))


def ref_any(c):
    return c["ref_bits"] > 0


def or_mask(c, n_nominal):
    return (c["sig_bits"] & ((1 << n_nominal) - 1)) > 0


def leg_mask(c, i):
    return ((c["sig_bits"] >> i) & 1).astype(bool)


def eff(c, den, num):
    """(eff, err, k_b, n_b) with weighted sums and effective-count errors."""
    w = c["weight"]
    sw_b = w[den].sum()
    sw2_b = (w[den] ** 2).sum()
    sw_p = w[den & num].sum()
    k, n = mc_weights.binomial_inputs(np.array([sw_p]), np.array([sw_b]), np.array([sw2_b]))
    e, err = sf.binomial_eff_err(k, n)
    return float(e[0]), float(err[0]), k, n


def sf_of(d, m, dmask, mmask, dnum, mnum):
    """SF = eff_data / eff_MC with the production error propagation."""
    ed, erd, kd, nd = eff(d, dmask, dnum)
    em, erm, km, nm = eff(m, mmask, mnum)
    s, serr = sf.sf_err_from_counts(kd, nd, km, nm)
    return float(s[0]), float(serr[0]), ed, erd, em, erm, float(nd[0]), float(nm[0])


def fmt(x, e, n=4):
    return f"{x:.{n}f} +- {e:.{n}f}"


# ----------------------------------------------------------------------------
# item 2
# ----------------------------------------------------------------------------
MU_CUTS = [("pT>25 (nominal)", 25, False), ("pT>50", 50, False), ("pT>55", 55, False),
           ("pT>55, tight ID", 55, True)]


def item2(Y, lines):
    lines.append("ITEM 2 -- reference-trigger plateau\n")
    lines.append("(a) Combined-OR SF vs offline reference-muon requirement "
                 "(reference trigger required, as in production)\n")
    for mc in ["qcd", "ttbar"]:
        lines.append(f"  MC denominator: {mc}")
        hdr = f"  {'period':9s} {'region':8s}" + "".join(f" {lab:>22s}" for lab, _, _ in MU_CUTS) \
            + f" {'shift(55)':>10s}"
        lines.append(hdr)
        for y in YEARS:
            D, M = Y[y]["data_all"], Y[y][mc]
            if D is None or M is None:
                continue
            nn = len(sf.trigger_dict_periods[y])
            for r in REGIONS:
                row, vals = f"  {y:9s} {r:8s}", []
                for _lab, cut, tight in MU_CUTS:
                    def sel(c):
                        m = window(c) & region_mask(c, r) & ref_any(c) & (c["mu_pt"] > cut)
                        return m & c["mu_tight"].astype(bool) if tight else m
                    s, se, *_ = sf_of(D, M, sel(D), sel(M), or_mask(D, nn), or_mask(M, nn))
                    vals.append(s)
                    row += f" {fmt(s, se):>22s}"
                row += f" {vals[2] - vals[0]:+10.4f}"
                lines.append(row)
        lines.append("")

    lines.append("(b) MC reference-trigger efficiency vs offline muon pT "
                 "(baseline + window, all regions; no reference requirement)")
    edges = [25, 30, 40, 50, 55, 60, 100, 200, 1e9]
    names = ["25-30", "30-40", "40-50", "50-55", "55-60", "60-100", "100-200", ">200"]
    for mc in ["ttbar", "qcd"]:
        lines.append(f"  {mc}: {'period':9s}" + "".join(f" {n:>13s}" for n in names))
        for y in YEARS:
            M = Y[y][mc]
            if M is None:
                continue
            row = f"  {'':{len(mc)}s}  {y:9s}"
            for lo, hi in zip(edges[:-1], edges[1:]):
                m = window(M) & (M["mu_pt"] > lo) & (M["mu_pt"] <= hi)
                if m.sum() < 20:
                    row += f" {'--':>13s}"
                    continue
                e, er, *_ = eff(M, m, ref_any(M))
                row += f" {fmt(e, er, 3):>13s}"
            lines.append(row)
    lines.append("")


# ----------------------------------------------------------------------------
# item 6
# ----------------------------------------------------------------------------
def alpha(c, den, sig, ref):
    """alpha = eff(sig) eff(ref) / eff(sig & ref) and its bootstrap error.

    alpha = 1 for independent triggers. eff(sig | ref) / eff(sig) = 1/alpha is
    the bias factor on the probed efficiency from using `ref` as reference.
    """
    w = c["weight"][den]
    s, r = sig[den], ref[den]

    def a(wt):
        tot = wt.sum()
        es, er, eb = (wt * s).sum() / tot, (wt * r).sum() / tot, (wt * (s & r)).sum() / tot
        return es * er / eb if eb > 0 else np.nan

    central = a(w)
    reps = np.array([a(w * RNG.poisson(1.0, size=len(w))) for _ in range(N_BOOT)])
    return central, float(np.nanstd(reps)), float(w.sum() ** 2 / (w ** 2).sum())


def item6(Y, lines):
    lines.append("ITEM 6 -- correlation between reference and signal triggers (MC)\n")
    lines.append("alpha = eff(sig) * eff(ref) / eff(sig AND ref), baseline + window, "
                 "no reference requirement.")
    lines.append("alpha = 1: independent. |1 - alpha| is the relative bias on the "
                 "probed efficiency.")
    lines.append(f"Errors: Poisson bootstrap, {N_BOOT} replicas.\n")
    for mc in ["ttbar", "qcd"]:
        lines.append(f"MC: {mc}")
        for y in YEARS:
            M = Y[y][mc]
            legs = Y[y]["legs"]
            if M is None or not legs:
                continue
            nn = len(sf.trigger_dict_periods[y])
            lines.append(f"  {y}")
            names = ["Combined OR"] + legs[:nn]
            lines.append(f"    {'region':8s} {'muon':>7s}  " + "  ".join(f"{n[:26]:>26s}" for n in names))
            for r in REGIONS:
                for mulab, cut in [("pT>25", 25), ("pT>55", 55)]:
                    den = window(M) & region_mask(M, r) & (M["mu_pt"] > cut)
                    if den.sum() < 50:
                        continue
                    row = f"    {r:8s} {mulab:>7s}  "
                    sigs = [or_mask(M, nn)] + [leg_mask(M, i) for i in range(nn)]
                    cells = []
                    for sg in sigs:
                        a, ae, _neff = alpha(M, den, sg, ref_any(M))
                        cells.append(f"{a:.4f} +- {ae:.4f}")
                    lines.append(row + "  ".join(f"{x:>26s}" for x in cells))
        lines.append("")


# ----------------------------------------------------------------------------
# item 7
# ----------------------------------------------------------------------------
def item7(Y, lines):
    lines.append("ITEM 7 -- era and sample dependence "
                 "(golden-JSON lumimask applied; nominal selection)\n")
    lines.append("(a) Integrated Combined-OR SF, QCD vs ttbar against the SAME data")
    lines.append(f"  {'period':9s} {'region':8s} {'SF (QCD)':>18s} {'SF (ttbar)':>18s} "
                 f"{'QCD-ttbar':>10s} {'rel.':>7s}")
    sample_rows = []
    for y in YEARS:
        D = Y[y]["data_all"]
        if D is None or Y[y]["qcd"] is None or Y[y]["ttbar"] is None:
            continue
        nn = len(sf.trigger_dict_periods[y])
        for r in REGIONS:
            def sel(c):
                return window(c) & region_mask(c, r) & ref_any(c) & (c["mu_pt"] > 25)
            sq, sqe, *_ = sf_of(D, Y[y]["qcd"], sel(D), sel(Y[y]["qcd"]),
                                or_mask(D, nn), or_mask(Y[y]["qcd"], nn))
            st, ste, *_ = sf_of(D, Y[y]["ttbar"], sel(D), sel(Y[y]["ttbar"]),
                                or_mask(D, nn), or_mask(Y[y]["ttbar"], nn))
            sample_rows.append((y, r, sq, st))
            lines.append(f"  {y:9s} {r:8s} {fmt(sq, sqe):>18s} {fmt(st, ste):>18s} "
                         f"{sq - st:+10.4f} {100 * (sq / st - 1):+6.1f}%")
    lines.append("")

    lines.append("(b) Per-era Combined-OR SF. Error = data-only (MC is common to all eras"
                 " of a year).")
    lines.append("    chi2/ndf tests per-era consistency with the integrated SF using"
                 " data-only errors.")
    for mc in ["qcd", "ttbar"]:
        lines.append(f"  MC denominator: {mc}")
        for y in YEARS:
            D, M = Y[y]["data"], Y[y][mc]
            if not D or M is None:
                continue
            nn = len(sf.trigger_dict_periods[y])
            for r in REGIONS:
                def sel(c):
                    return window(c) & region_mask(c, r) & ref_any(c) & (c["mu_pt"] > 25)
                em, emerr, *_ = eff(M, sel(M), or_mask(M, nn))
                Dall = Y[y]["data_all"]
                eall, _, *_ = eff(Dall, sel(Dall), or_mask(Dall, nn))
                s_int = eall / em
                cells, sfs, errs = [], [], []
                for era in sorted(D):
                    c = D[era]
                    m = sel(c)
                    if m.sum() < 20:
                        continue
                    e, er, *_ = eff(c, m, or_mask(c, nn))
                    s, se = e / em, er / em
                    sfs.append(s)
                    errs.append(se)
                    cells.append(f"{era}: {fmt(s, se)}")
                if not sfs:
                    continue
                sfs, errs = np.array(sfs), np.array(errs)
                chi2 = float((((sfs - s_int) / np.where(errs > 0, errs, np.inf)) ** 2).sum())
                ndf = len(sfs) - 1
                spread = sfs.max() - sfs.min()
                maxdev = np.abs(sfs - s_int).max()
                lines.append(f"    {y:9s} {r:8s} integrated {s_int:.4f} (MC eff error "
                             f"+-{emerr / em * s_int:.4f}, common)")
                for i in range(0, len(cells), 3):
                    lines.append("        " + "   ".join(cells[i:i + 3]))
                lines.append(f"        spread {spread:.4f}  max|era - integrated| {maxdev:.4f}"
                             f"  chi2/ndf {chi2:.1f}/{ndf}")
        lines.append("")


# ----------------------------------------------------------------------------
def main():
    os.makedirs(OUT, exist_ok=True)
    cov = job_coverage()
    Y = {}
    for y in YEARS:
        print(f"loading {y} ...", flush=True)
        Y[y] = load_year(y)

    v = ["VALIDATION\n", "Job coverage (output files found / jobs):"]
    for (y, s), (dn, ex) in sorted(cov.items()):
        v.append(f"  {y:9s} {s:6s} {dn:4d} / {ex:4d}{'' if dn == ex else '   INCOMPLETE'}")
    v.append("\nQCD bins: events processed by this study vs the dataset (sumw json):")
    for y in YEARS:
        try:
            table = qx.load_sumw(y)
        except FileNotFoundError:
            continue
        for ds, n in sorted(Y[y]["n_input"].items()):
            if not ds.startswith("QCD_"):
                continue
            tot = table.get(qx.bin_label(ds), {}).get("nevents", 0)
            v.append(f"  {y:9s} {ds:30s} {n:>11d} / {tot:>11d}  ({100 * n / max(tot, 1):5.1f}%)")
    open(os.path.join(OUT, "validation.txt"), "w").write("\n".join(v) + "\n")

    for name, fn in [("item2_ref_plateau.txt", item2), ("item6_correlation.txt", item6),
                     ("item7_era_sample.txt", item7)]:
        lines = []
        fn(Y, lines)
        open(os.path.join(OUT, name), "w").write("\n".join(lines) + "\n")
        print(f"wrote {os.path.join(OUT, name)}", flush=True)


if __name__ == "__main__":
    main()
