"""TXbb-binned trigger study: turn-ons, and QCD vs ttbar with TXbb regions.

Input: the inclusive `_txbb` production (submit_txbb_study.sh) -- baseline
pT >= 350 GeV, no fail/pass cut, TXbb = Xbb/(Xbb+QCD) of the candidate jet
stored per event. The candidate is still the argmax-TXbbcc jet, so the event
population is exactly fail U pass_bb U pass_cc; only the binning changes.

1. Turn-ons in TXbb (the TXbbcc versions are fail_score_pt_study.py):
     (a) efficiency vs pT, one curve per TXbb region
     (b) efficiency vs TXbb, one curve per pT slice
     (c) the (TXbb, pT) surface: data eff, MC eff, SF
   Denominator: ttbar, the AN reference.

2. Regions redefined as TXbb < 0.4 / 0.4-0.6 / >= 0.6. Combined-OR SF per
   region (pT 450-1000, mSD 40-300) with four MC denominators:
       ttbar | QCD unweighted | QCD weighted, all bins | QCD weighted, no PT_170to300

   The data side is common to all four, so SF_QCD / SF_ttbar = eff_ttbar / eff_QCD
   exactly: the comparison is between MC efficiencies alone and its uncertainty
   is the MC-only one. Folding the data error into both SFs and comparing them
   as if independent would count a fully correlated term twice and understate
   the tension. The pull reported here is (R - 1) / sigma_R with R that ratio.

All uncertainties use the effective entry count (sum w)^2 / sum w^2 through
mc_weights.binomial_inputs, the same as the SF pipeline.

Usage:
    python3 txbb_study.py --outdir figures_txbb_study
    python3 txbb_study.py --years 2022 --root /path/with/sf_2d_2022/output --allow-partial
"""
from __future__ import annotations

import argparse
import contextlib
import csv
import glob
import io
import json
import math
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from coffea import util  # noqa: E402
import scale_factor_2d as sf  # noqa: E402
import mc_weights  # noqa: E402
import qcd_muenriched_xsecs as qx  # noqa: E402
from plot_style import use_compact  # noqa: E402

use_compact()

VAR = "pt_vs_msd"
TAG = "_txbb"
YEARS = ["2022", "2022EE", "2023", "2023BPix", "2024"]
# (key, legend label, short axis label, lo, hi)
REGIONS = [("lt04", r"TX$_{bb}$ < 0.4", "<0.4", 0.0, 0.4),
           ("04to06", r"0.4 $\leq$ TX$_{bb}$ < 0.6", "0.4-0.6", 0.4, 0.6),
           ("ge06", r"TX$_{bb}$ $\geq$ 0.6", r"$\geq$0.6", 0.6, np.inf)]
PT_BINS = np.array([350, 375, 400, 425, 450, 475, 500, 550, 600, 700, 1000], float)
PT_SLICES = [(350, 400), (400, 450), (450, 500), (500, 600), (600, 1000)]
TXBB_BINS = np.array([0, .1, .2, .3, .4, .5, .6, .7, .8, .9, 1.0 + 1e-9])
MSD_LO, MSD_HI = sf.MSD_MIN_AN, sf.MSD_MAX_AN
PT_LO, PT_HI = sf.PT_MIN_AN, sf.PT_MAX_AN
QCD_BINS = ["PT_120to170", "PT_170to300", "PT_300to470", "PT_470to600",
            "PT_600to800", "PT_800to1000", "PT_1000"]
VARIANTS = [("unw", "QCD unweighted", "tab:blue"),
            ("wall", "QCD weighted, all bins", "tab:red"),
            ("no170", "QCD weighted, no PT_170to300", "tab:green")]
BATCH_SIZE = 100


# --------------------------------------------------------------------------
# loading
# --------------------------------------------------------------------------
class Sample:
    """Per-event columns (pt, msd, bb, w) of the denominator `b` and the
    trigger-OR numerator `p`."""

    # bbcc/cc are carried so the AN regions (fail / pass_bb / pass_cc) can be
    # rebuilt offline: fail = TXbbcc < WP, pass_bb/cc = TXbbcc >= WP with
    # Xbb>Xcc or Xcc>Xbb. score_bb > score_cc is equivalent to Xbb > Xcc for
    # both taggers, so the single-flavour scores suffice for the bb/cc split.
    KEYS = ("pt", "msd", "bb", "cc", "bbcc", "w")

    def __init__(self, b, p):
        self.b, self.p = b, p

    @classmethod
    def from_output(cls, out, path):
        base, num = out["Baseline"][VAR], out["Numerator"][VAR]
        if "score_bb" not in base:
            sys.exit(f"{path} has no 'score_bb' -- not a _txbb production")
        b = dict(pt=np.asarray(base["y"], float), msd=np.asarray(base["x"], float),
                 bb=np.asarray(base["score_bb"], float),
                 cc=np.asarray(base["score_cc"], float),
                 bbcc=np.asarray(base["score"], float))
        p = dict(pt=np.asarray(num["pass_y"], float), msd=np.asarray(num["pass_x"], float),
                 bb=np.asarray(num["pass_score_bb"], float),
                 cc=np.asarray(num["pass_score_cc"], float),
                 bbcc=np.asarray(num["pass_score"], float))
        b["w"], p["w"] = np.ones(len(b["pt"])), np.ones(len(p["pt"]))
        return cls(b, p)

    @classmethod
    def concat(cls, parts):
        parts = [s for s in parts if s is not None]
        if not parts:
            return None
        return cls({k: np.concatenate([s.b[k] for s in parts]) for k in cls.KEYS},
                   {k: np.concatenate([s.p[k] for s in parts]) for k in cls.KEYS})

    def scaled(self, w):
        b, p = dict(self.b), dict(self.p)
        b["w"], p["w"] = self.b["w"] * w, self.p["w"] * w
        return Sample(b, p)


def _load(paths):
    return Sample.concat([Sample.from_output(util.load(p), p) for p in paths])


def _json_len(path, key=None):
    with open(path) as fh:
        d = json.load(fh)
    return {k: len(v) for k, v in d.items()} if key is None else len(d.get(key, []))


# Mirrors muon_keys_by_period in scale_factor_2d.py (defined inside its CLI
# block, so not importable). The MuonData JSONs carry more keys than the
# processor reads -- e.g. SingleMuon_Run2022C and the 2023C v1/v2 re-recos that
# lack PNetBB0p06 -- and batches for those fail by design ("matched none").
MUON_KEYS = {
    "2022": ["Muon_Run2022C", "Muon_Run2022D"],
    "2022EE": ["Muon_Run2022E", "Muon_Run2022F", "Muon_Run2022G"],
    "2023": ["Muon0_Run2023C-v3", "Muon0_Run2023C-v4", "Muon1_Run2023C-v3", "Muon1_Run2023C-v4"],
    "2023BPix": ["Muon0_Run2023D-v1", "Muon0_Run2023D-v2", "Muon1_Run2023D-v1", "Muon1_Run2023D-v2"],
    "2024": [f"Muon0_Run2024{e}" for e in "CDEFGHI"] + [f"Muon1_Run2024{e}" for e in "CDEFGI"],
}


def expected_batches(year):
    """Batch counts the submit scripts produce, for a completeness check."""
    inf = os.path.join(HERE, "infiles", year)
    counts = _json_len(os.path.join(inf, f"{year}_MuonData.json"))
    data = sum(math.ceil(counts.get(k, 0) / BATCH_SIZE) for k in MUON_KEYS[year])
    tt = math.ceil(_json_len(os.path.join(inf, f"{year}_ttbar.json"), "TTtoLNu2Q") / BATCH_SIZE)
    qcd_counts = _json_len(os.path.join(inf, f"{year}_QCD_MuEnriched.json"))
    qcd = {b: math.ceil(qcd_counts.get(f"QCD_MuEnriched_{b}", 0) / BATCH_SIZE) for b in QCD_BINS}
    return data, tt, qcd


def load_year(year, root, allow_partial):
    out = os.path.join(root, f"sf_2d_{year}", "output")
    pre = os.path.join(out, f"sf_2d_{year}_Inclusive_inclusive_")
    # `_per_era.coffea` siblings of the data batches are excluded by the glob.
    f_data = sorted(p for k in MUON_KEYS[year]
                    for p in glob.glob(f"{pre}ttbar{TAG}_{k}_b[0-9][0-9]_data.coffea"))
    f_tt = sorted(glob.glob(f"{pre}ttbar{TAG}_mc_b[0-9][0-9]_mc.coffea"))
    f_qcd = {b: sorted(glob.glob(f"{pre}qcd_muenriched{TAG}_{b}_b[0-9][0-9]_mc.coffea"))
             for b in QCD_BINS}

    e_data, e_tt, e_qcd = expected_batches(year)
    missing = []
    if len(f_data) != e_data:
        missing.append(f"data {len(f_data)}/{e_data}")
    if len(f_tt) != e_tt:
        missing.append(f"ttbar {len(f_tt)}/{e_tt}")
    for b in QCD_BINS:
        if len(f_qcd[b]) != e_qcd[b]:
            missing.append(f"{b} {len(f_qcd[b])}/{e_qcd[b]}")
    status = "complete" if not missing else "INCOMPLETE: " + ", ".join(missing)
    print(f"[{year}] batches {status}")
    if missing and not allow_partial:
        return None, status
    if not f_data or not f_tt:
        return None, status
    qcd = {b: _load(f_qcd[b]) for b in QCD_BINS if f_qcd[b]}
    return dict(data=_load(f_data), ttbar=_load(f_tt), qcd=qcd), status


def qcd_variant(qcd, year, variant):
    """(Sample, bins left out for lack of a weight) for one MC treatment."""
    if variant == "unw":
        return Sample.concat(list(qcd.values())), []
    with contextlib.redirect_stdout(io.StringIO()):
        raw = qx.bin_weights(year, bins=list(qcd))
    parts, unweightable = [], []
    for b, s in qcd.items():
        if variant == "no170" and b == "PT_170to300":
            continue
        if b not in raw:
            unweightable.append(b)
            continue
        parts.append(s.scaled(raw[b]))
    return Sample.concat(parts), unweightable


# --------------------------------------------------------------------------
# efficiencies
# --------------------------------------------------------------------------
def _sel(d, pt=(PT_LO, PT_HI), bb=None):
    m = (d["msd"] >= MSD_LO) & (d["msd"] < MSD_HI) & (d["pt"] >= pt[0]) & (d["pt"] < pt[1])
    if bb is not None:
        m &= (d["bb"] >= bb[0]) & (d["bb"] < bb[1])
    return m


def sums(s, **cut):
    """(sumw_pass, sumw_base, sumw2_base) inside a cut."""
    mb, mp = _sel(s.b, **cut), _sel(s.p, **cut)
    wb = s.b["w"][mb]
    return (np.array([s.p["w"][mp].sum()]), np.array([wb.sum()]), np.array([(wb ** 2).sum()]))


def binned(s, axis, edges, **cut):
    """Per-bin (sumw_pass, sumw_base, sumw2_base) along 'pt' or 'bb'."""
    mb, mp = _sel(s.b, **cut), _sel(s.p, **cut)
    wb = s.b["w"][mb]
    sb, _ = np.histogram(s.b[axis][mb], edges, weights=wb)
    s2b, _ = np.histogram(s.b[axis][mb], edges, weights=wb ** 2)
    sp, _ = np.histogram(s.p[axis][mp], edges, weights=s.p["w"][mp])
    return sp, sb, s2b


def eff(sp, sb, s2b):
    """(eff, err, k_eff, n_eff) with the effective-count binomial error."""
    k, n = mc_weights.binomial_inputs(sp, sb, s2b)
    e, err = sf.binomial_eff_err(k, n)
    return e, err, k, n


def scale_factor(d_sums, m_sums):
    _, _, kd, nd = eff(*d_sums)
    _, _, km, nm = eff(*m_sums)
    return sf.sf_err_from_counts(kd, nd, km, nm)


def mc_ratio(tt_sums, q_sums):
    """R = eff_ttbar / eff_QCD = SF_QCD / SF_ttbar, MC-only error, and pull."""
    et, st, _, _ = eff(*tt_sums)
    eq, sq, _, _ = eff(*q_sums)
    with np.errstate(divide="ignore", invalid="ignore"):
        r = et / eq
        sr = np.abs(r) * np.sqrt((st / et) ** 2 + (sq / eq) ** 2)
        pull = (r - 1.0) / sr
    return float(r[0]), float(sr[0]), float(pull[0])


# --------------------------------------------------------------------------
# task 1: turn-ons in TXbb
# --------------------------------------------------------------------------
def _draw(ax, rax, x, xe, d_s, m_s, color, label):
    ed, red, _, _ = eff(*d_s)
    em, _, _, _ = eff(*m_s)
    s, se = scale_factor(d_s, m_s)
    ok = np.asarray(d_s[1]) > 0
    ax.errorbar(x[ok], ed[ok], yerr=red[ok], xerr=xe[ok], fmt="o", color=color, ms=4, label=label)
    ax.plot(x[ok], em[ok], ls="--", color=color, alpha=0.6, lw=1.3)
    rax.errorbar(x[ok], s[ok], yerr=se[ok], xerr=xe[ok], fmt="o", color=color, ms=4)
    return ed, em, s, se


def fig_pt_by_region(year, S, outdir, rows):
    x = 0.5 * (PT_BINS[1:] + PT_BINS[:-1]); xe = 0.5 * np.diff(PT_BINS)
    fig, (ax, rax) = plt.subplots(2, 1, figsize=(6.6, 5.4), sharex=True,
                                  gridspec_kw=dict(height_ratios=[2.2, 1], hspace=0.08))
    rng = (PT_BINS[0], PT_BINS[-1])
    for (key, lab, _, lo, hi), c in zip(REGIONS, ["tab:blue", "tab:orange", "tab:green"]):
        d_s = binned(S["data"], "pt", PT_BINS, pt=rng, bb=(lo, hi))
        m_s = binned(S["ttbar"], "pt", PT_BINS, pt=rng, bb=(lo, hi))
        ed, em, s, se = _draw(ax, rax, x, xe, d_s, m_s, c, lab)
        for i in range(len(x)):
            rows.append(dict(year=year, view="eff_vs_pt", series=key, x_lo=PT_BINS[i],
                             x_hi=PT_BINS[i + 1], n_data=d_s[1][i], n_mc=m_s[1][i],
                             eff_data=ed[i], eff_mc=em[i], sf=s[i], sf_err=se[i]))
    for a in (ax, rax):
        a.axvline(450, color="grey", ls=":", lw=1.2)
        a.axvspan(350, 450, color="tab:orange", alpha=0.07)
        a.grid(alpha=0.3)
    ax.set_ylabel("Trigger OR efficiency"); ax.set_ylim(0.25, 1.05)
    ax.legend(fontsize=8.5, loc="lower right", title="points = data, dashed = $t\\bar{t}$",
              title_fontsize=8)
    ax.set_title(f"{year} — $p_T$ turn-on per TX$_{{bb}}$ region")
    rax.axhline(1.0, color="k", ls="--", lw=1)
    rax.set_ylabel("SF"); rax.set_xlabel(r"Candidate-jet $p_T$ [GeV]"); rax.set_ylim(0.55, 1.15)
    p = os.path.join(outdir, f"effpt_by_txbb_{year}.png")
    fig.savefig(p, dpi=180, bbox_inches="tight"); plt.close(fig)
    return p


def fig_txbb_by_pt(year, S, outdir, rows):
    x = 0.5 * (TXBB_BINS[1:] + TXBB_BINS[:-1]); xe = 0.5 * np.diff(TXBB_BINS)
    fig, (ax, rax) = plt.subplots(2, 1, figsize=(6.6, 5.4), sharex=True,
                                  gridspec_kw=dict(height_ratios=[2.2, 1], hspace=0.08))
    cmap = plt.cm.plasma(np.linspace(0, 0.85, len(PT_SLICES)))
    for (lo, hi), c in zip(PT_SLICES, cmap):
        d_s = binned(S["data"], "bb", TXBB_BINS, pt=(lo, hi))
        m_s = binned(S["ttbar"], "bb", TXBB_BINS, pt=(lo, hi))
        if d_s[1].sum() < 50:
            continue
        ed, em, s, se = _draw(ax, rax, x, xe, d_s, m_s, c, f"{lo:.0f}-{hi:.0f} GeV")
        for i in range(len(x)):
            rows.append(dict(year=year, view="eff_vs_txbb", series=f"{lo:.0f}-{hi:.0f}",
                             x_lo=TXBB_BINS[i], x_hi=min(TXBB_BINS[i + 1], 1.0),
                             n_data=d_s[1][i], n_mc=m_s[1][i], eff_data=ed[i],
                             eff_mc=em[i], sf=s[i], sf_err=se[i]))
    for a in (ax, rax):
        for edge in (0.4, 0.6):
            a.axvline(edge, color="grey", ls=":", lw=1.1)
        a.grid(alpha=0.3)
    ax.set_ylabel("Trigger OR efficiency"); ax.set_ylim(0.05, 1.05)
    ax.legend(title=r"candidate-jet $p_T$  (points = data, dashed = $t\bar{t}$)",
              fontsize=7.5, title_fontsize=7.5, ncol=3, loc="lower left",
              bbox_to_anchor=(0.005, 0.02), framealpha=0.9, columnspacing=1.0,
              handletextpad=0.4)
    ax.set_title(f"{year} — efficiency vs TX$_{{bb}}$, per $p_T$ slice")
    rax.axhline(1.0, color="k", ls="--", lw=1)
    rax.set_ylabel("SF"); rax.set_xlabel(r"Candidate-jet TX$_{bb}$"); rax.set_ylim(0.55, 1.15)
    rax.set_xlim(0, 1)
    p = os.path.join(outdir, f"efftxbb_by_pt_{year}.png")
    fig.savefig(p, dpi=180, bbox_inches="tight"); plt.close(fig)
    return p


def _surface(s, pt_edges):
    mb, mp = _sel(s.b, pt=(pt_edges[0], pt_edges[-1])), _sel(s.p, pt=(pt_edges[0], pt_edges[-1]))
    E = [TXBB_BINS, pt_edges]
    wb = s.b["w"][mb]
    sb, _, _ = np.histogram2d(s.b["bb"][mb], s.b["pt"][mb], bins=E, weights=wb)
    s2b, _, _ = np.histogram2d(s.b["bb"][mb], s.b["pt"][mb], bins=E, weights=wb ** 2)
    sp, _, _ = np.histogram2d(s.p["bb"][mp], s.p["pt"][mp], bins=E, weights=s.p["w"][mp])
    return sp, sb, s2b


def fig_surface(year, S, outdir):
    """(TXbb, pT) surface on equal-width cells: the unequal pT bins would
    otherwise squeeze the 350-450 rows into a sliver."""
    d_s, m_s = _surface(S["data"], PT_BINS), _surface(S["ttbar"], PT_BINS)
    ed = eff(*d_s)[0]; em = eff(*m_s)[0]
    s, _ = scale_factor(d_s, m_s)
    ix, iy = np.arange(len(TXBB_BINS)), np.arange(len(PT_BINS))
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8))
    for a, M, ttl, lo, hi, cm in ((axes[0], ed, "data efficiency", 0.2, 1.0, "viridis"),
                                  (axes[1], em, r"$t\bar{t}$ efficiency", 0.2, 1.0, "viridis"),
                                  (axes[2], s, "SF = data / $t\\bar{t}$", 0.6, 1.1, "RdYlBu_r")):
        mesh = a.pcolormesh(ix, iy, np.ma.masked_invalid(M).T, cmap=cm, vmin=lo, vmax=hi)
        fig.colorbar(mesh, ax=a)
        for i in range(M.shape[0]):
            for j in range(M.shape[1]):
                if np.isfinite(M[i, j]):
                    a.text(i + .5, j + .5, f"{M[i, j]:.2f}", ha="center", va="center", fontsize=6.5)
        a.set_xticks(ix); a.set_xticklabels([f"{v:.1f}" for v in np.minimum(TXBB_BINS, 1.0)])
        a.set_yticks(iy); a.set_yticklabels([f"{v:.0f}" for v in PT_BINS])
        a.axhline(np.searchsorted(PT_BINS, 450), color="w", lw=1.5, ls="--")
        a.set_xlabel(r"TX$_{bb}$"); a.set_title(ttl)
    axes[0].set_ylabel(r"$p_T$ [GeV]")
    fig.suptitle(f"{year} — trigger OR in (TX$_{{bb}}$, $p_T$), $m_{{SD}}$ 40–300", y=1.02)
    p = os.path.join(outdir, f"txbb_pt_surface_{year}.png")
    fig.savefig(p, dpi=170, bbox_inches="tight"); plt.close(fig)
    return p


# --------------------------------------------------------------------------
# task 2: TXbb regions, QCD vs ttbar
# --------------------------------------------------------------------------
def compare_regions(year, S, rows, notes):
    variants = {}
    for key, _, _ in VARIANTS:
        v, unweightable = qcd_variant(S["qcd"], year, key)
        variants[key] = v
        if unweightable:
            # an unweightable bin is left out; say how much it would have held
            n_lost = sum(int(_sel(S["qcd"][b].b).sum()) for b in unweightable)
            notes.append(f"{year} {key}: no sumw for {unweightable} -> excluded "
                         f"({n_lost} events in pT {PT_LO:.0f}-{PT_HI:.0f})")
    for rkey, _, rshort, lo, hi in REGIONS:
        cut = dict(bb=(lo, hi))
        d_s = sums(S["data"], **cut)
        t_s = sums(S["ttbar"], **cut)
        s_tt, e_tt = scale_factor(d_s, t_s)
        row = dict(year=year, region=rkey, n_data=int(d_s[1][0]), n_ttbar=int(t_s[1][0]),
                   eff_data=float(eff(*d_s)[0][0]), eff_ttbar=float(eff(*t_s)[0][0]),
                   sf_ttbar=float(s_tt[0]), sf_ttbar_err=float(e_tt[0]))
        for key, _, _ in VARIANTS:
            v = variants[key]
            q_s = sums(v, **cut)
            s_q, e_q = scale_factor(d_s, q_s)
            r, sr, pull = mc_ratio(t_s, q_s)
            n_raw = int(_sel(v.b, **cut).sum())
            n_eff = float(eff(*q_s)[3][0])
            row.update({f"sf_{key}": float(s_q[0]), f"sf_{key}_err": float(e_q[0]),
                        f"eff_{key}": float(eff(*q_s)[0][0]),
                        f"ratio_{key}": r, f"ratio_{key}_err": sr, f"pull_{key}": pull,
                        f"nraw_{key}": n_raw, f"neff_{key}": n_eff})
        rows.append(row)


def fig_region_summary(rows, outdir):
    labels = [f"{r['year']} {dict((k, s) for k, _, s, _, _ in REGIONS)[r['region']]}" for r in rows]
    x = np.arange(len(rows))
    fig, ax = plt.subplots(figsize=(9.2, 4.2))
    off = {"unw": -0.22, "wall": 0.0, "no170": 0.22}
    for key, lab, c in VARIANTS:
        ax.errorbar(x + off[key], [r[f"sf_{key}"] for r in rows],
                    yerr=[r[f"sf_{key}_err"] for r in rows], fmt="o", ms=4.5, color=c,
                    capsize=2, label=lab)
    ax.errorbar(x, [r["sf_ttbar"] for r in rows], yerr=[r["sf_ttbar_err"] for r in rows],
                xerr=0.3, fmt="none", ecolor="k", elinewidth=2,
                label=r"$t\bar{t}$ denominator (reference)")
    ax.axhline(1.0, color="grey", ls=":", lw=1)
    for i in range(3, len(rows), 3):
        ax.axvline(i - 0.5, color="lightgrey", lw=1)
    ax.set_xticks(x); ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=8)
    ax.set_ylabel("Combined-OR scale factor")
    ax.grid(axis="y", alpha=0.3)
    # above the axes: the points cluster near 1.0, where any inside spot collides
    ax.legend(ncol=4, fontsize=8, loc="lower left", bbox_to_anchor=(0.0, 1.01),
              frameon=False, handletextpad=0.3, columnspacing=1.0)
    lo = min(min(r[f"sf_{k}"] - r[f"sf_{k}_err"] for k, _, _ in VARIANTS) for r in rows)
    hi = max(max(r[f"sf_{k}"] + r[f"sf_{k}_err"] for k, _, _ in VARIANTS) for r in rows)
    ax.set_ylim(lo - 0.02, hi + 0.02)
    p = os.path.join(outdir, "txbb_region_summary.png")
    fig.savefig(p, dpi=180, bbox_inches="tight"); plt.close(fig)
    return p


def fig_region_pulls(rows, outdir):
    """The significance of each QCD-ttbar difference, MC-only error."""
    labels = [f"{r['year']} {dict((k, s) for k, _, s, _, _ in REGIONS)[r['region']]}" for r in rows]
    x = np.arange(len(rows))
    fig, ax = plt.subplots(figsize=(9.2, 3.4))
    off = {"unw": -0.22, "wall": 0.0, "no170": 0.22}
    for key, lab, c in VARIANTS:
        ax.plot(x + off[key], [r[f"pull_{key}"] for r in rows], "o", ms=5, color=c, label=lab)
    ax.axhspan(-2, 2, color="grey", alpha=0.12)
    ax.axhline(0, color="k", lw=1)
    for i in range(3, len(rows), 3):
        ax.axvline(i - 0.5, color="lightgrey", lw=1)
    ax.set_xticks(x); ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=8)
    ax.set_ylabel(r"pull vs $t\bar{t}$  [$\sigma_{MC}$]")
    ax.legend(ncol=3, fontsize=8, loc="lower left", bbox_to_anchor=(0.0, 1.01), frameon=False)
    ax.grid(axis="y", alpha=0.3)
    p = os.path.join(outdir, "txbb_region_pulls.png")
    fig.savefig(p, dpi=180, bbox_inches="tight"); plt.close(fig)
    return p


def summarise(rows):
    try:
        from scipy.stats import chi2
    except ImportError:  # pragma: no cover
        chi2 = None
    lines = [f"{'variant':<30}{'mean|dSF|':>10}{'max|dSF|':>10}{'SF>1':>6}"
             f"{'mean|pull|':>11}{'|pull|>2':>9}{'chi2/ndf':>11}{'p':>10}"]
    out = {}
    for key, lab, _ in VARIANTS:
        d = np.array([r[f"sf_{key}"] - r["sf_ttbar"] for r in rows])
        pulls = np.array([r[f"pull_{key}"] for r in rows])
        ok = np.isfinite(pulls)
        c2 = float(np.sum(pulls[ok] ** 2)); ndf = int(ok.sum())
        p = float(chi2.sf(c2, ndf)) if chi2 and ndf else float("nan")
        n_gt1 = int(sum(r[f"sf_{key}"] > 1.0 for r in rows))
        out[key] = dict(mean_abs=float(np.mean(np.abs(d))), max_abs=float(np.max(np.abs(d))),
                        n_gt1=n_gt1, mean_abs_pull=float(np.mean(np.abs(pulls[ok]))),
                        n_pull_gt2=int(np.sum(np.abs(pulls[ok]) > 2)), chi2=c2, ndf=ndf, p=p)
        o = out[key]
        lines.append(f"{lab:<30}{o['mean_abs']:>10.4f}{o['max_abs']:>10.4f}{n_gt1:>6d}"
                     f"{o['mean_abs_pull']:>11.2f}{o['n_pull_gt2']:>9d}"
                     f"{c2:>7.1f}/{ndf:<3d}{p:>10.2g}")
    return "\n".join(lines), out


# --------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default="figures_txbb_study")
    ap.add_argument("--years", default=",".join(YEARS))
    ap.add_argument("--root", default=HERE, help="directory holding sf_2d_<year>/output")
    ap.add_argument("--allow-partial", action="store_true",
                    help="use a year even if some batches are missing (marked in the CSV)")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    turn_rows, region_rows, notes, status = [], [], [], {}
    for y in [s.strip() for s in a.years.split(",") if s.strip()]:
        S, status[y] = load_year(y, a.root, a.allow_partial)
        if S is None:
            continue
        n_by_bin = {b: int(_sel(s.b).sum()) for b, s in S["qcd"].items()}
        print(f"[{y}] QCD events in pT {PT_LO:.0f}-{PT_HI:.0f}, per pT-hat bin: {n_by_bin}")
        for f in (fig_pt_by_region, fig_txbb_by_pt):
            f(y, S, a.outdir, turn_rows)
        fig_surface(y, S, a.outdir)
        compare_regions(y, S, region_rows, notes)

    if turn_rows:
        with open(os.path.join(a.outdir, "txbb_turnon.csv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(turn_rows[0])); w.writeheader(); w.writerows(turn_rows)
    if not region_rows:
        sys.exit("no year had usable inputs")
    for r in region_rows:
        r["batches"] = status[r["year"]]
    with open(os.path.join(a.outdir, "txbb_region_sf.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(region_rows[0])); w.writeheader(); w.writerows(region_rows)

    hdr = "".join(f"{lab.replace('QCD ', ''):>32}" for _, lab, _ in VARIANTS)
    print(f"\n{'year':>9} {'region':>7} {'N data':>8} {'ttbar':>16}{hdr}")
    for r in region_rows:
        cells = "".join(f"{r[f'sf_{k}']:>10.4f}±{r[f'sf_{k}_err']:.4f} ({r[f'pull_{k}']:+5.1f}σ)".rjust(32)
                        for k, _, _ in VARIANTS)
        print(f"{r['year']:>9} {r['region']:>7} {r['n_data']:>8d} "
              f"{r['sf_ttbar']:>9.4f}±{r['sf_ttbar_err']:.4f}{cells}")
    table, _ = summarise(region_rows)
    print("\nAgreement with ttbar over all year x region points (pull = MC-only):\n" + table)
    for n in notes:
        print("NOTE:", n)
    fig_region_summary(region_rows, a.outdir)
    fig_region_pulls(region_rows, a.outdir)
    print(f"\nfigures + CSV -> {a.outdir}")


if __name__ == "__main__":
    main()
