"""Figures for the lowered-pT-threshold / extra-trigger study.

Produces, into --outdir:
  turnon_nom_vs_aug_2024.png  differential OR efficiency vs pT, nominal vs
                              nominal|AK8PFJet380, data and MC, with SF panel
  perleg_350450_2024.png      per-leg data efficiency in 350-450 vs the plateau,
                              showing which legs are alive below 450
  crossyear_350450.png        350-450 data efficiency per year, nominal vs
                              augmented, with the prescale verdict annotated
  prescale_test.png           plateau data/MC ratio per candidate: the test that
                              separates a usable path from a prescaled one
"""
from __future__ import annotations
import argparse, os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from coffea import util
import scale_factor_2d as sf
from plot_style import use_compact
use_compact()

VAR = "pt_vs_msd"
PT_BINS = np.array([350,375,400,425,450,475,500,550,600,700,850,1000], float)
LO, HI = sf.MSD_MIN_AN, sf.MSD_MAX_AN


def _arr(out, key, trig=None):
    node = out["PerTrigger"][trig][VAR] if key == "PerTrigger" else out[key][VAR]
    return np.asarray(node["pass_y"], float), np.asarray(node["pass_x"], float)


def _base(out):
    b = out["Baseline"][VAR]
    return np.asarray(b["y"], float), np.asarray(b["x"], float)


def _eff_bins(out, key, trig=None):
    bp, bm = _base(out); pp, pm = _arr(out, key, trig)
    nb, _ = np.histogram(bp[(bm >= LO) & (bm < HI)], bins=PT_BINS)
    kp, _ = np.histogram(pp[(pm >= LO) & (pm < HI)], bins=PT_BINS)
    e, r = sf.binomial_eff_err(kp.astype(float), nb.astype(float))
    return e, r, kp, nb


def _win(out, key, lo, hi, trig=None):
    bp, bm = _base(out); pp, pm = _arr(out, key, trig)
    n = int(np.sum((bp >= lo) & (bp < hi) & (bm >= LO) & (bm < HI)))
    k = int(np.sum((pp >= lo) & (pp < hi) & (pm >= LO) & (pm < HI)))
    return k, n


def load(year, tag, side, d=None):
    d = d or f"sf_2d_{year}/output"
    p = os.path.join(d, f"sf_2d_{year}_Inclusive_fail_ttbar{tag}_{side}.coffea")
    return util.load(p) if os.path.exists(p) else None


# ---------------------------------------------------------------- figure 1
def fig_turnon(outdir):
    od, om = load("2024", "_trig380", "data"), load("2024", "_trig380", "mc")
    if od is None: return None
    ctr = 0.5 * (PT_BINS[1:] + PT_BINS[:-1]); xe = 0.5 * np.diff(PT_BINS)
    fig, (ax, rax) = plt.subplots(2, 1, figsize=(8, 6.2), sharex=True,
                                  gridspec_kw=dict(height_ratios=[2.4, 1], hspace=0.08))
    series = [("Numerator", None, "k", "o", "nominal OR"),
              ("AugmentedNumerator", None, "tab:red", "^", "OR + AK8PFJet380")]
    for key, trig, c, m, lab in series:
        ed, rd, kd, nd = _eff_bins(od, key, trig)
        em, rm, km, nm = _eff_bins(om, key, trig)
        ax.errorbar(ctr, ed, yerr=rd, xerr=xe, fmt=m, color=c, label=f"{lab} — data")
        ax.plot(ctr, em, ls="--", color=c, alpha=0.55, label=f"{lab} — MC")
        s, se = sf.sf_err_from_counts(kd.astype(float), nd.astype(float),
                                      km.astype(float), nm.astype(float))
        rax.errorbar(ctr, s, yerr=se, xerr=xe, fmt=m, color=c)
    ax.axvline(450, color="grey", ls=":", lw=1.2)
    ax.axvspan(350, 450, color="tab:orange", alpha=0.10)
    ax.set_ylabel("Trigger OR efficiency"); ax.set_ylim(0.3, 1.05)
    ax.legend(fontsize=8, loc="lower right", ncol=2)
    ax.set_title("2024 fail region — turn-on with and without AK8PFJet380_SoftDropMass30")
    ax.grid(alpha=0.3)
    rax.axhline(1.0, color="k", ls="--", lw=1)
    rax.axvline(450, color="grey", ls=":", lw=1.2)
    rax.axvspan(350, 450, color="tab:orange", alpha=0.10)
    rax.set_ylabel("SF = data/MC"); rax.set_xlabel(r"Candidate-jet $p_T$ [GeV]")
    rax.set_ylim(0.5, 1.15); rax.grid(alpha=0.3)
    p = os.path.join(outdir, "turnon_nom_vs_aug_2024.png")
    fig.savefig(p, dpi=180, bbox_inches="tight"); plt.close(fig); return p


# ---------------------------------------------------------------- figure 2
# Full HLT path names are unreadable as tick labels once the figure is scaled to
# a slide; the slide text names the paths in full where it matters.
SHORT_LEG = {
    "AK8PFJet250_SoftDropMass40_PNetBB0p06": "AK8Jet250 + PNet BB",
    "PFHT340_QuadPFJet70_50_40_40_PNet2BTagMean0p70": "PFHT340 4-jet + 2b",
    "AK8PFJet425_SoftDropMass30": "AK8Jet425",
    "AK8PFJet425_SoftDropMass40": "AK8Jet425",
    "PFJet500": "PFJet500",
    "PFHT1050": "PFHT1050",
}


def fig_perleg(outdir):
    od = load("2024", "_pt350", "data")
    if od is None: return None
    legs = ["OR"] + list(sf.trigger_dict_periods["2024"])
    lo_e, hi_e, names = [], [], []
    for t in legs:
        key = "Numerator" if t == "OR" else "PerTrigger"
        trig = None if t == "OR" else t
        if trig and trig not in od["PerTrigger"]: continue
        k1, n1 = _win(od, key, 350, 450, trig); k2, n2 = _win(od, key, 550, 1e9, trig)
        lo_e.append(k1 / n1 if n1 else 0); hi_e.append(k2 / n2 if n2 else 0)
        names.append("Combined OR" if t == "OR"
                     else SHORT_LEG.get(t, t.replace("_", "\n", 1)[:34]))
    y = np.arange(len(names)); h = 0.38
    fig, ax = plt.subplots(figsize=(8.0, 7.4))
    ax.barh(y + h/2, lo_e, h, label="350-450 GeV", color="tab:orange")
    ax.barh(y - h/2, hi_e, h, label=r"$p_T$ > 550 (plateau)", color="tab:blue", alpha=0.75)
    ax.set_yticks(y); ax.set_yticklabels(names); ax.invert_yaxis()
    ax.set_xlabel("Data efficiency"); ax.set_xlim(0, 1.05)
    ax.set_title("2024 fail region — which legs are alive below 450 GeV")
    ax.legend(fontsize=8); ax.grid(alpha=0.3, axis="x")
    p = os.path.join(outdir, "perleg_350450_2024.png")
    fig.savefig(p, dpi=180, bbox_inches="tight"); plt.close(fig); return p


# ------------------------------------------------------------- figures 3-4
YEAR_TAG = {"2022": "_trigstudy", "2022EE": "_trigstudy", "2023": "_trigstudy",
            "2023BPix": "_trigstudy", "2024": "_trig380"}
CAND = {"2022": ["AK8PFJet400_SoftDropMass40", "AK8PFJet230_SoftDropMass40"],
        "2022EE": ["AK8PFJet400_SoftDropMass40", "AK8PFJet230_SoftDropMass40"],
        "2023": ["AK8PFJet230_SoftDropMass40", "AK8PFJet220_SoftDropMass40"],
        "2023BPix": ["AK8PFJet230_SoftDropMass40", "AK8PFJet220_SoftDropMass40"],
        "2024": ["AK8PFJet380_SoftDropMass30"]}
YEARS = ["2022", "2022EE", "2023", "2023BPix", "2024"]


def _usable(year, cand, od, om):
    """A candidate is usable only if it is unprescaled: its data efficiency at
    the plateau must track MC. A prescaled path shows a large data/MC deficit
    there and cannot go into the analysis OR, however much MC 'gain' it shows."""
    if cand not in od.get("PerTrigger", {}):
        return False, np.nan
    kd, nd = _win(od, "PerTrigger", 550, 1e9, cand)
    km, nm = _win(om, "PerTrigger", 550, 1e9, cand)
    ed = kd / nd if nd else np.nan
    em = km / nm if nm else np.nan
    r = ed / em if em else np.nan
    return (np.isfinite(r) and r > 0.8), r


def fig_crossyear(outdir):
    """350-450 data efficiency: nominal OR vs OR+candidate, with prescaled
    candidates drawn hatched because their apparent gain is not usable."""
    nom, aug, ok, note = [], [], [], []
    for y in YEARS:
        # prefer a single-candidate run when one exists: the multi-candidate
        # AugmentedNumerator mixes usable and prescaled legs together.
        tag = YEAR_TAG[y]
        for alt in ("_trig400only", "_trig380"):
            if load(y, alt, "data") is not None:
                tag = alt
                break
        od, om = load(y, tag, "data"), load(y, tag, "mc")
        if od is None:
            nom.append(np.nan); aug.append(np.nan); ok.append(False); note.append(""); continue
        k, n = _win(od, "Numerator", 350, 450); nom.append(k / n if n else np.nan)
        ka, na = _win(od, "AugmentedNumerator", 350, 450)
        aug.append(ka / na if na else np.nan)
        cands = CAND[y] if tag == YEAR_TAG[y] else [
            "AK8PFJet400_SoftDropMass40" if tag == "_trig400only" else "AK8PFJet380_SoftDropMass30"]
        verdicts = [_usable(y, c, od, om) for c in cands]
        usable = any(v[0] for v in verdicts)
        ok.append(usable)
        note.append("" if usable else "prescaled")
    x = np.arange(len(YEARS)); w = 0.38
    fig, ax = plt.subplots(figsize=(8.8, 4.6))
    ax.bar(x - w/2, nom, w, label="nominal OR", color="tab:blue")
    for i, (a, b, u) in enumerate(zip(nom, aug, ok)):
        if not np.isfinite(b): continue
        ax.bar(x[i] + w/2, b, w, color=("tab:green" if u else "lightgrey"),
               hatch=(None if u else "//"), edgecolor=("none" if u else "tab:red"),
               label=("+ usable candidate" if u and "usable" not in [l.get_label() for l in ax.containers] else None))
        txt = f"{b-a:+.3f}" + ("" if u else "\nnot usable")
        ax.annotate(txt, (x[i] + w/2, b), textcoords="offset points", xytext=(0, 3),
                    ha="center", fontsize=8, color=("k" if u else "tab:red"))
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color="tab:blue", label="nominal OR"),
                       Patch(color="tab:green", label="+ candidate (unprescaled)"),
                       Patch(facecolor="lightgrey", hatch="//", edgecolor="tab:red",
                             label="+ candidate (prescaled - unusable)")], fontsize=8)
    ax.set_xticks(x); ax.set_xticklabels(YEARS)
    ax.set_ylabel("Data efficiency, 350-450 GeV"); ax.set_ylim(0, 0.92)
    ax.set_title("Recovery below 450 GeV is only available in 2024 (and marginally 2022)")
    ax.grid(alpha=0.3, axis="y")
    p = os.path.join(outdir, "crossyear_350450.png")
    fig.savefig(p, dpi=180, bbox_inches="tight"); plt.close(fig); return p


def fig_prescale(outdir):
    labels, ratios, cols = [], [], []
    for y in YEARS:
        od, om = load(y, YEAR_TAG[y], "data"), load(y, YEAR_TAG[y], "mc")
        if od is None: continue
        for c in CAND[y]:
            if c not in od.get("PerTrigger", {}): continue
            kd, nd = _win(od, "PerTrigger", 550, 1e9, c)
            km, nm = _win(om, "PerTrigger", 550, 1e9, c)
            ed = kd / nd if nd else np.nan; em = km / nm if nm else np.nan
            r = ed / em if em else np.nan
            labels.append(f"{y}\n{c.replace('AK8PFJet','AK8').replace('_SoftDropMass','_SD')}")
            ratios.append(r); cols.append("tab:green" if r > 0.8 else "tab:red")
    x = np.arange(len(labels))
    fig, ax = plt.subplots(figsize=(9.5, 4.2))
    ax.bar(x, ratios, 0.6, color=cols)
    ax.axhline(1.0, color="k", ls="--", lw=1, label="unprescaled expectation")
    ax.axhline(0.8, color="grey", ls=":", lw=1, label="usability threshold")
    for i, r in enumerate(ratios):
        ax.annotate(f"{r:.3f}" + ("" if r > 0.8 else f"\n(~{1/max(r,1e-9):.0f}x)"),
                    (i, r), textcoords="offset points", xytext=(0, 3),
                    ha="center", fontsize=7)
    ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=7)
    ax.set_yscale("log"); ax.set_ylabel(r"data/MC efficiency at $p_T$>550")
    ax.set_title("Prescale test: green = usable, red = prescaled")
    ax.legend(fontsize=8); ax.grid(alpha=0.3, axis="y", which="both")
    p = os.path.join(outdir, "prescale_test.png")
    fig.savefig(p, dpi=180, bbox_inches="tight"); plt.close(fig); return p


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--outdir", default="figures_trigstudy")
    a = ap.parse_args(); os.makedirs(a.outdir, exist_ok=True)
    for f in (fig_turnon, fig_perleg, fig_crossyear, fig_prescale):
        p = f(a.outdir); print(f"  {f.__name__:16s} -> {p}")
