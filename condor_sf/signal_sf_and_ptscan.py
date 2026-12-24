"""Signal-MC studies: (1) apply the trigger SF to ggF/VBF MC, (2) scan the pT threshold.

Both use the per-event (pT, mSD, score) arrays that study_signal_eff.py now stores,
produced with a lowered baseline (--baseline-pt-min 300) so the threshold can be
re-scanned offline.

(1) APPLY SF TO SIGNAL MC
    The SF map is derived on ttbar/QCD jets in a muon-orthogonal CONTROL region;
    signal is genuine H->bb jets in the SIGNAL region. Transferring it assumes the
    trigger response depends only on (mSD, pT) and not on the physics process --
    that is the premise of a scale factor, but it is an assumption, not a
    measurement. There is no signal "data" to close against, so what we show is
    the *impact*: raw vs SF-corrected signal trigger efficiency, and the resulting
    change in signal acceptance (which is what propagates into the analysis).

    Per MC event passing the trigger OR we look up SF(mSD_i, pT_i) and use it as a
    numerator weight, exactly as in apply_sf_closure.py:

        eff_signal_corrected(bin) = sum_pass SF(mSD_i,pT_i) / N_baseline(bin)

    The SF map is taken from the SAME txbb region as the signal events being
    corrected (fail/pass_bb/pass_cc), since the SF is measured per region.

(2) pT THRESHOLD SCAN ON SIGNAL
    For signal what matters is not the SF but the yield. Lowering the candidate-jet
    pT cut admits more signal (acceptance up) but those extra events sit lower on
    the trigger turn-on (trigger efficiency down). The figure of merit is the
    product:

        N_selected(thr) = N_baseline(thr) * eff_trigger(thr)

    reported both raw and SF-corrected, normalised to the nominal 450 GeV cut.

Usage:
    python3 signal_sf_and_ptscan.py --year 2024 \
        --sig-dir signal_eff_2024/figures_signal_eff_ptlow/2024 \
        --sf-dir sf_2d_2024/output --outdir figures_signal_sf
"""
from __future__ import annotations
import argparse
import csv
import json
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from coffea import util  # noqa: E402
import scale_factor_2d as sf  # noqa: E402
from apply_sf_closure import build_sf_map, lookup_sf, _arrays as _sf_arrays  # noqa: E402
from plot_style import use_compact  # noqa: E402

use_compact()  # scale_factor_2d applies hep.style.ROOT at import — too big for these panels

VAR = "pt_vs_msd"
REGIONS = ["fail", "pass_bb", "pass_cc"]
THRESHOLDS = [300, 325, 350, 375, 400, 425, 450, 475, 500, 550]
NOMINAL = 450.0


def sig_arrays(acc, region, cat):
    """Per-event arrays from the signal accumulator."""
    d = acc["arrays"][region][cat]
    return (np.asarray(d["pt"], float), np.asarray(d["msd"], float),
            np.asarray(d["score"], float))


def load_sf_map(sf_dir, year, region, mc_sample, suffix="", pt_edges=None):
    """2D SF map + edges from a control-region coffea.

    suffix="_ptlow" selects the low-baseline production (events down to 300 GeV);
    combined with pt_edges extending below 450 this yields an SF map that actually
    covers the low-pT region. Without it, signal events below 450 GeV fall outside
    the map and are left UNCORRECTED (weight 1.0), which silently biases any
    lowered-threshold SF-corrected yield.
    """
    pre = f"sf_2d_{year}_Inclusive_{region}_{mc_sample}{suffix}_"
    fd = os.path.join(sf_dir, pre + "data.coffea")
    fm = os.path.join(sf_dir, pre + "mc.coffea")
    if not (os.path.exists(fd) and os.path.exists(fm)):
        return None, None, None
    bd, pd_ = _sf_arrays(util.load(fd))
    bm, pm = _sf_arrays(util.load(fm))
    ex = np.asarray(sf.trig_vars_2d[VAR]["axis_x"].edges, float)
    ey = (np.asarray(pt_edges, float) if pt_edges is not None
          else np.asarray(sf.trig_vars_2d[VAR]["axis_y"].edges, float))
    m, _, _, _, _ = build_sf_map(bd, pd_, bm, pm, ex, ey)
    return m, ex, ey


def _eff(k, n):
    with np.errstate(divide="ignore", invalid="ignore"):
        e = np.where(n > 0, k / n, np.nan)
        r = np.where(n > 0, np.sqrt(np.clip(e * (1 - e), 0, None) / n), np.nan)
    return e, r


# ---------------------------------------------------------------- (1) apply SF
def apply_sf_to_signal(acc, sfmap, ex, ey, region, bins_pt):
    """Raw vs SF-corrected signal trigger efficiency vs pT."""
    b_pt, b_msd, _ = sig_arrays(acc, region, "baseline")
    p_pt, p_msd, _ = sig_arrays(acc, region, "current_OR")
    if len(b_pt) == 0:
        return None
    w = lookup_sf(sfmap, ex, ey, p_msd, p_pt)   # note: map x=mSD, y=pT

    nb, _ = np.histogram(b_pt, bins=bins_pt)
    npass, _ = np.histogram(p_pt, bins=bins_pt)
    npass_w, _ = np.histogram(p_pt, bins=bins_pt, weights=w)
    eff_raw, err_raw = _eff(npass, nb)
    with np.errstate(divide="ignore", invalid="ignore"):
        eff_cor = np.where(nb > 0, npass_w / nb, np.nan)
    # integrated (above nominal cut) numbers
    sel_b = b_pt >= NOMINAL
    sel_p = p_pt >= NOMINAL
    tot_b = int(sel_b.sum())
    tot_raw = int(sel_p.sum())
    tot_cor = float(w[sel_p].sum())
    return dict(bins=bins_pt, eff_raw=eff_raw, err_raw=err_raw, eff_cor=eff_cor,
                nb=nb, int_eff_raw=(tot_raw / tot_b if tot_b else np.nan),
                int_eff_cor=(tot_cor / tot_b if tot_b else np.nan),
                n_baseline=tot_b, mean_sf=float(np.mean(w[sel_p])) if tot_raw else np.nan)


def plot_apply_sf(res, tag, sample, region, outdir):
    bins = res["bins"]; ctr = 0.5 * (bins[1:] + bins[:-1]); xe = 0.5 * np.diff(bins)
    fig, (ax, rax) = plt.subplots(2, 1, figsize=(8, 7), sharex=True,
                                  gridspec_kw=dict(height_ratios=[3, 1], hspace=0.08))
    ax.errorbar(ctr, res["eff_raw"], yerr=res["err_raw"], xerr=xe, fmt="s",
                color="tab:blue", label=f"{sample} MC (raw)")
    ax.errorbar(ctr, res["eff_cor"], xerr=xe, fmt="^", color="tab:red",
                label=f"{sample} MC $\\times$ SF")
    ax.axvline(NOMINAL, color="k", ls="--", lw=1.1)
    ax.set_ylabel("Trigger OR efficiency")
    ax.set_title(f"{tag} {sample} ({region}) — signal efficiency before/after SF", fontsize=11)
    ax.legend(fontsize=9, loc="lower right"); ax.grid(alpha=0.3)
    # include the SF-corrected series: below 450 it drops well under the raw curve
    # and a raw-only limit silently clips those points off the panel.
    _lo = np.nanmin([np.nanmin(res["eff_raw"]), np.nanmin(res["eff_cor"])])
    ax.set_ylim(max(0.0, _lo - 0.03), 1.01)
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.where(res["eff_raw"] > 0, res["eff_cor"] / res["eff_raw"], np.nan)
    rax.axhline(1.0, color="k", ls="--", lw=1)
    rax.plot(ctr, r, "^-", color="tab:red")
    rax.set_ylabel("SF-corr / raw", fontsize=10)
    rax.set_xlabel(r"Leading jet $p_T$ [GeV]")
    rax.grid(alpha=0.3)
    p = os.path.join(outdir, f"sigsf_{tag}_{sample}_{region}.png")
    fig.savefig(p, dpi=180, bbox_inches="tight"); plt.close(fig)
    return p


# ------------------------------------------------------------- (2) pT scan
def signal_pt_scan(acc, sfmap, ex, ey, region):
    """Signal acceptance / trigger eff / net yield vs pT threshold."""
    b_pt, b_msd, _ = sig_arrays(acc, region, "baseline")
    p_pt, p_msd, _ = sig_arrays(acc, region, "current_OR")
    if len(b_pt) == 0:
        return []
    w = lookup_sf(sfmap, ex, ey, p_msd, p_pt) if sfmap is not None else np.ones(len(p_pt))
    # Fraction of passing events that fall OUTSIDE the SF map (weight forced to 1).
    below = float(np.mean(p_pt < ey[0])) if len(p_pt) else 0.0
    rows = []
    for thr in THRESHOLDS:
        nb = int((b_pt >= thr).sum())
        sp = p_pt >= thr
        kp = int(sp.sum())
        kp_w = float(w[sp].sum())
        e, r = _eff(np.array([kp]), np.array([nb]))
        # events below the map's lowest pT edge are uncorrected
        frac_unc = float(np.mean(p_pt[sp] < ey[0])) if kp else 0.0
        rows.append(dict(threshold=thr, frac_uncorrected=frac_unc,
                         n_baseline=nb, n_pass=kp,
                         eff=float(e[0]) if np.isfinite(e[0]) else np.nan,
                         eff_err=float(r[0]) if np.isfinite(r[0]) else np.nan,
                         eff_sfcorr=(kp_w / nb) if nb else np.nan,
                         yield_raw=kp, yield_sfcorr=kp_w))
    ref = next((x for x in rows if x["threshold"] == NOMINAL), None)
    for x in rows:
        x["acc_rel"] = x["n_baseline"] / ref["n_baseline"] if ref and ref["n_baseline"] else np.nan
        x["yield_rel"] = x["yield_raw"] / ref["yield_raw"] if ref and ref["yield_raw"] else np.nan
        x["yield_rel_sfcorr"] = (x["yield_sfcorr"] / ref["yield_sfcorr"]
                                 if ref and ref["yield_sfcorr"] else np.nan)
    return rows


def plot_signal_scan(rows, tag, sample, region, outdir):
    thr = np.array([r["threshold"] for r in rows], float)
    fig, (ax, bx) = plt.subplots(2, 1, figsize=(8, 7.5), sharex=True,
                                 gridspec_kw=dict(height_ratios=[1, 1], hspace=0.1))
    ax.plot(thr, [r["eff"] for r in rows], "s-", color="tab:blue", label="Trigger eff (raw)")
    ax.plot(thr, [r["eff_sfcorr"] for r in rows], "^-", color="tab:red", label="Trigger eff (SF-corr)")
    ax.axvline(NOMINAL, color="k", ls="--", lw=1.1)
    ax.set_ylabel("Trigger OR efficiency")
    ax.set_title(f"{tag} {sample} ({region}) — signal vs $p_T$ threshold", fontsize=11)
    ax.legend(fontsize=9); ax.grid(alpha=0.3)

    bx.plot(thr, [r["acc_rel"] for r in rows], "o-", color="tab:green",
            label="Baseline acceptance (rel. to 450)")
    bx.plot(thr, [r["yield_rel"] for r in rows], "s-", color="tab:blue",
            label="Net selected yield (raw)")
    bx.plot(thr, [r["yield_rel_sfcorr"] for r in rows], "^-", color="tab:red",
            label="Net selected yield (SF-corr)")
    bx.axvline(NOMINAL, color="k", ls="--", lw=1.1)
    bx.axhline(1.0, color="grey", ls=":", lw=1)
    bx.set_xlabel(r"Candidate-jet $p_T$ threshold [GeV]")
    bx.set_ylabel("Relative to 450 GeV")
    bx.legend(fontsize=9); bx.grid(alpha=0.3)
    p = os.path.join(outdir, f"sigscan_{tag}_{sample}_{region}.png")
    fig.savefig(p, dpi=180, bbox_inches="tight"); plt.close(fig)
    return p


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", required=True)
    ap.add_argument("--sig-dir", required=True,
                    help="dir holding sigeff_<year>_<sample>.coffea (per sample subdirs ok)")
    ap.add_argument("--sf-dir", required=True, help="dir with canonical SF coffea")
    ap.add_argument("--mc-sample", default="ttbar", help="which SF map to apply")
    ap.add_argument("--samples", default="ggF,VBF")
    ap.add_argument("--regions", default="fail,pass_bb,pass_cc")
    ap.add_argument("--sf-suffix", default="",
                    help="Suffix on the control-region coffea, e.g. _ptlow to use the "
                         "low-baseline production so the SF map covers pT<450.")
    ap.add_argument("--sf-pt-edges", default=None,
                    help="Comma-separated pT edges for the SF map, e.g. "
                         "300,350,400,450,525,600,700,850,1000. Required together with "
                         "--sf-suffix _ptlow for a valid lowered-threshold correction.")
    ap.add_argument("--outdir", default="figures_signal_sf")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    bins_pt = np.array([300, 350, 400, 450, 500, 550, 600, 700, 850, 1000], float)
    all_rows, summary = [], []

    for sample in args.samples.split(","):
        cands = [os.path.join(args.sig_dir, sample, f"sigeff_{args.year}_{sample}.coffea"),
                 os.path.join(args.sig_dir, f"sigeff_{args.year}_{sample}.coffea")]
        fp = next((c for c in cands if os.path.exists(c)), None)
        if fp is None:
            print(f"[{sample}] no signal coffea found; skip"); continue
        acc = util.load(fp)
        print(f"[{sample}] loaded {fp}")

        for region in args.regions.split(","):
            _edges = ([float(x) for x in args.sf_pt_edges.split(",")]
                      if args.sf_pt_edges else None)
            sfmap, ex, ey = load_sf_map(args.sf_dir, args.year, region,
                                        args.mc_sample, args.sf_suffix, _edges)
            if sfmap is None:
                print(f"  [{region}] no SF map ({args.mc_sample}); skip"); continue

            r1 = apply_sf_to_signal(acc, sfmap, ex, ey, region, bins_pt)
            if r1 is None:
                print(f"  [{region}] no signal events; skip"); continue
            p1 = plot_apply_sf(r1, args.year, sample, region, args.outdir)
            print(f"  [{region}] integrated signal eff (pT>{NOMINAL:.0f}): "
                  f"raw={r1['int_eff_raw']:.4f} -> SF-corr={r1['int_eff_cor']:.4f} "
                  f"(mean SF={r1['mean_sf']:.4f}, N={r1['n_baseline']})")
            summary.append(dict(year=args.year, sample=sample, region=region,
                                n_baseline=r1["n_baseline"],
                                eff_raw=r1["int_eff_raw"], eff_sfcorr=r1["int_eff_cor"],
                                mean_sf=r1["mean_sf"], png=os.path.basename(p1)))

            rows = signal_pt_scan(acc, sfmap, ex, ey, region)
            for r in rows:
                r.update(year=args.year, sample=sample, region=region)
            all_rows += rows
            plot_signal_scan(rows, args.year, sample, region, args.outdir)

    if all_rows:
        cp = os.path.join(args.outdir, f"signal_ptscan_{args.year}.csv")
        with open(cp, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(all_rows[0].keys()))
            w.writeheader(); w.writerows(all_rows)
        print(f"\nScan CSV -> {cp}")
    if summary:
        jp = os.path.join(args.outdir, f"signal_sf_summary_{args.year}.json")
        json.dump(summary, open(jp, "w"), indent=2)
        print(f"SF summary -> {jp}")


if __name__ == "__main__":
    main()
