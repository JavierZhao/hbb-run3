#!/usr/bin/env python3
"""
Plots for the low-pT rho-cut study from the histograms written by fill_rho_hists.py.

  1. mass_<v>_ptbins       : jet mass per pT bin (fail: data vs MC stack; pass: MC + signal),
                             with the mass at which rho = -2.1 marked at the pT-bin edges
  2. rho_<v>_ptbins        : rho per pT bin, same layout
  3. rho_<v>_shape_overlay : normalised rho shape, all pT bins overlaid (QCD MC fail, data fail)
  4. n2_vs_rho_<v>         : <N2> vs rho, all pT bins overlaid (QCD MC, data; fail)
  5. tf_vs_rho_<v>         : QCD-MC pass/fail ratio vs rho per pT bin
  6. rho_cut_table_<v>.csv : fraction kept by rho < X inside the fit mass window, per pT bin
"""
import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import mplhep as hep  # noqa: E402
import numpy as np  # noqa: E402

plt.style.use(hep.style.CMS)

BKG = [("QCD", "QCD", "#2a78d6"), ("Zjets", "Z+jets", "#1baf7a"),
       ("Wjets", "W+jets", "#eda100"), ("ttbar", r"$t\bar{t}$", "#6250d6")]
SIG = ("ggFbb", r"ggF H$\to$bb", "#eb6834")
# sequential blue ramp (light -> dark = low -> high pT)
RAMP = ["#86b6ef", "#6da7ec", "#5598e7", "#3987e5", "#2a78d6", "#256abf", "#1c5cab", "#184f95", "#0d366b"]
RHO_MIN, RHO_MAX = -6.0, -2.1
MWIN = (59.0, 220.0)  # fit observable range (setup_sr.json)
ALT_CUTS = [-2.3, -2.1, -2.0, -1.9, -1.8, -1.7, -1.5]
LUMI = {"2024": 109.08, "2022": 7.98, "2022EE": 26.67, "2023": 17.79, "2023BPix": 9.45}


def load(d, proc):
    p = d / f"{proc}.npz"
    return dict(np.load(p)) if p.exists() else None


def m_at_rho(rho, pt):
    return pt * np.exp(rho / 2)


def grid(npt):
    ncol = 3
    nrow = int(np.ceil(npt / ncol))
    fig, axs = plt.subplots(nrow, ncol, figsize=(7 * ncol, 5.6 * nrow), squeeze=False)
    return fig, axs.flatten()


def label(ax, year, extra="", right=False):
    hep.cms.label("Private Work", data=True, lumi=LUMI.get(year), year=year, ax=ax, fontsize=13)
    if extra:
        x, ha = (0.96, "right") if right else (0.04, "left")
        ax.text(x, 0.94, extra, transform=ax.transAxes, fontsize=13, va="top", ha=ha, zorder=5,
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.9, pad=2))


def stack_panel(h, key, edges, ic, ipt, ax, show_data, sig_scale):
    bottoms = np.zeros(len(edges) - 1)
    for proc, lab, col in BKG:
        if h.get(proc) is None:
            continue
        y = h[proc][key][ic, ipt]
        ax.stairs(bottoms + y, edges, baseline=bottoms, fill=True, color=col, alpha=0.85, label=lab)
        bottoms = bottoms + y
    if h.get(SIG[0]) is not None:
        s = h[SIG[0]][key][ic, ipt] * sig_scale
        ax.stairs(s, edges, color=SIG[2], lw=2, label=f"{SIG[1]} x{sig_scale:g}")
    if show_data and h.get("Jetdata") is not None:
        y = h["Jetdata"][key][ic, ipt]
        c = 0.5 * (edges[1:] + edges[:-1])
        ax.errorbar(c, y, yerr=np.sqrt(y), fmt="o", color="black", ms=3, label="Data")
    return bottoms


def plot_dist(h, var, kind, year, outdir):
    ref = h["QCD"]
    pt = ref["pt_bins"]
    edges = ref[f"{kind}_bins"]
    key = f"{kind}_{var}"
    for ic, cat in enumerate(["fail", "pass"]):
        fig, axs = grid(len(pt) - 1)
        for ipt in range(len(pt) - 1):
            ax = axs[ipt]
            stack_panel(h, key, edges, ic, ipt, ax, show_data=(cat == "fail"),
                        sig_scale=1000 if cat == "fail" else 50)
            lo, hi = pt[ipt], pt[ipt + 1]
            if kind == "mass":
                for p, ls in [(lo, "--"), (hi, ":")]:
                    ax.axvline(m_at_rho(RHO_MAX, p), color="black", ls=ls, lw=1.5,
                               label=fr"$\rho=-2.1$ at $p_T$={p:g}")
                ax.axvspan(*MWIN, color="0.9", zorder=-1)
                ax.set_xlabel(f"{'ParT generic mass' if var == 'parT' else 'soft-drop mass'} [GeV]")
            else:
                for r in (RHO_MIN, RHO_MAX):
                    ax.axvline(r, color="black", ls="--", lw=1.5)
                ax.set_xlabel(r"$\rho = 2\ln(m/p_T)$")
                ax.set_xlim(-8, -0.5)
            ax.set_ylabel("Events / bin")
            ax.set_yscale("log")
            ymin, ymax = ax.get_ylim()
            ax.set_ylim(max(ymin, 1e-1), ymax * 20)  # headroom for the region label
            label(ax, year, f"{cat}, {lo:g} < $p_T$ < {hi:g} GeV", right=True)
            if ipt == 0:
                ax.legend(fontsize=10, loc="lower center", ncol=2, frameon=True, facecolor="white",
                          edgecolor="none", framealpha=0.9)
        for ax in axs[len(pt) - 1:]:
            ax.set_visible(False)
        fig.tight_layout()
        for ext in ("png", "pdf"):
            fig.savefig(outdir / f"{kind}_{var}_ptbins_{cat}.{ext}", bbox_inches="tight")
        plt.close(fig)


def plot_shape_overlay(h, var, year, outdir):
    ref = h["QCD"]
    pt, edges = ref["pt_bins"], ref["rho_bins"]
    c = 0.5 * (edges[1:] + edges[:-1])
    panels = [("QCD", 0, "QCD MC, fail"), ("Jetdata", 0, "Data, fail"), ("QCD", 1, "QCD MC, pass"),
              (SIG[0], 1, f"{SIG[1]}, pass")]
    fig, axs = plt.subplots(1, 4, figsize=(28, 6.5))
    for ax, (proc, ic, title) in zip(axs, panels, strict=True):
        if h.get(proc) is None:
            continue
        for ipt in range(len(pt) - 1):
            y = h[proc][f"rho_{var}"][ic, ipt]
            if y.sum() <= 0:
                continue
            ax.stairs(y / y.sum() / np.diff(edges), edges, color=RAMP[ipt], lw=2,
                      label=f"{pt[ipt]:g}-{pt[ipt + 1]:g}")
        for r in (RHO_MIN, RHO_MAX):
            ax.axvline(r, color="black", ls="--", lw=1.5)
        ax.axvline(2 * np.log(0.4), color="0.4", ls=":", lw=1.5)
        ax.set_xlim(-8, -0.5)
        ax.set_xlabel(r"$\rho = 2\ln(m/p_T)$")
        ax.set_ylabel("Normalised")
        label(ax, year, title)
    axs[0].legend(title=r"$p_T$ [GeV]", fontsize=11, title_fontsize=11, loc="upper left",
                  bbox_to_anchor=(0.0, 0.85))
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(outdir / f"rho_{var}_shape_overlay.{ext}", bbox_inches="tight")
    plt.close(fig)


def profile(h3, edges_n2):
    """mean and error of N2 from (rho, n2) 2D histogram"""
    c = 0.5 * (edges_n2[1:] + edges_n2[:-1])
    sw = h3.sum(axis=-1)
    with np.errstate(divide="ignore", invalid="ignore"):
        mean = (h3 * c).sum(axis=-1) / sw
        var = (h3 * c**2).sum(axis=-1) / sw - mean**2
    return mean, sw, np.sqrt(np.maximum(var, 0))


def plot_n2(h, var, year, outdir):
    ref = h["QCD"]
    pt, re, ne = ref["pt_bins"], ref["rho_bins"], ref["n2_bins"]
    rc = 0.5 * (re[1:] + re[:-1])
    fig, axs = plt.subplots(1, 3, figsize=(21, 6.5))
    for ax, (proc, ic, title) in zip(axs, [("QCD", 0, "QCD MC, fail"), ("Jetdata", 0, "Data, fail"),
                                           (SIG[0], 1, f"{SIG[1]}, pass")], strict=True):
        if h.get(proc) is None:
            continue
        for ipt in range(len(pt) - 1):
            m, sw, _ = profile(h[proc][f"n2_{var}"][ic, ipt], ne)
            frac = sw / max(sw.sum(), 1e-12)
            ok = frac > 2e-3  # only bins with >0.2% of the pT-bin yield
            ax.plot(rc[ok], m[ok], "-", color=RAMP[ipt], lw=2, label=f"{pt[ipt]:g}-{pt[ipt + 1]:g}")
        for r in (RHO_MIN, RHO_MAX):
            ax.axvline(r, color="black", ls="--", lw=1.5)
        ax.set_xlim(-8, -0.5)
        ax.set_xlabel(r"$\rho = 2\ln(m/p_T)$")
        ax.set_ylabel(r"$\langle N_2^{1} \rangle$")
        label(ax, year, title)
    axs[0].legend(title=r"$p_T$ [GeV]", fontsize=11, title_fontsize=11, loc="lower left")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(outdir / f"n2_vs_rho_{var}.{ext}", bbox_inches="tight")
    plt.close(fig)


def plot_tf(h, var, year, outdir):
    q = h["QCD"]
    pt, re = q["pt_bins"], q["rho_bins"]
    rc = 0.5 * (re[1:] + re[:-1])
    fig, ax = plt.subplots(figsize=(9, 7))
    f, p = q[f"rho_{var}"][0], q[f"rho_{var}"][1]
    fw2, pw2 = q[f"rho_{var}_w2"][0], q[f"rho_{var}_w2"][1]
    for ipt in range(len(pt) - 1):
        with np.errstate(divide="ignore", invalid="ignore"):
            r = p[ipt] / f[ipt]
            err = r * np.sqrt(pw2[ipt] / p[ipt] ** 2 + fw2[ipt] / f[ipt] ** 2)
        ok = (f[ipt] > 0) & (p[ipt] > 0) & (err < 0.5 * r)
        ax.errorbar(rc[ok], r[ok], yerr=err[ok], fmt="o-", ms=3, lw=1.2, color=RAMP[ipt],
                    label=f"{pt[ipt]:g}-{pt[ipt + 1]:g}")
    for rr in (RHO_MIN, RHO_MAX):
        ax.axvline(rr, color="black", ls="--", lw=1.5)
    ax.set_xlim(-8, -0.5)
    ax.set_yscale("log")
    ax.set_xlabel(r"$\rho = 2\ln(m/p_T)$")
    ax.set_ylabel("QCD MC pass / fail")
    label(ax, year)
    ax.legend(title=r"$p_T$ [GeV]", fontsize=10, title_fontsize=10, ncol=2, loc="upper left",
              bbox_to_anchor=(0, 0.88))
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(outdir / f"tf_vs_rho_{var}.{ext}", bbox_inches="tight")
    plt.close(fig)


def cut_table(h, var, year, outdir):
    """fraction of events inside the fit mass window that survive rho < X (and rho > -6)."""
    ref = h["QCD"]
    pt, me = ref["pt_bins"], ref["mass_bins"]
    # use the rho histogram restricted to the mass window: approximate with mass & rho jointly via
    # the per-pT-bin mass histogram at bin-centre pT (exact cut evaluated per event in the tau21 skim)
    rows = ["process,cat,pt_lo,pt_hi," + ",".join(f"keep_rho<{c:g}" for c in ALT_CUTS) + ",mass_cut_at_lo,mass_cut_at_hi"]
    mc = 0.5 * (me[1:] + me[:-1])
    inwin = (mc > MWIN[0]) & (mc < MWIN[1])
    for proc, ic in [("QCD", 0), ("Jetdata", 0), ("QCD", 1), (SIG[0], 1), ("Zjets", 1)]:
        if h.get(proc) is None:
            continue
        for ipt in range(len(pt) - 1):
            ptc = pt[ipt] + 0.3 * (pt[ipt + 1] - pt[ipt])  # pT point used by make_datacards validbins
            y = h[proc][f"mass_{var}"][ic, ipt]
            tot = y[inwin].sum()
            keep = [y[inwin & (mc < m_at_rho(c, ptc)) & (mc > m_at_rho(RHO_MIN, ptc))].sum() / tot
                    if tot > 0 else np.nan for c in ALT_CUTS]
            rows.append(f"{proc},{['fail', 'pass'][ic]},{pt[ipt]:g},{pt[ipt + 1]:g},"
                        + ",".join(f"{k:.3f}" for k in keep)
                        + f",{m_at_rho(RHO_MAX, pt[ipt]):.0f},{m_at_rho(RHO_MAX, pt[ipt + 1]):.0f}")
    (outdir / f"rho_cut_table_{var}.csv").write_text("\n".join(rows) + "\n")
    print("\n".join(rows))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", default="2024")
    ap.add_argument("--indir", default="hists")
    ap.add_argument("--outdir", default="figures")
    args = ap.parse_args()
    d = Path(args.indir) / args.year
    out = Path(args.outdir) / args.year
    out.mkdir(parents=True, exist_ok=True)
    h = {p: load(d, p) for p in [b[0] for b in BKG] + [SIG[0], "VBFbb", "Jetdata"]}
    for var in ["parT", "msd"]:
        plot_dist(h, var, "mass", args.year, out)
        plot_dist(h, var, "rho", args.year, out)
        plot_shape_overlay(h, var, args.year, out)
        plot_n2(h, var, args.year, out)
        plot_tf(h, var, args.year, out)
        cut_table(h, var, args.year, out)


if __name__ == "__main__":
    main()
