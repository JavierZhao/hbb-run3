#!/usr/bin/env python3
"""
tau21 = tau2/tau1 of the candidate jet vs rho in pT bins, from the tau21_skim.py condor outputs
(tau21_out/<dataset>_<i>.parquet + _meta.json). Histograms are filled file by file (the data
sample alone is ~70M rows) and cached in hists/2024/tau21.npz.

  tau21_vs_rho_<v>  : <tau21> vs rho, all pT bins overlaid (QCD MC / data fail, QCD MC / ggF H->bb pass)
  tau21_2d_<proc>   : 2D tau21 vs rho per pT bin (fail, column-normalised)
  tau21_rho_slices  : tau21 shape in rho slices around the boundary, per pT bin (QCD MC + data, fail)
  tau21_vs_rho_<v>.csv : the profile numbers
"""
import argparse
import json
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import mplhep as hep  # noqa: E402
import numpy as np  # noqa: E402
import pyarrow.parquet as pq  # noqa: E402

plt.style.use(hep.style.CMS)

XSEC = {"QCD_HT-200to400": 1963000.0, "QCD_HT-400to600": 94870.0, "QCD_HT-600to800": 13420.0,
        "QCD_HT-800to1000": 2992.0, "QCD_HT-1000to1200": 879.1, "QCD_HT-1200to1500": 384.5,
        "QCD_HT-1500to2000": 125.5, "QCD_HT-2000": 25.78,
        "GluGluHto2B_PT-200_M-125": 0.5246 * (43.92 / 27.8) * 5.760e-01}
LUMI_FB = {"2024": 109.08, "2022": 7.98, "2022EE": 26.67, "2023": 17.79, "2023BPix": 9.45}
YEAR = "2024"  # set in main()
WP = 0.82
PT_BINS = np.array([300, 350, 400, 450, 500, 550, 600, 700, 800, 1200], dtype=float)
RHO_BINS = np.linspace(-8, 0, 81)
T21_BINS = np.linspace(0, 1, 41)
RAMP = ["#86b6ef", "#6da7ec", "#5598e7", "#3987e5", "#2a78d6", "#256abf", "#1c5cab", "#184f95", "#0d366b"]
SLICES = [(-3.0, -2.5, "#86b6ef"), (-2.5, -2.1, "#2a78d6"), (-2.1, -1.8, "#eb6834"), (-1.8, -1.2, "#e34948")]
PROCS = ["QCD", "data", "ggFbb"]
RHOVARS = ["parT", "msd"]
NPT, NRHO, NT = len(PT_BINS) - 1, len(RHO_BINS) - 1, len(T21_BINS) - 1


def proc_of(ds):
    return "data" if ds.startswith("JetMET") else ("QCD" if ds.startswith("QCD") else "ggFbb")


def fill(indir: Path, jet_only=False):
    metas = sorted(indir.glob("*_meta.json"))
    tags = [m.name[: -len("_meta.json")] for m in metas if (indir / f"{m.name[:-10]}.parquet").exists()]
    sumw = defaultdict(float)
    for t in tags:
        sumw[t.rsplit("_", 1)[0]] += json.loads((indir / f"{t}_meta.json").read_text())["sumw"]
    H = {f"{p}_{v}": np.zeros((2, NPT, NRHO, NT)) for p in PROCS for v in RHOVARS}
    H |= {f"{p}_{v}_swx": np.zeros((2, NPT, NRHO)) for p in PROCS for v in RHOVARS}
    H |= {f"{p}_{v}_n": np.zeros((2, NPT, NRHO)) for p in PROCS for v in RHOVARS}
    for i, t in enumerate(tags):
        ds = t.rsplit("_", 1)[0]
        p = proc_of(ds)
        tab = pq.read_table(indir / f"{t}.parquet")
        if tab.num_rows == 0:
            continue
        d = {c: tab.column(c).to_numpy().astype(np.float64) for c in
             ["pt", "msd", "mParT", "tau1", "tau2", "xbbxcc", "genWeight"]}
        w = np.ones_like(d["pt"]) if p == "data" else d["genWeight"] * XSEC[ds] * LUMI_FB[YEAR] * 1e3 / sumw[ds]
        ok = d["tau1"] > 0
        if jet_only:  # jet/HT trigger paths only (column written by the year-aware skim)
            ok &= tab.column("trig_jet").to_numpy()
        t21 = np.clip(np.where(ok, d["tau2"] / np.where(ok, d["tau1"], 1), 0), 0, 1 - 1e-9)
        ipt = np.digitize(d["pt"], PT_BINS) - 1
        cat = (d["xbbxcc"] > WP).astype(int)
        ok &= (ipt >= 0) & (ipt < NPT)
        for v, m in [("parT", d["mParT"]), ("msd", d["msd"])]:
            rho = np.clip(2 * np.log(np.clip(m, 1e-3, None) / d["pt"]), RHO_BINS[0], RHO_BINS[-1] - 1e-9)
            irho = np.digitize(rho, RHO_BINS) - 1
            it = np.digitize(t21, T21_BINS) - 1
            s = ok
            np.add.at(H[f"{p}_{v}"], (cat[s], ipt[s], irho[s], it[s]), w[s])
            np.add.at(H[f"{p}_{v}_swx"], (cat[s], ipt[s], irho[s]), w[s] * t21[s])
            np.add.at(H[f"{p}_{v}_n"], (cat[s], ipt[s], irho[s]), 1)
        if i % 25 == 0:
            print(f"  {i}/{len(tags)} {t}")
    return H


def label(ax, extra="", data=True):
    hep.cms.label("Private Work", data=data, lumi=LUMI_FB[YEAR], year=YEAR, ax=ax, fontsize=13)
    if extra:
        ax.text(0.04, 0.92, extra, transform=ax.transAxes, fontsize=13, va="top")


def plot_profiles(H, v, outdir):
    rc = 0.5 * (RHO_BINS[1:] + RHO_BINS[:-1])
    panels = [("QCD", 0, "QCD MC, fail"), ("data", 0, f"Data (1/4 of {YEAR}), fail"),
              ("QCD", 1, "QCD MC, pass"), ("ggFbb", 1, r"ggF H$\to$bb, pass")]
    fig, axs = plt.subplots(1, 4, figsize=(28, 6.5))
    rows = ["sample,cat,pt_lo,pt_hi,rho,mean_tau21,frac,n"]
    for ax, (p, ic, title) in zip(axs, panels, strict=True):
        sw = H[f"{p}_{v}"][ic].sum(axis=-1)
        swx, n = H[f"{p}_{v}_swx"][ic], H[f"{p}_{v}_n"][ic]
        for ipt in range(NPT):
            with np.errstate(divide="ignore", invalid="ignore"):
                m = swx[ipt] / sw[ipt]
                frac = sw[ipt] / max(sw[ipt].sum(), 1e-12)
            ok = (frac > 2e-3) & (n[ipt] >= 20)
            ax.plot(rc[ok], m[ok], "-", color=RAMP[ipt], lw=2, label=f"{PT_BINS[ipt]:g}-{PT_BINS[ipt + 1]:g}")
            rows += [f"{p},{['fail', 'pass'][ic]},{PT_BINS[ipt]:g},{PT_BINS[ipt + 1]:g},{r:.2f},{mm:.4f},{f:.4f},{nn:.0f}"
                     for r, mm, f, nn in zip(rc[ok], m[ok], frac[ok], n[ipt][ok], strict=True)]
        for r in (-6, -2.1):
            ax.axvline(r, color="black", ls="--", lw=1.5)
        ax.axvline(2 * np.log(0.4), color="0.4", ls=":", lw=1.5)
        ax.set_xlim(-8, -0.5)
        ax.set_ylim(0.2, 0.9)
        ax.set_xlabel(r"$\rho = 2\ln(m_{ParT}/p_T)$" if v == "parT" else r"$\rho = 2\ln(m_{SD}/p_T)$")
        ax.set_ylabel(r"$\langle \tau_{21} \rangle$")
        label(ax, title, data=(p == "data"))
    axs[0].legend(title=r"$p_T$ [GeV]", fontsize=11, title_fontsize=11, loc="lower left")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(outdir / f"tau21_vs_rho_{v}.{ext}", bbox_inches="tight")
    plt.close(fig)
    (outdir / f"tau21_vs_rho_{v}.csv").write_text("\n".join(rows) + "\n")


def plot_2d(H, p, outdir):
    fig, axs = plt.subplots(3, 3, figsize=(21, 16.5))
    for ipt, ax in enumerate(axs.flatten()):
        hh = H[f"{p}_parT"][0, ipt]
        colsum = hh.sum(axis=1, keepdims=True)
        with np.errstate(divide="ignore", invalid="ignore"):
            hn = np.where(colsum > 0, hh / colsum, np.nan)
        ax.pcolormesh(RHO_BINS, T21_BINS, hn.T, cmap="Blues", vmin=0, vmax=0.12)
        for r in (-6, -2.1):
            ax.axvline(r, color="black", ls="--", lw=1.5)
        ax.set_xlim(-8, -0.5)
        ax.set_xlabel(r"$\rho = 2\ln(m_{ParT}/p_T)$")
        ax.set_ylabel(r"$\tau_{21}$")
        label(ax, f"{'QCD MC' if p == 'QCD' else 'Data'}, fail, {PT_BINS[ipt]:g}-{PT_BINS[ipt + 1]:g} GeV",
              data=(p == "data"))
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(outdir / f"tau21_2d_{p}.{ext}", bbox_inches="tight")
    plt.close(fig)


def plot_slices(H, outdir):
    fig, axs = plt.subplots(3, 3, figsize=(21, 16.5))
    c = 0.5 * (T21_BINS[1:] + T21_BINS[:-1])
    rc = 0.5 * (RHO_BINS[1:] + RHO_BINS[:-1])
    for ipt, ax in enumerate(axs.flatten()):
        for lo, hi, col in SLICES:
            sel = (rc > lo) & (rc < hi)
            for p in ("QCD", "data"):
                y = H[f"{p}_parT"][0, ipt][sel].sum(axis=0)
                if y.sum() <= 0:
                    continue
                y = y / y.sum()
                if p == "QCD":
                    ax.stairs(y, T21_BINS, color=col, lw=2, label=f"{lo:g} < ρ < {hi:g}")
                else:
                    ax.plot(c, y, "o", color=col, ms=4)
        ax.set_xlabel(r"$\tau_{21}$")
        ax.set_ylabel("Normalised")
        label(ax, f"fail, {PT_BINS[ipt]:g}-{PT_BINS[ipt + 1]:g} GeV\nline: QCD MC, dots: data")
        if ipt == 0:
            ax.legend(fontsize=11, loc="upper right")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(outdir / f"tau21_rho_slices.{ext}", bbox_inches="tight")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", default="2024", choices=list(LUMI_FB))
    ap.add_argument("--indir", default=None, help="default: tau21_out (2024) or tau21_out/<year>")
    ap.add_argument("--cache", default=None, help="default: hists[_nobb]/<year>/tau21.npz")
    ap.add_argument("--outdir", default=None, help="default: figures[_nobb]/<year>")
    ap.add_argument("--jet-only", action="store_true", help="only events where a jet/HT path fired")
    ap.add_argument("--refill", action="store_true")
    args = ap.parse_args()
    global YEAR  # noqa: PLW0603
    YEAR = args.year
    sfx = "_nobb" if args.jet_only else ""
    args.indir = args.indir or ("tau21_out" if YEAR == "2024" else f"tau21_out/{YEAR}")
    args.cache = args.cache or f"hists{sfx}/{YEAR}/tau21.npz"
    args.outdir = args.outdir or f"figures{sfx}/{YEAR}"
    Path(args.cache).parent.mkdir(parents=True, exist_ok=True)
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    cache = Path(args.cache)
    if cache.exists() and not args.refill:
        H = dict(np.load(cache))
    else:
        H = fill(Path(args.indir), args.jet_only)
        np.savez_compressed(cache, **H)
    for p in PROCS:
        print(f"{p}: sumw fail {H[f'{p}_parT'][0].sum():.4g}, pass {H[f'{p}_parT'][1].sum():.4g}, "
              f"rows {H[f'{p}_parT_n'].sum():.0f}")
    for v in RHOVARS:
        plot_profiles(H, v, out)
    for p in ("QCD", "data"):
        plot_2d(H, p, out)
    plot_slices(H, out)


if __name__ == "__main__":
    main()
