#!/usr/bin/env python3
"""
Data / QCD-MC ratio of <tau21> vs rho per pT bin (fail category), from the cached
plot_tau21.py histograms (hists/2024/tau21.npz).  Shows where MC stops describing the
substructure: flat ~0.96 below rho ~ -2.05, rising above.
"""
import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import mplhep as hep  # noqa: E402
import numpy as np  # noqa: E402

plt.style.use(hep.style.CMS)

PT_BINS = [300, 350, 400, 450, 500, 550, 600, 700, 800, 1200]
RHO_BINS = np.linspace(-8, 0, 81)
LUMI_FB = {"2024": 109.08, "2022": 7.98, "2022EE": 26.67, "2023": 17.79, "2023BPix": 9.45}
RAMP = ["#86b6ef", "#6da7ec", "#5598e7", "#3987e5", "#2a78d6", "#256abf", "#1c5cab", "#184f95", "#0d366b"]


def mean_tau21(H, p, v, ipt):
    sw = H[f"{p}_{v}"][0, ipt].sum(-1)
    n = H[f"{p}_{v}_n"][0, ipt]
    with np.errstate(divide="ignore", invalid="ignore"):
        m = H[f"{p}_{v}_swx"][0, ipt] / sw
    return np.where(n >= 50, m, np.nan)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", default="2024")
    ap.add_argument("--cache", default=None)
    ap.add_argument("--outdir", default=None)
    args = ap.parse_args()
    args.cache = args.cache or f"hists/{args.year}/tau21.npz"
    args.outdir = args.outdir or f"figures/{args.year}"
    H = dict(np.load(args.cache))
    rc = 0.5 * (RHO_BINS[1:] + RHO_BINS[:-1])
    fig, axs = plt.subplots(1, 2, figsize=(18, 7))
    for ax, v, xl in [(axs[0], "parT", r"$\rho = 2\ln(m_{ParT}/p_T)$"), (axs[1], "msd", r"$\rho = 2\ln(m_{SD}/p_T)$")]:
        for ipt in range(len(PT_BINS) - 1):
            r = mean_tau21(H, "data", v, ipt) / mean_tau21(H, "QCD", v, ipt)
            ok = np.isfinite(r) & (rc > -6.5)
            ax.plot(rc[ok], r[ok], "-", color=RAMP[ipt], lw=2, label=f"{PT_BINS[ipt]}-{PT_BINS[ipt + 1]}")
        ax.axhline(1.0, color="0.6", lw=1)
        for x, ls, lab in [(-2.1, "--", r"$\rho=-2.1$ (now)"), (-2.0, "-", r"$\rho=-2.0$ (proposed)"),
                           (2 * np.log(0.4), ":", r"cone edge $2\ln 0.4$")]:
            ax.axvline(x, color="black", ls=ls, lw=1.5, label=lab)
        ax.set_xlim(-6.5, -1.3)
        ax.set_ylim(0.85, 1.25)
        ax.set_xlabel(xl)
        ax.set_ylabel(r"Data / QCD MC  $\langle\tau_{21}\rangle$")
        hep.cms.label("Private Work", data=True, lumi=LUMI_FB.get(args.year), year=args.year, ax=ax, fontsize=13)
        ax.text(0.04, 0.92, "fail category", transform=ax.transAxes, fontsize=14, va="top")
    axs[0].legend(title=r"$p_T$ [GeV]", fontsize=10, title_fontsize=10, ncol=2, loc="upper left",
                  bbox_to_anchor=(0.0, 0.86))
    fig.tight_layout()
    out = Path(args.outdir)
    for ext in ("png", "pdf"):
        fig.savefig(out / f"tau21_datamc_ratio.{ext}", bbox_inches="tight")


if __name__ == "__main__":
    main()
