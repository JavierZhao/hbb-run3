#!/usr/bin/env python3
"""
Data / QCD-MC <tau21> vs rho (ParT mass), fail category, one panel per year, pT >= --ptmin (default 400) GeV bins.
Ratios use the fixed-binning histograms cached by plot_tau21.py (hists/<year>/tau21.npz);
errors are the binomial-free spread estimate sigma(tau21)/sqrt(N) per sample, added in quadrature.
"""
import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import mplhep as hep  # noqa: E402
import numpy as np  # noqa: E402

plt.style.use(hep.style.CMS)

YEARS = ["2022", "2022EE", "2023", "2023BPix", "2024"]
LUMI_FB = {"2024": 109.08, "2022": 7.98, "2022EE": 26.67, "2023": 17.79, "2023BPix": 9.45}
PT_BINS = [300, 350, 400, 450, 500, 550, 600, 700, 800, 1200]
RHO_BINS = np.linspace(-8, 0, 81)
T21_BINS = np.linspace(0, 1, 41)
RAMP = ["#86b6ef", "#6da7ec", "#5598e7", "#3987e5", "#2a78d6", "#256abf", "#1c5cab", "#184f95", "#0d366b"]


def mean_err(H, p, ipt, v="parT"):
    h = H[f"{p}_{v}"][0, ipt]  # (rho, tau21)
    c = 0.5 * (T21_BINS[1:] + T21_BINS[:-1])
    sw = h.sum(-1)
    n = H[f"{p}_{v}_n"][0, ipt]
    with np.errstate(divide="ignore", invalid="ignore"):
        m = (h * c).sum(-1) / sw
        sd = np.sqrt(np.maximum((h * c**2).sum(-1) / sw - m**2, 0))
        e = sd / np.sqrt(n)
    ok = n >= 50
    return np.where(ok, m, np.nan), np.where(ok, e, np.nan)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--years", nargs="+", default=YEARS)
    ap.add_argument("--outdir", default="figures/all_years")
    ap.add_argument("--ptmin", type=int, default=400, choices=PT_BINS[:-1], help="lowest pT bin edge shown")
    args = ap.parse_args()
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    rc = 0.5 * (RHO_BINS[1:] + RHO_BINS[:-1])
    fig, axs = plt.subplots(1, len(args.years), figsize=(6.2 * len(args.years), 6), sharey=True)
    for ax, y in zip(axs, args.years, strict=True):
        H = dict(np.load(f"hists/{y}/tau21.npz"))
        for ipt in range(PT_BINS.index(args.ptmin), len(PT_BINS) - 1):
            md, ed = mean_err(H, "data", ipt)
            mm, em = mean_err(H, "QCD", ipt)
            r = md / mm
            er = r * np.sqrt((ed / md) ** 2 + (em / mm) ** 2)
            ok = np.isfinite(r) & (rc > -3.6) & (rc < -1.3) & (er < 0.05)
            ax.errorbar(rc[ok], r[ok], yerr=er[ok], fmt="-", lw=1.6, color=RAMP[ipt], elinewidth=0.8,
                        label=f"{PT_BINS[ipt]}-{PT_BINS[ipt + 1]}")
        ax.axhline(1.0, color="0.6", lw=1)
        for x, ls in [(-2.1, "--"), (-2.0, "-"), (2 * np.log(0.4), ":")]:
            ax.axvline(x, color="black", ls=ls, lw=1.3)
        ax.set_xlim(-3.6, -1.3)
        ax.set_ylim(0.85, 1.25)
        ax.set_xlabel(r"$\rho = 2\ln(m_{ParT}/p_T)$")
        hep.cms.label("Private Work", data=True, lumi=LUMI_FB[y], year=y, ax=ax, fontsize=12)
    axs[0].set_ylabel(r"Data / QCD MC  $\langle\tau_{21}\rangle$, fail")
    axs[0].legend(title=r"$p_T$ [GeV]  (dashed $-2.1$, solid $-2.0$, dotted cone edge)", fontsize=10,
                  title_fontsize=10, ncol=2, loc="upper left")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(out / f"tau21_datamc_ratio_years{'' if args.ptmin == 400 else f'_pt{args.ptmin}'}.{ext}", bbox_inches="tight")


if __name__ == "__main__":
    main()
