"""Build the AN appendix gallery of trigger SF maps and efficiency projections.

Fulfils the two TODOs in sections/samples/trigger.tex, which promise "the
complete set of maps and projections across all years, categories, and
simulation denominators ... collected in a dedicated appendix".

Copies the figures produced by scale_factor_2d.py (or regenerated from merged
coffea by regenerate_figures_from_coffea.py) out of

    <sf-dir>/sf_2d_<Y>/figures_sf_2d/<Y>/Inclusive/<region>/<mc>/*.png

into the AN tree under a flat naming scheme, and writes the appendix .tex.

One figure per (year, region, denominator), containing four stacked panels:
the 2D SF map and the efficiency projections vs pT, mSD and tagger score. The
source panels are wide (aspect ratio ~2.6-3.5), so they are laid out one per
row at near-full text width rather than in a grid, which would render them
illegible.

Combinations with no figures on disk are skipped and reported, so a missing
production shows up as an explicit warning rather than a broken \\includegraphics.

Usage:
    python3 make_trigger_appendix.py \
        --sf-dir . --an-dir ../../HbbRun3_AN
"""
from __future__ import annotations
import argparse
import os
import shutil

YEARS = ["2022", "2022EE", "2023", "2023BPix", "2024"]
REGIONS = [("fail", "fail"), ("pass_bb", "pass-bb"), ("pass_cc", "pass-cc")]
TXBB_REGIONS = [("txbb_lt04", r"$TX_{bb} < 0.4$"), ("txbb_04to06", r"$0.4 \le TX_{bb} < 0.6$"),
                ("txbb_ge06", r"$TX_{bb} \ge 0.6$")]
DENOMS = [("ttbar", r"\ttbar"), ("qcd_muenriched", r"QCD multijet ($\mu$-enriched)")]

# source basename -> (flat suffix, one-line description for the caption)
PANELS = [
    ("scale_factor_pt_vs_msd_2d.png", "sfmap",
     "2D scale factor map in ($\\msd$, $\\pt$)"),
    ("efficiency_vs_pt.png", "effpt",
     "per-trigger efficiency vs.\\ $\\pt$"),
    ("efficiency_vs_msd.png", "effmsd",
     "per-trigger efficiency vs.\\ $\\msd$"),
    ("efficiency_vs_score.png", "effscore",
     "per-trigger efficiency vs.\\ $TX_{bbcc}$ score"),
]

YEAR_LABEL = {"2022": "2022", "2022EE": "2022EE", "2023": "2023",
              "2023BPix": "2023BPix", "2024": "2024"}


FIG_SUBDIR = "figures_sf_2d"
LABELS_ARE_REGIONS = False  # --denom-label names control regions, not just the MC


def src_dir(sf_dir, year, region, mc):
    return os.path.join(sf_dir, f"sf_2d_{year}", FIG_SUBDIR,
                        year, "Inclusive", region, mc)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sf-dir", default=os.path.dirname(os.path.abspath(__file__)))
    ap.add_argument("--an-dir", required=True)
    ap.add_argument("--rel-dir", default="sections/appendices/trigger_sf",
                    help="Path inside the AN tree for the appendix.")
    ap.add_argument("--fig-subdir", default="figures_sf_2d",
                    help="figure tree under sf_2d_<Y>/ (e.g. figures_sf_2d_annom)")
    ap.add_argument("--denom-label", nargs=2, action="append", default=[], metavar=("MC", "LATEX"),
                    help="caption label override for a denominator")
    ap.add_argument("--intro", default=None, help="file with the appendix introduction (LaTeX)")
    ap.add_argument("--scheme", choices=["tagger", "txbb"], default="tagger",
                    help="categories: fail/pass_bb/pass_cc or the TXbb bins (resplit_txbb.py)")
    args = ap.parse_args()
    global FIG_SUBDIR, DENOMS, LABELS_ARE_REGIONS
    if args.scheme == "txbb":
        REGIONS[:] = TXBB_REGIONS
    FIG_SUBDIR = args.fig_subdir
    over = dict(args.denom_label)
    LABELS_ARE_REGIONS = bool(over)
    DENOMS = [(mc, over.get(mc, lab)) for mc, lab in DENOMS]
    if over:  # overrides also set the order (nominal first)
        DENOMS.sort(key=lambda d: list(over).index(d[0]) if d[0] in over else len(over))

    out_dir = os.path.join(args.an_dir, args.rel_dir)
    plots_dir = os.path.join(out_dir, "plots")
    os.makedirs(plots_dir, exist_ok=True)

    body, missing, copied = [], [], 0

    intro = open(args.intro).read() if args.intro else None
    body.append(intro if intro else r"""\clearpage
\numberwithin{figure}{section}
\numberwithin{table}{section}
\section{Trigger scale factor maps and efficiency projections}
\label{sec:app_trigger_sf}

This appendix collects the complete set of jet-trigger scale factor maps and
efficiency projections, for every year, analysis category
(\textit{fail} / \textit{pass-bb} / \textit{pass-cc}) and simulation
denominator (\ttbar and QCD muon-enriched multijet). The integrated
combined-OR scale factors derived from these maps are summarised in
Table~\ref{tab:trig_sf}, and the per-trigger, per-era efficiencies behind them
in Tables~\ref{tab:trig_per_2022_fail_ttbar} and following.

Each figure shows, from top to bottom: the 2D scale factor map in
($\msd$, $\pt$); and the per-trigger efficiency in data and simulation
projected onto $\pt$, $\msd$ and the $TX_{bbcc}$ tagger score. In the
projection panels the left column is data and the right column simulation.
The corresponding per-bin statistical-uncertainty maps are produced by the
same code path and are available in the analysis output.
""")

    for year in YEARS:
        body.append(f"\n\\subsection{{{YEAR_LABEL[year]}}}\n")
        for mc, mc_label in DENOMS:
            for region, region_label in REGIONS:
                d = src_dir(args.sf_dir, year, region, mc)
                panels, descs = [], []
                for basename, suffix, desc in PANELS:
                    s = os.path.join(d, basename)
                    if not os.path.exists(s):
                        continue
                    flat = f"{year}_{region}_{mc}_{suffix}.png"
                    shutil.copy2(s, os.path.join(plots_dir, flat))
                    panels.append(flat)
                    descs.append(desc)
                    copied += 1
                if not panels:
                    missing.append(f"{year}/{region}/{mc}")
                    continue

                lines = [r"\begin{figure}[p]", r"    \centering"]
                for flat in panels:
                    lines.append(
                        f"    \\includegraphics[width=0.92\\linewidth]"
                        f"{{{args.rel_dir}/plots/{flat}}}\\\\")
                what = "; ".join(descs)
                lines.append(
                    f"    \\caption{{{YEAR_LABEL[year]}, \\textit{{{region_label}}} "
                    f"category, {mc_label}{'' if LABELS_ARE_REGIONS else ' denominator'}. From top to bottom: {what}.}}")
                lines.append(
                    f"    \\label{{fig:app_trigsf_{year}_{region}_{mc}}}")
                lines.append(r"\end{figure}")
                body.append("\n".join(lines) + "\n")

    tex_path = os.path.join(out_dir, "trigger_sf.tex")
    with open(tex_path, "w") as f:
        f.write("% Auto-generated by make_trigger_appendix.py; do not edit by hand.\n"
                "% Re-run the generator after each fresh SF production round.\n\n")
        f.write("\n".join(body))

    print(f"Wrote {tex_path}")
    print(f"Copied {copied} figures -> {plots_dir}")
    n_expected = len(YEARS) * len(REGIONS) * len(DENOMS)
    print(f"Figure blocks: {n_expected - len(missing)}/{n_expected}")
    if missing:
        print("\nMISSING (no figures on disk, skipped):")
        for m in missing:
            print(f"  {m}")
    print(f"\nAdd to AN-22-031.tex after \\appendix:\n"
          f"  \\input{{{args.rel_dir}/trigger_sf}}")


if __name__ == "__main__":
    main()
