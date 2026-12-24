"""Build per-trigger LaTeX tables for the AN in the Run 2 AN-19-273 Table 3 style.

For each (year, txbb_region, MC denominator), emit one compact table where:
  - rows: each jet HLT path plus a final "Combined (OR)" row
  - columns: per-era data efficiency + a single MC column
  - cells: efficiency with its per-cell statistical uncertainty, in physics
    parenthetical notation (0.526(16) == 0.526 +- 0.016), if the _err
    companion CSV is present; falls back to a bare 2-decimal value with no
    uncertainty otherwise (reviewer item 5 asked for exactly this addition).
  - leftmost header column is stacked "era / trigger"

Source data: per_era_efficiency_<year>_Inclusive_<region>_<mc>.csv (and its
_err.csv companion, written alongside it by
scale_factor_2d.generate_per_era_efficiency_csv / build_per_era_csvs.py)
under sf_2d_<year>/output/<year>/Inclusive/<region>/<mc>/.

Output: a single file `per_trigger_tables.tex` under
   <an-dir>/sections/samples/
that contains every table back-to-back; trigger.tex pulls it in with one
\\input.

Usage:
    python3 make_per_trigger_tables.py --an-dir /path/to/HbbRun3_AN
"""
from __future__ import annotations
import argparse
import csv
import os
import sys
from collections import OrderedDict

YEARS = ["2022", "2022EE", "2023", "2023BPix", "2024"]
REGIONS = ["fail", "pass_bb", "pass_cc"]
MCS = ["ttbar", "qcd_muenriched"]
# set by --tag: the per-production suffix on the MC directory names
MC_TAG = ""

REGION_LABEL = {"fail": "fail", "pass_bb": "pass-bb", "pass_cc": "pass-cc"}
# --scheme txbb: TXbb bins of the candidate jet (resplit_txbb.py)
TXBB_REGIONS = ["txbb_lt04", "txbb_04to06", "txbb_ge06"]
REGION_LABEL.update({"txbb_lt04": r"$TX_{bb} < 0.4$", "txbb_04to06": r"$0.4 \le TX_{bb} < 0.6$",
                     "txbb_ge06": r"$TX_{bb} \ge 0.6$"})
MC_LABEL = {"ttbar": r"\ttbar", "qcd_muenriched": r"QCD $\mu$-enriched"}


def _read_csv_as_dict(path):
    with open(path) as f:
        rows = list(csv.reader(f))
    header = rows[0]
    out = OrderedDict()
    for row in rows[1:]:
        trig = row[0]
        out[trig] = {col: float(val) for col, val in zip(header[1:], row[1:])}
    return header, out


def _latex_escape(s):
    return s.replace("_", r"\_")


def _format(eff, err=None):
    """'0.526(16)' (physics parenthetical notation, 3 decimals) if `err` is
    given, else a bare 2-decimal value (Run 2 AN style, no uncertainty)."""
    if err is None:
        return f"{eff:.2f}"
    digits = round(err * 1000)
    if digits <= 0:
        return f"{eff:.3f}"
    return f"{eff:.3f}({digits:d})"


def build_table_for(year, region, mc, sf_dir):
    """Return LaTeX `table` env for (year, region, mc), or None if input missing."""
    mc_dir = f"{mc}{MC_TAG}"
    base = os.path.join(
        sf_dir, f"sf_2d_{year}", "output", year, "Inclusive", region, mc_dir
    )
    eff_path = os.path.join(
        base, f"per_era_efficiency_{year}_Inclusive_{region}_{mc_dir}.csv"
    )
    if not os.path.exists(eff_path):
        return None

    eff_hdr, eff = _read_csv_as_dict(eff_path)
    eras_plus_mc = eff_hdr[1:]
    eras = [c for c in eras_plus_mc if c != "MC"]
    if "MC" not in eras_plus_mc:
        return None

    err_path = os.path.join(
        base, f"per_era_efficiency_{year}_Inclusive_{region}_{mc_dir}_err.csv"
    )
    err = None
    if os.path.exists(err_path):
        _, err = _read_csv_as_dict(err_path)
        if set(err) != set(eff):
            err = None  # mismatched rows -- fall back rather than risk misalignment
    if err is None:
        # the fallback caption is legitimate only when there is no _err.csv;
        # say so loudly, since a silent fallback once dropped every uncertainty
        print(f"  WARNING: no usable {os.path.basename(err_path)} -- "
              f"{year}/{region}/{mc_dir} table printed without uncertainties")

    # Column spec: `l` for trigger column, `c` for each era + MC
    col_spec = "l" + "c" * (len(eras) + 1)
    era_header = " & ".join([r"era"] + eras + ["MC"]) + r" \\"
    trigger_header_row = r"trigger \\"

    body_lines = []
    for trig, eff_row in eff.items():
        err_row = err[trig] if err is not None else None
        cells = [_latex_escape(trig)]
        for e in eras:
            cells.append(_format(eff_row[e], err_row[e] if err_row else None))
        cells.append(_format(eff_row["MC"], err_row["MC"] if err_row else None))
        body_lines.append(" & ".join(cells) + r" \\")

    unc_sentence = (
        f"Cells are given as $\\varepsilon(\\sigma)$, i.e.\\ the efficiency with "
        f"its statistical uncertainty in the last two digits (e.g.\\ 0.526(16) "
        f"means $0.526\\pm0.016$)."
        if err is not None else
        f"Statistical uncertainties on individual cells are at the few-percent "
        f"level."
    )
    caption = (
        f"Trigger efficiency in data and simulation for the {year} "
        f"\\textit{{{REGION_LABEL[region]}}} region with the "
        f"{MC_LABEL[mc]} simulation denominator. "
        f"Trigger efficiencies are measured inclusively in the AK8 jet "
        f"kinematic region: $450 \\le \\pt < 1200$ GeV and "
        f"$40 \\le \\msd < 300$ GeV. "
        f"{unc_sentence} "
        f"The lumi-weighted scale factor for this (year, region, "
        f"denominator) combination is given in Table~\\ref{{tab:trig_sf}}."
    )
    label = f"tab:trig_per_{year}_{region}_{mc}"

    tabular = (
        f"\\begin{{tabular}}{{{col_spec}}}\n"
        "        \\hline\n"
        "        " + era_header + "\n"
        "        " + trigger_header_row + "\n"
        "        \\hline\n"
        + "\n".join("        " + line for line in body_lines) + "\n"
        "        \\hline\n"
        "    \\end{tabular}"
    )
    # 3+ era columns (2022EE, 2024): the parenthetical-error cells run wider
    # than \textwidth at full size (2024's 8-column tables were already
    # overfull by ~90pt even at bare 2-decimal precision). \resizebox
    # guarantees the table fits regardless of exact cell width, rather than
    # hand-tuning a font size per table width.
    if len(eras) >= 3:
        tabular = f"\\resizebox{{\\textwidth}}{{!}}{{\n    {tabular}\n    }}"

    tex = (
        "\\begin{table}[h]\n"
        "    \\centering\n"
        f"    {tabular}\n"
        f"    \\caption{{{caption}}}\n"
        f"    \\label{{{label}}}\n"
        "\\end{table}\n"
    )
    return tex


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sf-dir",
                    default=os.path.dirname(os.path.abspath(__file__)))
    ap.add_argument("--tag", default="",
                    help="production suffix on the MC dirs, e.g. _mu55")
    ap.add_argument("--an-dir", required=True,
                    help="Path to HbbRun3_AN repo (LaTeX project root)")
    ap.add_argument("--mc-label", nargs=2, action="append", default=[], metavar=("MC", "LATEX"),
                    help="caption label override, e.g. --mc-label ttbar '\\ttbar (tight)'")
    ap.add_argument("--out",
                    default="sections/samples/per_trigger_tables.tex",
                    help="Output file path under --an-dir")
    ap.add_argument("--scheme", choices=["tagger", "txbb"], default="tagger",
                    help="categories: fail/pass_bb/pass_cc or the TXbb bins")
    args = ap.parse_args()
    globals()['MC_TAG'] = args.tag
    if args.scheme == "txbb":
        REGIONS[:] = TXBB_REGIONS
    MC_LABEL.update(dict(args.mc_label))

    out_path = os.path.join(args.an_dir, args.out)
    os.makedirs(os.path.dirname(out_path), exist_ok=True)

    lines = [
        "% Auto-generated by make_per_trigger_tables.py; do not edit by hand.",
        "% Re-run the generator after each fresh SF production round.",
        "",
    ]
    written = []
    missing = []
    for year in YEARS:
        for region in REGIONS:
            for mc in MCS:
                tex = build_table_for(year, region, mc, args.sf_dir)
                if tex is None:
                    missing.append((year, region, mc))
                    continue
                lines.append(tex)
                written.append((year, region, mc))

    with open(out_path, "w") as f:
        f.write("\n".join(lines) + "\n")

    print(f"Wrote {len(written)} table(s) -> {out_path}")
    for y, r, m in written:
        print(f"  {y} / {r} / {m}")
    if missing:
        print(f"\n{len(missing)} table(s) missing CSV inputs (will appear on next run):")
        for y, r, m in missing:
            print(f"  - {y} / {r} / {m}")


if __name__ == "__main__":
    main()
