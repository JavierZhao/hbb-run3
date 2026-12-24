"""LaTeX rows for tab:trig_sf / tab:trig_sf_era after the 2026-10-23 decision
(QCD mu-enriched, non-isolated muon = nominal; |nominal - tight ttbar| = sample
dependence), from the an_regen_annom.py CSVs, plus a machine-readable summary.

Uncertainties per (year, category):
    stat    statistical, data and simulation (nominal)
    sample  |SF(QCD mu) - SF(tight ttbar)|
    corr    |1 - alpha| of the nominal region (reference-trigger correlation), from
            threshold_report.py's threshold_sf.csv (method qcd_mu, 450-1200)
    total   quadrature sum

With --an-dir the rows are written into sections/samples/trigger.tex between the
"% BEGIN auto: an_tables_annom.py <table>" / "% END auto: <table>" markers.

Usage: python3 an_tables_annom.py [--scheme tagger|txbb] [--tag _annom] [--alpha-dir figures_threshold_v14_oct22] [--csv an_trig_sf_annom.csv] [--an-dir ../../HbbRun3_AN]
"""
import argparse, csv, math, os

HERE = os.path.dirname(os.path.abspath(__file__))
YEARS = ["2022", "2022EE", "2023", "2023BPix", "2024"]
REGIONS = ["fail", "pass_bb", "pass_cc"]
RLAB = {"fail": "fail", "pass_bb": "pass-bb", "pass_cc": "pass-cc"}
# --scheme txbb: TXbb bins of the candidate jet (resplit_txbb.py)
TXBB_REGIONS = ["txbb_lt04", "txbb_04to06", "txbb_ge06"]
RLAB.update({"txbb_lt04": "$< 0.4$", "txbb_04to06": "$0.4$--$0.6$", "txbb_ge06": "$\\ge 0.6$"})


def d(y, r, mc, tag):
    return os.path.join(HERE, f"sf_2d_{y}", "output", y, "Inclusive", r, f"{mc}{tag}")


def or_row(y, r, mc, tag):
    p = os.path.join(d(y, r, mc, tag), f"per_trigger_efficiency_{y}_Inclusive_{r}_{mc}{tag}.csv")
    for row in csv.DictReader(open(p)):
        if row["Trigger"] == "Combined (OR)":
            x = {k: float(v) for k, v in row.items() if k != "Trigger"}
            if x["Data_Pass"] == x["Data_Total"] > 0:  # zero binomial error: use 1/N for the data
                ed, em = 1.0 / x["Data_Total"], x["MC_Eff_Err"] / x["MC_Efficiency"]
                x["Scale_Factor_Err"] = x["Scale_Factor"] * math.hypot(ed / x["Data_Efficiency"], em)
            return x


def era_rows(y, r, mc, tag):
    base = os.path.join(d(y, r, mc, tag), f"per_era_efficiency_{y}_Inclusive_{r}_{mc}{tag}")
    E = {row["Trigger"]: row for row in csv.DictReader(open(base + ".csv"))}
    U = {row["Trigger"]: row for row in csv.DictReader(open(base + "_err.csv"))}
    e, u = E["Combined (OR)"], U["Combined (OR)"]
    em, um = float(e["MC"]), float(u["MC"])
    eras = [k for k in e if k not in ("Trigger", "MC")]
    cp = os.path.join(d(y, r, mc, tag), f"per_era_counts_{y}_Inclusive_{r}_{mc}{tag}.csv")
    N = {row["era"]: int(row["n_base"]) for row in csv.DictReader(open(cp))} if os.path.exists(cp) else {}

    def unc(era):  # every event passing gives a zero binomial error: use 1/N instead
        x = float(u[era])
        return (1.0 / N[era] if era in N and N[era] else float("nan")) if x == 0 and float(e[era]) == 1 else x
    return {era: (float(e[era]) / em, unc(era) / em) for era in eras}, um / em


def alphas(alpha_dir, scheme="tagger"):
    out = {}
    for y in YEARS:
        for row in csv.DictReader(open(os.path.join(HERE, alpha_dir, y, "threshold_sf.csv"))):
            if (row["scheme"], row["method"], row["kind"]) == (scheme, "qcd_mu", "cumulative") \
                    and float(row["lo"]) == 450:
                out[(y, row["cat"])] = float(row["alpha"])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="_annom")
    ap.add_argument("--alpha-dir", default="figures_threshold_v14_oct22")
    ap.add_argument("--csv", default="an_trig_sf_annom.csv")
    ap.add_argument("--an-dir", default=None)
    ap.add_argument("--scheme", choices=["tagger", "txbb"], default="tagger")
    a = ap.parse_args()
    if a.scheme == "txbb":
        REGIONS[:] = TXBB_REGIONS
    A = alphas(a.alpha_dir, a.scheme)
    rows = []
    for y in YEARS:
        for r in REGIONS:
            q, t = or_row(y, r, "qcd_muenriched", a.tag), or_row(y, r, "ttbar", a.tag)
            stat, sample, corr = q["Scale_Factor_Err"], abs(q["Scale_Factor"] - t["Scale_Factor"]), abs(1 - A[(y, r)])
            rows.append(dict(year=y, category=r, sf=q["Scale_Factor"], stat=stat, sample=sample, corr=corr,
                             total=math.sqrt(stat ** 2 + sample ** 2 + corr ** 2),
                             sf_ttbar_tight=t["Scale_Factor"], stat_ttbar_tight=t["Scale_Factor_Err"]))
    with open(os.path.join(HERE, a.csv), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

    T = []
    for y in YEARS:
        T.append(f"        \\multirow{{3}}{{*}}{{{y}}}")
        for x in (x for x in rows if x["year"] == y):
            T.append(f"            & {RLAB[x['category']]:7s} & ${x['sf']:.4f} \\pm {x['stat']:.4f}$ "
                     f"& ${x['sf_ttbar_tight']:.4f} \\pm {x['stat_ttbar_tight']:.4f}$ "
                     f"& ${x['sample']:.4f}$ & ${x['corr']:.4f}$ & ${x['total']:.4f}$ \\\\")
        T.append("        \\hline")
    print("% tab:trig_sf rows"); print("\n".join(T))

    TE = []
    for y in YEARS:
        TE.append(f"        \\multicolumn{{4}}{{|l|}}{{{y}}} \\\\\n        \\hline")
        per = {r: era_rows(y, r, "qcd_muenriched", a.tag) for r in REGIONS}
        for era in per[REGIONS[0]][0]:
            cells = " & ".join(f"${per[r][0][era][0]:.4f} \\pm {per[r][0][era][1]:.4f}$" for r in REGIONS)
            TE.append(f"        {era} & {cells} \\\\")
        TE.append("        \\hline")
        q = {r: or_row(y, r, "qcd_muenriched", a.tag) for r in REGIONS}
        cm = " & ".join(f"$\\pm {q[r]['Scale_Factor'] * per[r][1]:.4f}$" for r in REGIONS)
        TE.append(f"        common MC stat. & {cm} \\\\\n        \\hline")
    print("\n% tab:trig_sf_era rows (nominal)"); print("\n".join(TE))

    if a.an_dir:
        p = os.path.join(a.an_dir, "sections", "samples", "trigger.tex")
        tex = open(p).read()
        for name, body in (("trig_sf", T), ("trig_sf_era", TE)):
            b0 = f"% BEGIN auto: an_tables_annom.py {name}\n"; b1 = f"% END auto: {name}"
            i0, i1 = tex.index(b0) + len(b0), tex.index(b1)
            tex = tex[:i0] + "\n".join(body) + "\n" + tex[i1:]
        open(p, "w").write(tex)
        print("->", p)

    print("\n% summary")
    for x in rows:
        print(f"  {x['year']:8s} {x['category']:8s} SF {x['sf']:.4f}  stat {x['stat']:.4f}  sample {x['sample']:.4f}  "
              f"corr {x['corr']:.4f}  total {x['total']:.4f}   (tight ttbar {x['sf_ttbar_tight']:.4f})")


if __name__ == "__main__":
    main()
