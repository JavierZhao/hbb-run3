"""LaTeX rows for tab:trig_sf and tab:trig_sf_era from the an_regen_1200.py CSVs,
plus the shift with respect to the previous (_mu55, pT < 1000, v12 2022-23) CSVs.

Usage: python3 an_tables_1200.py [--tag _an1200] [--old-tag _mu55]
"""
import argparse, csv, os

HERE = os.path.dirname(os.path.abspath(__file__))
YEARS = ["2022", "2022EE", "2023", "2023BPix", "2024"]
REGIONS = ["fail", "pass_bb", "pass_cc"]
RLAB = {"fail": "fail", "pass_bb": "pass-bb", "pass_cc": "pass-cc"}


def d(y, r, mc, tag):
    return os.path.join(HERE, f"sf_2d_{y}", "output", y, "Inclusive", r, f"{mc}{tag}")


def or_row(y, r, mc, tag):
    p = os.path.join(d(y, r, mc, tag), f"per_trigger_efficiency_{y}_Inclusive_{r}_{mc}{tag}.csv")
    if not os.path.exists(p):
        return None
    for row in csv.DictReader(open(p)):
        if row["Trigger"] == "Combined (OR)":
            return {k: float(v) for k, v in row.items() if k != "Trigger"}


def era_rows(y, r, mc, tag):
    base = os.path.join(d(y, r, mc, tag), f"per_era_efficiency_{y}_Inclusive_{r}_{mc}{tag}")
    E = {row["Trigger"]: row for row in csv.DictReader(open(base + ".csv"))}
    U = {row["Trigger"]: row for row in csv.DictReader(open(base + "_err.csv"))}
    e, u = E["Combined (OR)"], U["Combined (OR)"]
    em, um = float(e["MC"]), float(u["MC"])
    eras = [k for k in e if k not in ("Trigger", "MC")]
    return {era: (float(e[era]) / em, float(u[era]) / em) for era in eras}, um / em


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--tag", default="_an1200"); ap.add_argument("--old-tag", default="_mu55")
    a = ap.parse_args()
    print("% tab:trig_sf rows")
    for y in YEARS:
        print(f"        \\multirow{{3}}{{*}}{{{y}}}")
        for r in REGIONS:
            t, q = or_row(y, r, "ttbar", a.tag), or_row(y, r, "qcd_muenriched", a.tag)
            print(f"            & {RLAB[r]:7s} & ${t['Scale_Factor']:.4f} \\pm {t['Scale_Factor_Err']:.4f}$ "
                  f"& ${q['Scale_Factor']:.4f} \\pm {q['Scale_Factor_Err']:.4f}$ \\\\")
        print("        \\hline")
    print("\n% shifts new - old (ttbar | QCD)")
    for y in YEARS:
        for r in REGIONS:
            s = []
            for mc in ("ttbar", "qcd_muenriched"):
                n, o = or_row(y, r, mc, a.tag), or_row(y, r, mc, a.old_tag)
                s.append(f"{n['Scale_Factor']:.4f} (was {o['Scale_Factor']:.4f}, {n['Scale_Factor'] - o['Scale_Factor']:+.4f})"
                         if o else f"{n['Scale_Factor']:.4f} (no old)")
            print(f"  {y:8s} {r:8s} ttbar {s[0]} | QCD {s[1]}")
    print("\n% tab:trig_sf_era rows (QCD denominator)")
    for y in YEARS:
        print(f"        \\multicolumn{{4}}{{|l|}}{{{y}}} \\\\\n        \\hline")
        per = {r: era_rows(y, r, "qcd_muenriched", a.tag) for r in REGIONS}
        for era in per["fail"][0]:
            cells = " & ".join(f"${per[r][0][era][0]:.4f} \\pm {per[r][0][era][1]:.4f}$" for r in REGIONS)
            print(f"        {era} & {cells} \\\\")
        print("        \\hline")
        q = {r: or_row(y, r, "qcd_muenriched", a.tag) for r in REGIONS}
        cm = " & ".join(f"$\\pm {q[r]['Scale_Factor'] * per[r][1]:.4f}$" for r in REGIONS)
        print(f"        common MC stat. & {cm} \\\\\n        \\hline")


if __name__ == "__main__":
    main()
