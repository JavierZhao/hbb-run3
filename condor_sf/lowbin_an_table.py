"""SF table for the add-on 350-450 GeV category (candidate-jet pT and mSD), after the
2026-10-23 meeting: QCD mu-enriched (non-isolated muon) nominal from lowbin_maps.py run
with the v14 QCD MC (v14mc.py; figures_lowbin_v14mc/<Y>/integrated.csv), tight ttbar from
lowbin_tight.py (figures_lowbin_tight/tight_<Y>_v3.csv); fail cut at TXbbcc >= 0.4.

Writes lowbin_an_table.csv and prints LaTeX rows (Year, Category, SF +- stat, SF ttbar,
sample, |1-alpha|, total).  Usage: python3 lowbin_an_table.py [--scheme tagger|txbb] [--lo 350 --hi 450]
"""
import argparse, csv, math

YEARS = ["2022", "2022EE", "2023", "2023BPix", "2024"]
CATS = [("fail_ge04", "fail ($\\ge 0.4$)"), ("pass_bb", "pass-bb"), ("pass_cc", "pass-cc")]
# --scheme txbb: the category keeps TXbb >= 0.4 (2026-10-23 meeting), in the two TXbb bins above it
CATS_TXBB = [("txbb_04to06", "$0.4$--$0.6$"), ("txbb_ge06", "$\\ge 0.6$")]


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--lo", default="350"); ap.add_argument("--hi", default="450")
    ap.add_argument("--scheme", choices=["tagger", "txbb"], default="tagger")
    a = ap.parse_args()
    cats = CATS_TXBB if a.scheme == "txbb" else CATS
    rows, tex = [], []
    for y in YEARS:
        Q = {r["cat"]: r for r in csv.DictReader(open(f"figures_lowbin_v14mc/{y}/integrated.csv"))
             if r["method"] == "qcd_mu" and r["pt_lo"] == a.lo and r["pt_hi"] == a.hi}
        T = {r["cat"]: r for r in csv.DictReader(open(f"figures_lowbin_tight/tight_{y}_v3.csv"))
             if r["selection"] == "tight" and r["lo"] == a.lo and r["hi"] == a.hi}
        tex.append(f"        \\multirow{{{len(cats)}}}{{*}}{{{y}}}")
        for c, lab in cats:
            q, t = Q[c], T[c]
            sf, st, sft, stt = (float(q["sf"]), float(q["sf_err"]), float(t["sf"]), float(t["sf_err"]))
            samp, corr = abs(sf - sft), abs(1 - float(q["alpha"]))
            tot = math.sqrt(st ** 2 + samp ** 2 + corr ** 2)
            rows.append(dict(year=y, category=c, lo=a.lo, hi=a.hi, sf=sf, stat=st, sf_ttbar_tight=sft, stat_ttbar_tight=stt,
                             sample=samp, corr=corr, total=tot, n_data=q["n_data"], n_data_ttbar=t["n_data"]))
            tex.append(f"            & {lab} & ${sf:.3f} \\pm {st:.3f}$ & ${sft:.3f} \\pm {stt:.3f}$ & ${samp:.3f}$ & ${corr:.3f}$ & ${tot:.3f}$ \\\\")
        tex.append("        \\hline")
    with open(f"lowbin_an_table{'_txbb' if a.scheme == 'txbb' else ''}_{a.lo}_{a.hi}.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print("\n".join(tex))


if __name__ == "__main__":
    main()
