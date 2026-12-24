"""Tight-ttbar trigger SF in the 350-450 GeV add-on category (and >= 450 for reference),
both category schemes, five years, from the isolated-muon records with the tight flags
(ref_trigger_study.py tt_lepveto / tt_btag; ref_trig_study_pt300_tt for 2024 v15,
ref_trig_study_pt300_tt_v14 for 2022-23 v14). Nominal ttbar comes from the same records
(no flag cut), so nominal vs tight is a like-for-like comparison. Same SF definition as
lowbin_maps.py (candidate pT and candidate mSD window, mu pT > 55).

Output: --out csv with year, scheme, cat, lo, hi, selection (nominal / tight), sf, sf_err,
n_data, neff_mc, alpha, flat.
Usage (coffea apptainer, from hbb-run3):  python3 lowbin_tight.py --years 2024 --out figures_lowbin_tight/tight_2024.csv
"""
import argparse, csv, gc, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_argv, sys.argv = sys.argv, sys.argv[:1]
import threshold_report as T  # noqa: E402
sys.argv = _argv

BINS = [(350, 450), (350, 400), (400, 450), (450, 1200)]
# 2026-10-23 meeting: in the 350-450 category the fail region is cut at TXbbcc >= 0.4
# (0.4 <= TXbbcc < 0.82), as lowbin_maps.py's fail_ge04
T.SCHEMES = {**T.SCHEMES, "lowfail": ["fail_ge04"]}
T.SUB = {**T.SUB, "fail_ge04": ("score", [.4, .6, .82])}  # flatness over the score bins inside the cut
_category = T.category


def category(c, r):
    if r == "fail_ge04":
        return (c["score"] >= 0.4) & (c["score"] < T.sf.TXBB_WP)
    return _category(c, r)


T.category = category
T.MUON_INPUTS = dict(T.MUON_INPUTS)
T.MUON_INPUTS["ttbar"] = ("ref_trig_study_pt300_tt", "ref_trigger_study_jobs_iso_pt300_tt2024.txt", "ttbar",
                          "ref_trig_study_pt300_tt_v14", "ref_trigger_study_jobs_iso_pt300_v14.txt", True)


def load(year):
    A, D, M, gd, gm = T.load_muon_method(year, "ttbar", extra_cols=("tt_lepveto", "tt_btag", "cand_msd"))
    if D is None or M is None or not len(D["cand_pt"]):
        return None
    nn = len(T.sf.trigger_dict_periods[year])
    out = {}
    for k, c, g in (("D", D, gd), ("M", M, gm)):
        T.add_txbb(c, year, g)
        out[k] = dict(c=c, w=c["weight"].astype(float),
                      # mSD window on the CANDIDATE jet (analysis category / fit observable), as
                      # lowbin_maps.py; until 2026-10-25 this used the leading jet's mSD
                      base=(c["mu_pt"] > 55) & (c["cand_msd"] >= T.sf.MSD_MIN_AN)
                      & (c["cand_msd"] < T.sf.MSD_MAX_AN) & (c["cand_pt"] < 1200),
                      ref=A.ref_any(c), sig=A.or_mask(c, nn),
                      tight=c["tt_lepveto"].astype(bool) & c["tt_btag"].astype(bool))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--years", default="2024")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    T.V14 = True
    rows = []
    for y in a.years.split(","):
        R = load(y)
        if R is None:
            print(f"[{y}] missing"); continue
        tight = {"D": R["D"]["tight"], "M": R["M"]["tight"]}
        Rt = {k: {**v, "base": v["base"] & tight[k]} for k, v in R.items()}
        for sel, RR in (("nominal", R), ("tight", Rt)):
            for scheme, cats in T.SCHEMES.items():
                for c in cats:
                    for lo, hi in BINS:
                        x = T.sf_in(RR, c, lo, hi)
                        rows.append(dict(year=y, scheme=scheme, cat=c, lo=lo, hi=hi, selection=sel, **x,
                                         alpha=T.alpha(RR, c, lo, hi), flat=T.flatness(RR, c, lo, hi)))
        print(f"[{y}] data {int((R['D']['base'] & R['D']['ref']).sum())} nominal, "
              f"{int((Rt['D']['base'] & Rt['D']['ref']).sum())} tight")
        del R, Rt; gc.collect()
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print("->", a.out)


if __name__ == "__main__":
    main()
