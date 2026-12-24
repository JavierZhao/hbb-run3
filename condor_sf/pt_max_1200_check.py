"""Effect of extending the SF pT range from 1000 to 1200 GeV (fit range of the analysis).

For each year / category / production: the OR SF integrated over the AN window
(450 <= leading-jet pT < pT_max, MSD_MIN_AN <= mSD < MSD_MAX_AN) for pT_max = 1000
and 1200, the fraction of baseline events in 1000-1200, and the SF of the last pT
row of the 2D map (850-1000 vs 850-1200) integrated over mSD. Same per-event lists
and weights as scale_factor_2d.generate_per_trigger_efficiency_csv.

Usage: python3 pt_max_1200_check.py --years 2024 --out figures_ptmax1200/ptmax_2024.csv
"""
import argparse, csv, gc, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import scale_factor_2d as sf  # noqa: E402
import mc_weights  # noqa: E402
from coffea import util  # noqa: E402

REGIONS = ["fail", "pass_bb", "pass_cc"]
# production -> (data tag, MC tag)
PRODS = {
    "ttbar v12": ("ttbar_mu55", "ttbar_mu55"),
    "ttbar v14": ("ttbar_mu55_v14", "ttbar_mu55_v14"),
    "QCD-mu v12": ("ttbar_mu55anti", "qcd_muenriched_mu55anti_noPT170"),
    "QCD-mu v14": ("qcd_muenriched_mu55anti_v14", "qcd_muenriched_mu55anti_v14"),
}


def sums(out, lo, hi):
    """(baseline sum, pass sum, sw2 base, sw2 pass) in lo <= pT < hi and the AN mSD window."""
    b = out["Baseline"]["pt_vs_msd"]; n = out["Numerator"]["pt_vs_msd"]
    bx, by = np.asarray(b["x"]), np.asarray(b["y"]); px, py = np.asarray(n["pass_x"]), np.asarray(n["pass_y"])
    wb = mc_weights.den_weights(b, bx); wp = mc_weights.num_weights(n, px)
    mb = (by >= lo) & (by < hi) & (bx >= sf.MSD_MIN_AN) & (bx < sf.MSD_MAX_AN)
    mp = (py >= lo) & (py < hi) & (px >= sf.MSD_MIN_AN) & (px < sf.MSD_MAX_AN)
    B, B2 = mc_weights.sum_in_mask(bx, mb, wb); P, P2 = mc_weights.sum_in_mask(px, mp, wp)
    return B, P, B2, P2


def eff(B, P, B2, P2):
    e = P / B if B > 0 else np.nan
    neff = B * B / B2 if B2 > 0 else B
    return e, np.sqrt(max(e * (1 - e), 1.0 / max(neff, 1)) / max(neff, 1))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--years", default="2024"); ap.add_argument("--out", required=True)
    a = ap.parse_args()
    rows = []
    for y in a.years.split(","):
        for prod, (dt, mt) in PRODS.items():
            for r in REGIONS:
                fd = f"sf_2d_{y}/output/sf_2d_{y}_Inclusive_{r}_{dt}_data.coffea"
                fm = f"sf_2d_{y}/output/sf_2d_{y}_Inclusive_{r}_{mt}_mc.coffea"
                if not (os.path.exists(fd) and os.path.exists(fm)):
                    continue
                D, M = util.load(fd), util.load(fm)
                res = {}
                for key, (lo, hi) in {"450_1000": (450, 1000), "450_1200": (450, 1200), "1000_1200": (1000, 1200),
                                      "850_1000": (850, 1000), "850_1200": (850, 1200), "ge1200": (1200, 1e9)}.items():
                    sd, sm = sums(D, lo, hi), sums(M, lo, hi)
                    (ed, ud), (em, um) = eff(*sd), eff(*sm)
                    res[key] = dict(nd=sd[0], nm=sm[0], ed=ed, em=em, sf=ed / em if em > 0 else np.nan,
                                    usf=(ed / em) * np.hypot(ud / ed, um / em) if ed > 0 and em > 0 else np.nan)
                row = dict(year=y, prod=prod, region=r)
                for k, v in res.items():
                    for kk, vv in v.items():
                        row[f"{kk}_{k}"] = vv
                row["frac_data_1000_1200"] = res["1000_1200"]["nd"] / res["450_1200"]["nd"]
                row["frac_mc_1000_1200"] = res["1000_1200"]["nm"] / res["450_1200"]["nm"]
                rows.append(row)
                print(f"{y:8s} {prod:11s} {r:8s} SF 450-1000 {res['450_1000']['sf']:.4f}±{res['450_1000']['usf']:.4f}"
                      f" -> 450-1200 {res['450_1200']['sf']:.4f}±{res['450_1200']['usf']:.4f}"
                      f" | 1000-1200: {row['frac_data_1000_1200']:.1%} of data, SF {res['1000_1200']['sf']:.3f}±{res['1000_1200']['usf']:.3f}"
                      f" | last row 850-1000 {res['850_1000']['sf']:.4f}±{res['850_1000']['usf']:.4f}"
                      f" -> 850-1200 {res['850_1200']['sf']:.4f}±{res['850_1200']['usf']:.4f}"
                      f" | >=1200 data {res['ge1200']['nd']:.0f}", flush=True)
                del D, M; gc.collect()
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)


if __name__ == "__main__":
    main()
