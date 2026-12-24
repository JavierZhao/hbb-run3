"""Analyse the dijet tag-and-probe outputs (dijet_tp_study.py) and compare the
resulting trigger SF with the two muon-referenced ones.

SF = eff(OR | tag) in JetMET data / the same in HT-binned QCD MC, where "tag" is
the HH4b control condition (control path fired + a matched tag jet). QCD bins are
normalised by xsec / sum(genWeight) of the processed events. Per region, inside
the leading-jet mSD window:
  * SF in leading-jet pT slices from 300 GeV, and above 350 / 450
  * TXbbcc flatness per slice (max-min over score bins)
  * alpha(control, OR) in QCD MC (1 = the control path does not bias the OR)
and, for pT >= 450, the nominal (data/ttbar, AN) and QCD-enriched muon-region
SFs of the same year for comparison.

Usage (coffea apptainer):  python3 analyze_dijet_tp.py --year 2024 [--csv out.csv]
"""
import argparse, csv, glob, json, os, re
import numpy as np
from coffea import util
import scale_factor_2d as sf
import mc_weights as mw

HERE = os.path.dirname(os.path.abspath(__file__))
XS = json.load(open(os.path.join(HERE, "..", "xsec.json")))
COLS = ["lead_pt", "lead_msd", "cand_pt", "score", "xbb", "xcc", "ref", "sig_bits", "weight"]
SLICES = [(300, 350), (350, 400), (400, 450), (450, 500), (500, 550), (550, 600), (600, 700), (700, 1200)]
THRESH = [350, 450]
SCORE = {"fail": np.array([0, .2, .4, .6, .82]), "pass_bb": np.array([.82, .9, .95, 1.0001]),
         "pass_cc": np.array([.82, .9, .95, 1.0001])}
REGIONS = ("fail", "pass_bb", "pass_cc")
MIN_N = 30


def xsec(key):
    return XS[key.replace("toInf", "")]


def is_data(ds):
    return ds.startswith(("JetMET", "JetHT", "Muon"))


def load(year, mc="qcd"):
    """Data = JetMET streams only. MC = QCD (mc='qcd') or every MC sample (mc='all'),
    each normalised by xsec / sum(genWeight)."""
    data, parts, sumw = {c: [] for c in COLS}, {}, {}
    for f in sorted(glob.glob(os.path.join(HERE, "dijet_tp", year, "*.coffea"))):
        o = util.load(f)
        for ds, c in o.items():
            if ds == "__meta__":
                continue
            if is_data(ds):
                for k in COLS:
                    data[k].append(np.asarray(c.get(k, [])))
            elif mc == "all" or ds.startswith("QCD"):
                parts.setdefault(ds, {k: [] for k in COLS})
                sumw[ds] = sumw.get(ds, 0.0) + float(c.get("_sumw", 0.0))
                for k in COLS:
                    parts[ds][k].append(np.asarray(c.get(k, [])))
    D = {k: np.concatenate(v) if v else np.array([]) for k, v in data.items()}
    Q = {k: [] for k in COLS}
    for ds, c in parts.items():
        cc = {k: np.concatenate(v) for k, v in c.items()}
        cc["weight"] = cc["weight"] * xsec(ds) / sumw[ds]
        for k in COLS:
            Q[k].append(cc[k])
    Q = {k: np.concatenate(v) if v else np.array([]) for k, v in Q.items()}
    for X in (D, Q):
        X["ref"] = X["ref"].astype(bool); X["sig_bits"] = X["sig_bits"].astype(np.int64)
    return D, Q, {ds: sumw[ds] for ds in parts}


def reweight_score(D, Q, md, mq, edges):
    """MC weights rescaled so the tagged MC score shape matches data inside each
    lead-pT slice (denominator events only)."""
    w = Q["weight"].copy()
    pe = np.array([s[0] for s in SLICES] + [SLICES[-1][1]], dtype=float)
    for i in range(len(pe) - 1):
        sd = md & (D["lead_pt"] >= pe[i]) & (D["lead_pt"] < pe[i + 1])
        sq = mq & (Q["lead_pt"] >= pe[i]) & (Q["lead_pt"] < pe[i + 1])
        hd, _ = np.histogram(D["score"][sd], bins=edges)
        hq, _ = np.histogram(Q["score"][sq], bins=edges, weights=w[sq])
        if hd.sum() == 0 or hq.sum() <= 0:
            continue
        r = np.where(hq > 0, (hd / hd.sum()) / np.where(hq > 0, hq / hq.sum(), 1), 1.0)
        b = np.clip(np.digitize(Q["score"][sq], edges) - 1, 0, len(edges) - 2)
        w[sq] = w[sq] * r[b]
    return w


def region(c, r):
    wp = sf.TXBB_WP
    if r == "fail":
        return c["score"] < wp
    if r == "pass_bb":
        return (c["score"] >= wp) & (c["xbb"] > c["xcc"])
    return (c["score"] >= wp) & (c["xcc"] > c["xbb"])


def eff(c, den, num):
    w = c["weight"]
    k, n = mw.binomial_inputs(np.array([w[den & num].sum()]), np.array([w[den].sum()]),
                              np.array([(w[den] ** 2).sum()]))
    e, u = sf.binomial_eff_err(k, n)
    return float(e[0]), float(u[0]), float(n[0])


def ratio(a, b):
    s = a[0] / b[0]
    return s, s * np.hypot(a[1] / a[0], b[1] / b[0])


def alpha(c, den, sig, ref):
    w = c["weight"][den]; s, r = sig[den], ref[den]
    t = w.sum()
    es, er, eb = (w * s).sum() / t, (w * r).sum() / t, (w * (s & r)).sum() / t
    return es * er / eb if eb > 0 else np.nan


def reference_sfs(year):
    """>=450 nominal and QCD-enriched muon-region SFs from compare_antiiso_sf.py output."""
    p = os.path.join(HERE, "figures_txbb_study", f"sf_antiiso_vs_nominal_{year}.txt")
    out, reg = {}, None
    if not os.path.exists(p):
        return out
    L = open(p).read().splitlines()
    for i, l in enumerate(L):
        m = re.match(r"=+ \S+ (\w+)", l)
        if m:
            reg = m.group(1)
        if "-- integrated" in l:
            v = re.findall(r"([0-9.]+)±([0-9.]+)", L[i + 2])
            out[reg] = (float(v[0][0]), float(v[2][0]))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", default="2024")
    ap.add_argument("--var", default="lead_pt", choices=["lead_pt", "cand_pt"])
    ap.add_argument("--csv", default=None)
    ap.add_argument("--mc", default="qcd", choices=["qcd", "all"],
                    help="MC efficiency from QCD only or from all MC samples (xsec-weighted)")
    ap.add_argument("--reweight", action="store_true",
                    help="reweight MC to the data TXbbcc shape in each lead-pT slice")
    a = ap.parse_args()
    D, Q, sw = load(a.year, a.mc)
    nn = len(sf.trigger_dict_periods[a.year])
    ORm = lambda c: (c["sig_bits"] & ((1 << nn) - 1)) > 0  # noqa: E731
    print(f"{a.year}: data {len(D['lead_pt'])} tagged events; MC ({a.mc}) {len(Q['lead_pt'])} events "
          f"({sum(Q['ref'])} tagged) from bins {sorted(sw)}")
    ref = reference_sfs(a.year)
    rows = []
    for r in REGIONS:
        def base(c):
            return (region(c, r) & (c["lead_msd"] >= sf.MSD_MIN_AN) & (c["lead_msd"] < sf.MSD_MAX_AN)
                    & (c[a.var] < 1200))
        bd, bq = base(D) & D["ref"], base(Q) & Q["ref"]
        w_nom = Q["weight"]
        if a.reweight:
            lo_e, hi_e = (0.0, sf.TXBB_WP) if r == "fail" else (sf.TXBB_WP, 1.0001)
            Q["weight"] = reweight_score(D, Q, bd, bq, np.linspace(lo_e, hi_e, 21))
        print(f"\n======== {a.year} {r}   (binned in {a.var})")
        print(f"  {'slice':>10} {'eff data':>9} {'eff MC':>8} {'SF data/MC':>15} {'N data':>8} "
              f"{'score spread':>13} {'alpha':>7}")

        def one(lo, hi, label, kind):
            md = bd & (D[a.var] >= lo) & (D[a.var] < hi)
            mq = bq & (Q[a.var] >= lo) & (Q[a.var] < hi)
            if md.sum() < MIN_N or mq.sum() < MIN_N:
                return
            ed, eq = eff(D, md, ORm(D)), eff(Q, mq, ORm(Q))
            s, u = ratio(ed, eq)
            vals = []
            E = SCORE[r]
            for k in range(len(E) - 1):
                sd = md & (D["score"] >= E[k]) & (D["score"] < E[k + 1])
                sq = mq & (Q["score"] >= E[k]) & (Q["score"] < E[k + 1])
                if sd.sum() >= MIN_N and sq.sum() >= MIN_N:
                    vals.append(ratio(eff(D, sd, ORm(D)), eff(Q, sq, ORm(Q)))[0])
            spread = max(vals) - min(vals) if len(vals) >= 2 else np.nan
            den_a = base(Q) & (Q[a.var] >= lo) & (Q[a.var] < hi)
            wq = Q["weight"]; Q["weight"] = w_nom
            al = alpha(Q, den_a, ORm(Q), Q["ref"])
            Q["weight"] = wq
            print(f"  {label:>10} {ed[0]:9.4f} {eq[0]:8.4f} {s:8.4f}±{u:.4f} {md.sum():8d} "
                  f"{spread:9.3f} ({len(vals)}) {al:7.4f}")
            rows.append(dict(year=a.year, region=r, var=a.var, mc=a.mc, reweight=int(a.reweight), kind=kind, lo=lo, hi=hi, eff_data=ed[0],
                             eff_qcd=eq[0], sf=s, sf_err=u, n_data=int(md.sum()), score_spread=spread,
                             alpha=al))
        for lo, hi in SLICES:
            one(lo, hi, f"{lo}-{hi}", "slice")
        for t in THRESH:
            one(t, 1200, f">={t}", "cumulative")
        Q["weight"] = w_nom
        if r in ref:
            print(f"  muon-referenced, >=450: nominal data/ttbar {ref[r][0]:.4f}   "
                  f"QCD-enriched data/QCD {ref[r][1]:.4f}")
    if a.csv and rows:
        with open(a.csv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
        print(f"\nCSV -> {a.csv}")


if __name__ == "__main__":
    main()
