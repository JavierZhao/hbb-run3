"""What is in the pass-cc category?  Process mix, jet flavour, top-decay content
and TXbb distribution of pass-cc (TXbbcc >= 0.82, Xcc > Xbb) in the three
trigger-SF control regions and in the signal, for candidate pT >= 450 and 350-450.

  A  muon regions (isolated = ttbar method, non-isolated = QCD-mu method):
     process fractions, candidate-jet hadron flavour per process, top-decay
     classes, from the composition runs (comp2_out 2024, comp3_out 2022-23;
     the 2022-23 runs used central v12 = ParticleNet categories)
  B  TXbb distribution inside pass-cc, data vs MC, from the per-event records
     (ttbar: isolated muon; QCD mu: non-isolated; 2022-23 from v14 = GloParT)
  C  dijet region: process fractions and TXbb distribution (data vs MC), QCD
     flavour from dijet_tp_flav; streamed file by file (2024 is 3.7 GB)
  D  signal (ggF, VBF, VH): share of the signal in pass-cc and its TXbb
Writes figures_passcc/*.csv and figures; the composition here is at >= 450 for A
(the composition runs used the 450 baseline), both bins elsewhere.

Usage (coffea apptainer): python3 pass_cc_composition.py --years 2024 [--outdir figures_passcc]
"""
import argparse, csv, glob, json, os, sys
from collections import defaultdict
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import scale_factor_2d as sf  # noqa: E402
import threshold_report as T  # noqa: E402
import analyze_dijet_tp as AD  # noqa: E402
from coffea import util  # noqa: E402

TXB = np.array([0, .1, .2, .3, .4, .6, .8, 1.0001])
PTR = [(450, 1200), (350, 450)]
FLAV = ("bb", "b", "cc", "c", "light")
TOPC = ("t_bqq", "W_qq", "bq", "b_only", "q_only", "none")
GROUPS = [("ttbar semilep", ("TTtoLNu2Q",)), ("ttbar dilep", ("TTto2L2Nu",)), ("ttbar had", ("TTto4Q",)),
          ("single top", ("TW", "TbarW", "TBbar", "TbarB")), ("W+jets", ("WtoLNu", "Wto2Q")),
          ("Z/DY+jets", ("DYto2Mu", "DYto2L", "Zto2Q")), ("VV", ("WW", "WZ", "ZZ")),
          ("QCD", ("QCD",))]
LUMI_PB = {"2022": 7324.7, "2022EE": 26337.3, "2023": 12257.3, "2023BPix": 9516.3, "2024": 109950.0}
DIJET_LEFF_FB = {"2022": 0.1642, "2022EE": 0.2634, "2023": 0.1798, "2023BPix": 0.0952}
# v14 dijet records used every 5th strided data slice: fraction of JetData files processed
DIJET_V14_DATA_FRAC = {"2022": 0.2224, "2022EE": 0.2117, "2023": 0.2211, "2023BPix": 0.2126}


def group_of(name):
    for g, pre in GROUPS:
        if name.startswith(pre):
            return g
    return None


# ----------------------------------------------------------------- A
V14 = False  # --v14: 2022-23 from the private-v14 (GloParT) runs comp5_out / dijet_tp_v14


def part_a(year):
    d = "comp2_out" if year == "2024" else (f"comp5_out/{year}" if V14 else f"comp3_out/{year}")
    samp = {}
    for f in glob.glob(os.path.join(HERE, d, "*.json")):
        o = json.load(open(f))
        if "sumw_all" not in o or o["name"].startswith("data_"):
            continue
        s = samp.setdefault(o["name"], dict(xsec=o["xsec"], sumw_all=0.0, iso=defaultdict(float), anti=defaultdict(float)))
        s["sumw_all"] += o["sumw_all"]
        for m in ("iso", "anti"):
            for k, v in o.get(m, {}).get("pass_cc", {}).items():
                s[m][k] += v
    rows = []
    for m in ("iso", "anti"):
        G = defaultdict(lambda: defaultdict(float))
        for name, s in samp.items():
            g = group_of(name)
            if g is None or s["sumw_all"] <= 0:
                continue
            k = s["xsec"] * LUMI_PB[year] / s["sumw_all"]
            for key, v in s[m].items():
                G[g][key] += v * k
        tot = sum(G[g]["sumw"] for g in G)
        for g, _ in GROUPS:
            c = G.get(g)
            if not c or c["sumw"] <= 0:
                continue
            row = dict(year=year, region=m, process=g, frac=c["sumw"] / tot, yield_=c["sumw"])
            row.update({f"flav_{x}": c.get(f"flav:{x}", 0) / c["sumw"] for x in FLAV})
            row.update({f"top_{x}": c.get(f"top:{x}", 0) / c["sumw"] for x in TOPC})
            rows.append(row)
    return rows


# ----------------------------------------------------------------- B
def txbb_hist(X, cat, lo, hi):
    c = X["c"]
    m = X["base"] & X["ref"] & T.category(c, cat) & (c["cand_pt"] >= lo) & (c["cand_pt"] < hi)
    h, _ = np.histogram(c["txbb"][m], TXB, weights=X["w"][m])
    return h, int(m.sum())


def part_b(year):
    T.V14 = True
    rows = []
    for meth in ("ttbar", "qcd_mu"):
        R = T.load_muon(year, method=meth)
        if R is None:
            continue
        for lo, hi in PTR:
            for k in ("D", "M"):
                h, n = txbb_hist(R[k], "pass_cc", lo, hi)
                rows.append(dict(year=year, region=meth, sample="data" if k == "D" else "MC", pt_lo=lo, n=n,
                                 **{f"txbb_{a:g}_{b:g}": v / max(h.sum(), 1e-12) for a, b, v in zip(TXB[:-1], TXB[1:], h)}))
        del R
    return rows


# ----------------------------------------------------------------- C
def part_c(year):
    """dijet region, streamed: per dataset unnormalised sums, normalised at the end."""
    per = defaultdict(lambda: {"sumw": 0.0, **{(lo, "pcc"): 0.0 for lo, _ in PTR},
                               **{(lo, "all"): 0.0 for lo, _ in PTR},
                               **{(lo, "h"): np.zeros(len(TXB) - 1) for lo, _ in PTR}})
    data = {lo: np.zeros(len(TXB) - 1) for lo, _ in PTR}; ndata = {lo: 0 for lo, _ in PTR}
    v14 = V14 and year != "2024"
    ddir = "dijet_tp_v14" if v14 else "dijet_tp"
    fl_all = {lo: defaultdict(lambda: defaultdict(float)) for lo, _ in PTR}  # group -> flavour -> unnormalised, per ds below
    fl_ds = defaultdict(lambda: defaultdict(float))
    for f in sorted(glob.glob(os.path.join(HERE, ddir, year, "*.coffea"))):
        o = util.load(f)
        for ds, c in o.items():
            if ds == "__meta__":
                continue
            isd = AD.is_data(ds)
            if not isd and group_of(ds) is None:
                continue
            cols = {k: np.asarray(c.get(k, []), float) for k in ("cand_pt", "lead_msd", "score", "xbb", "xcc", "weight", "nb", "nc")}
            cols["ref"] = np.asarray(c.get("ref", []), bool)
            if not len(cols["cand_pt"]):
                if not isd:
                    per[ds]["sumw"] += float(c.get("_sumw", 0.0))
                continue
            T.add_txbb(cols, year, True if v14 else None)  # v14 scores are GloParT
            base = cols["ref"] & (cols["lead_msd"] >= sf.MSD_MIN_AN) & (cols["lead_msd"] < sf.MSD_MAX_AN)
            pcc = base & T.category(cols, "pass_cc")
            for lo, hi in PTR:
                pt = (cols["cand_pt"] >= lo) & (cols["cand_pt"] < hi)
                if isd:
                    m = pcc & pt
                    data[lo] += np.histogram(cols["txbb"][m], TXB)[0]; ndata[lo] += int(m.sum())
                else:
                    per[ds][(lo, "pcc")] += cols["weight"][pcc & pt].sum()
                    per[ds][(lo, "all")] += cols["weight"][base & pt].sum()
                    per[ds][(lo, "h")] += np.histogram(cols["txbb"][pcc & pt], TXB, weights=cols["weight"][pcc & pt])[0]
                    if len(cols["nb"]) == len(cols["cand_pt"]):  # per-process flavour (v14 records carry nb/nc)
                        m = pcc & pt; nb, nc, w = cols["nb"][m], cols["nc"][m], cols["weight"][m]
                        for x, mm in (("bb", nb >= 2), ("b", nb == 1), ("cc", (nb == 0) & (nc >= 2)),
                                      ("c", (nb == 0) & (nc == 1)), ("light", (nb == 0) & (nc == 0))):
                            fl_ds[(lo, ds)][x] += w[mm].sum()
            if not isd:
                per[ds]["sumw"] += float(c.get("_sumw", 0.0))
        del o
    leff = DIJET_LEFF_FB.get(year)
    if leff and v14:
        leff *= DIJET_V14_DATA_FRAC[year]
    rows = []
    for lo, _ in PTR:
        G = defaultdict(lambda: {"pcc": 0.0, "all": 0.0, "h": np.zeros(len(TXB) - 1)})
        for ds, s in per.items():
            if s["sumw"] <= 0:
                continue
            k = AD.xsec(ds) / s["sumw"] * (1000.0 * leff if leff else 1.0)
            g = group_of(ds)
            G[g]["pcc"] += s[(lo, "pcc")] * k; G[g]["all"] += s[(lo, "all")] * k; G[g]["h"] += s[(lo, "h")] * k
        tot = sum(v["pcc"] for v in G.values())
        hmc = sum((v["h"] for v in G.values()), np.zeros(len(TXB) - 1))
        for g, _ in GROUPS:
            if g in G and G[g]["pcc"] > 0:
                rows.append(dict(year=year, region="dijet", pt_lo=lo, process=g, frac=G[g]["pcc"] / tot,
                                 frac_of_process_in_passcc=G[g]["pcc"] / G[g]["all"]))
        rows.append(dict(year=year, region="dijet", pt_lo=lo, process="MC/data",
                         frac=(tot / ndata[lo]) if (leff and ndata[lo]) else np.nan, frac_of_process_in_passcc=np.nan))
        for lab, h in (("data", data[lo]), ("MC", hmc)):
            rows.append(dict(year=year, region="dijet", pt_lo=lo, process=f"TXbb shape {lab}", frac=np.nan,
                             frac_of_process_in_passcc=np.nan,
                             **{f"txbb_{a:g}_{b:g}": v / max(h.sum(), 1e-12) for a, b, v in zip(TXB[:-1], TXB[1:], h)}))
    if fl_ds:
        for lo, _ in PTR:
            G = defaultdict(lambda: defaultdict(float))
            for (l2, ds), v in fl_ds.items():
                if l2 != lo or per[ds]["sumw"] <= 0:
                    continue
                k = AD.xsec(ds) / per[ds]["sumw"]
                for x, val in v.items():
                    G[group_of(ds)][x] += val * k
            for g, _ in GROUPS:
                t = sum(G[g].values()) if g in G else 0
                if t > 0:
                    rows.append(dict(year=year, region="dijet", pt_lo=lo, process=f"{g} flavour", frac=np.nan,
                                     frac_of_process_in_passcc=np.nan, **{f"flav_{x}": G[g][x] / t for x in FLAV}))
        return rows
    # QCD flavour in pass-cc from dijet_tp_flav (v12 records carry no nb/nc)
    fl = {lo: defaultdict(float) for lo, _ in PTR}
    sumw = defaultdict(float)
    store = []
    for f in sorted(glob.glob(os.path.join(HERE, "dijet_tp_flav", year, "*.coffea"))):
        o = util.load(f)
        for ds, c in o.items():
            if ds == "__meta__":
                continue
            sumw[ds] += float(c.get("_sumw", 0.0))
            cols = {k: np.asarray(c.get(k, []), float) for k in ("cand_pt", "lead_msd", "score", "xbb", "xcc", "weight", "nb", "nc")}
            cols["ref"] = np.asarray(c.get("ref", []), bool)
            if not len(cols["cand_pt"]):
                continue
            T.add_txbb(cols, year)
            m0 = cols["ref"] & (cols["lead_msd"] >= sf.MSD_MIN_AN) & (cols["lead_msd"] < sf.MSD_MAX_AN) & T.category(cols, "pass_cc")
            for lo, hi in PTR:
                m = m0 & (cols["cand_pt"] >= lo) & (cols["cand_pt"] < hi)
                nb, nc, w = cols["nb"][m], cols["nc"][m], cols["weight"][m]
                cls = {"bb": nb >= 2, "b": nb == 1, "cc": (nb == 0) & (nc >= 2), "c": (nb == 0) & (nc == 1),
                       "light": (nb == 0) & (nc == 0)}
                for x, mm in cls.items():
                    store.append((lo, ds, x, w[mm].sum()))
        del o
    for lo, ds, x, v in store:
        if sumw[ds] > 0:
            fl[lo][x] += v * AD.xsec(ds) / sumw[ds]
    for lo, _ in PTR:
        t = sum(fl[lo].values())
        if t > 0:
            rows.append(dict(year=year, region="dijet", pt_lo=lo, process="QCD flavour", frac=np.nan,
                             frac_of_process_in_passcc=np.nan, **{f"flav_{x}": fl[lo][x] / t for x in FLAV}))
    return rows


# ----------------------------------------------------------------- D
def part_d(year):
    T.V14 = True
    rows = []
    for s in T.SAMPLES:
        S = T.load_signal(year, s)
        if S is None:
            continue
        B = S["baseline"]
        for lo, hi in PTR:
            sel = B["sel"] & (B["cand_pt"] >= lo) & (B["cand_pt"] < hi)
            tot = B["w"][sel].sum()
            m = sel & T.category(B, "pass_cc")
            h = np.histogram(B["txbb"][m], TXB, weights=B["w"][m])[0]
            rows.append(dict(year=year, sample=s, pt_lo=lo, frac_in_passcc=B["w"][m].sum() / tot,
                             frac_passbb=B["w"][sel & T.category(B, "pass_bb")].sum() / tot,
                             **{f"txbb_{a:g}_{b:g}": v / max(h.sum(), 1e-12) for a, b, v in zip(TXB[:-1], TXB[1:], h)}))
    return rows


def write(rows, path):
    if not rows:
        return
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--years", default="2024")
    ap.add_argument("--parts", default="A,B,C,D")
    ap.add_argument("--outdir", default="figures_passcc")
    ap.add_argument("--v14", action="store_true", help="2022-23 from comp5_out / dijet_tp_v14 (GloParT)")
    a = ap.parse_args()
    global V14
    V14 = a.v14
    os.makedirs(a.outdir, exist_ok=True)
    for y in a.years.split(","):
        for p, fn in (("A", part_a), ("B", part_b), ("C", part_c), ("D", part_d)):
            if p in a.parts.split(","):
                rows = fn(y)
                write(rows, os.path.join(a.outdir, f"part{p}_{y}.csv"))
                print(f"[{y}] part {p}: {len(rows)} rows", flush=True)


if __name__ == "__main__":
    main()
