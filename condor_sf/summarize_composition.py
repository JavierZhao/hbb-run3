"""Aggregate composition_cr.py outputs into process fractions of the single-muon
SF control region of one year, compared with the data yield.

Usage (coffea apptainer):
    python3 summarize_composition.py                       # 09-25 run (comp_out)
    python3 summarize_composition.py --in comp2_out --mode iso    # re-check
    python3 summarize_composition.py --in comp2_out --mode anti   # QCD-enriched
    python3 summarize_composition.py --year 2023 --in comp3_out/2023 --mode iso --lumi-pb <L>

comp2_out holds both muon selections per job (out[mode]) plus a ~20% subset of
2024 data. That subset's luminosity fraction is taken from the nominal (iso)
region: f = N_iso(subset) / N_iso(full SF production), all regions summed, and
the subset's data counts in either mode are divided by f.
"""
import argparse, glob, json, collections, csv
import numpy as np
from coffea import util
import scale_factor_2d as sf

# full-year golden luminosity (AN Table samples); --lumi-pb overrides it when the
# SF production's data keys cover less than the full year (2022, 2023)
LUMI_PB = {"2022": 7990.0, "2022EE": 26680.0, "2023": 17960.0, "2023BPix": 9680.0, "2024": 109950.0}
REGIONS = ("fail", "pass_bb", "pass_cc")
GROUPS = [("ttbar semilep", ("TTtoLNu2Q",)), ("ttbar dilep", ("TTto2L2Nu",)),
          ("ttbar had", ("TTto4Q",)), ("single top", ("TW", "TbarW", "TBbar", "TbarB")),
          ("W+jets (lnu)", ("WtoLNu",)), ("DY", ("DYto2Mu", "DYto2L")),
          ("VV", ("WW", "WZ", "ZZ")), ("QCD mu-enr.", ("QCD_MuEnriched", "QCD_HT"))]  # QCD_HT: v14 2022-23 run (no mu-enriched in v14)
FLAV = ("bb", "b", "cc", "c", "light")
TOPC = ("t_bqq", "W_qq", "bq", "b_only", "q_only", "none")


def group_of(name):
    for g, pre in GROUPS:
        if name.startswith(pre):
            return g
    raise KeyError(name)


def data_counts(region):
    p = f"sf_2d_{args.year}/output/sf_2d_{args.year}_Inclusive_{region}_ttbar_mu55_data.coffea"
    o = util.load(p)
    def n(x, y):
        x, y = np.asarray(x), np.asarray(y)
        return int(((y >= sf.PT_MIN_AN) & (y < sf.PT_MAX_AN)
                    & (x >= sf.MSD_MIN_AN) & (x < sf.MSD_MAX_AN)).sum())
    b, nu = o["Baseline"]["pt_vs_msd"], o["Numerator"]["pt_vs_msd"]
    return n(b["x"], b["y"]), n(nu["pass_x"], nu["pass_y"])


ap = argparse.ArgumentParser()
ap.add_argument("--in", dest="indir", default="comp_out")
ap.add_argument("--mode", default=None, choices=[None, "iso", "anti"])
ap.add_argument("--year", default="2024")
ap.add_argument("--lumi-pb", type=float, default=None,
                help="luminosity of the SF production's data keys (default: full year)")
args = ap.parse_args()
LUMI = args.lumi_pb or LUMI_PB[args.year]


def section(d):
    """The per-region dict for the requested mode (old files have no modes)."""
    if args.mode is None:
        return d if "fail" in d else None
    return d.get(args.mode)


# data subset (comp2 only): per-region counts in both modes
data_sub = {m: collections.Counter() for m in ("iso", "anti")}
have_data = False
# sum jobs per sample, then normalise each sample
samp = {}
for f in glob.glob(f"{args.indir}/*.json"):
    d = json.load(open(f))
    if "sumw_all" not in d:
        continue
    if d["name"].startswith("data_"):
        have_data = True
        for m in data_sub:
            for r in REGIONS:
                data_sub[m][r] += d[m][r]["n"]
                data_sub[m][r + "/pass"] += d[m][r]["pass_sumw"]
        continue
    sec = section(d)
    if sec is None:
        continue
    d = {"name": d["name"], "xsec": d["xsec"], "sumw_all": d["sumw_all"], **sec}
    s = samp.setdefault(d["name"], dict(xsec=d["xsec"], sumw_all=0.0,
                                        **{r: collections.Counter() for r in REGIONS}))
    s["sumw_all"] += d["sumw_all"]
    for r in REGIONS:
        s[r].update(d[r])

G = {r: collections.defaultdict(collections.Counter) for r in REGIONS}
for name, s in samp.items():
    k = s["xsec"] * LUMI / s["sumw_all"]
    g = group_of(name)
    for r in REGIONS:
        for key, v in s[r].items():
            if key == "n":
                G[r][g]["n"] += v
            elif key == "sumw2":
                G[r][g]["sumw2"] += v * k * k
            else:
                G[r][g][key] += v * k

full_iso = {r: data_counts(r) for r in REGIONS}
if have_data:
    lumi_frac = (sum(data_sub["iso"][r] for r in REGIONS)
                 / sum(full_iso[r][0] for r in REGIONS))
    print(f"data subset = {lumi_frac:.3f} of the {args.year} SF-production data "
          f"(per region: " + ", ".join(f"{r} {data_sub['iso'][r] / full_iso[r][0]:.3f}"
                                         for r in REGIONS) + ")")


def data_for(r):
    """(N, N_pass) for the requested mode, scaled to the full luminosity."""
    if args.mode == "anti":
        if not have_data:
            raise SystemExit("anti mode needs the data subset in --in")
        return data_sub["anti"][r] / lumi_frac, data_sub["anti"][r + "/pass"] / lumi_frac
    return full_iso[r]


tag = f"_{args.mode}" if args.mode else ""
rows = []
for r in REGIONS:
    nd, npass = data_for(r)
    tot = sum(G[r][g]["sumw"] for g, _ in GROUPS)
    print(f"\n===== {args.year} {args.mode or 'iso'} {r}:  data {nd:.0f}  (OR eff {npass / nd:.3f})   "
          f"MC total {tot:.0f}  (MC/data {tot / nd:.2f})")
    print(f"{'process':<15}{'yield':>9}{'+-':>7}{'frac MC':>9}{'raw N':>8}{'n_eff':>8}{'OR eff':>8}"
          + "".join(f"{c:>7}" for c in FLAV))
    for g, _ in GROUPS:
        c = G[r][g]
        if not c["sumw"]:
            continue
        neff = c["sumw"] ** 2 / c["sumw2"] if c["sumw2"] else 0
        fl = [c[f"flav:{x}"] / c["sumw"] for x in FLAV]
        print(f"{g:<15}{c['sumw']:>9.0f}{np.sqrt(c['sumw2']):>7.0f}{c['sumw'] / tot:>9.1%}"
              f"{c['n']:>8.0f}{neff:>8.0f}{c['pass_sumw'] / c['sumw']:>8.3f}"
              + "".join(f"{x:>7.0%}" for x in fl))
        rows.append(dict(region=r, process=g, yield_=c["sumw"], err=np.sqrt(c["sumw2"]),
                         frac=c["sumw"] / tot, n_raw=c["n"], n_eff=neff,
                         or_eff=c["pass_sumw"] / c["sumw"],
                         **{f"flav_{x}": v for x, v in zip(FLAV, fl)}, data=nd))
    mix = sum(G[r][g]["pass_sumw"] for g, _ in GROUPS) / tot
    tt = G[r]["ttbar semilep"]; q = G[r]["QCD mu-enr."]
    print(f"  OR eff: full MC mix {mix:.3f}   ttbar-semilep only {tt['pass_sumw'] / tt['sumw']:.3f}"
          f"   QCD only {q['pass_sumw'] / q['sumw']:.3f}   data {npass / nd:.3f}")
    top = sum((G[r][g] for g in ("ttbar semilep", "ttbar dilep", "ttbar had", "single top")),
              collections.Counter())
    if top["sumw"]:
        print("  top-quark jets (tt + t):  " + "  ".join(
            f"{x} {top[f'top:{x}'] / top['sumw']:.0%}" for x in TOPC))

csv_path = f"figures_txbb_study/cr_composition_{args.year}{tag}.csv"
with open(csv_path, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print(f"\nCSV -> {csv_path}")
