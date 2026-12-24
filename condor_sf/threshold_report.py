"""Lowered candidate-jet pT threshold (450 -> 400 / 350 / 300 GeV): trigger SF
from all three methods, signal trigger efficiency and signal gain, in both
category schemes.

SF methods (SF = eff(data) / eff(MC) of the jet-trigger OR given the method's
reference; candidate-jet pT; leading-jet mSD in the AN window; cand pT < 1200):
  ttbar      isolated muon, full reference OR, data / ttbar MC
             (ref_trig_study_pt300, muon pT > 55)
  qcd_mu     non-isolated muon + isolated-muon veto, reference OR without
             IsoMu24, data / QCD mu-enriched MC, all pT-hat bins 170+ kept
             (ref_trig_study_anti_pt300, muon pT > 55)
  qcd_dijet  HH4b dijet tag-and-probe, control path AK8PFJet230_SoftDropMass40
             with a matched tag, JetMET data / QCD-HT MC (dijet_tp)
Category schemes (candidate = highest-TXbbcc of the two leading AK8 jets):
  tagger     fail / pass_bb / pass_cc  (TXbbcc 0.82, then Xbb vs Xcc)
  txbb       TXbb < 0.4 / 0.4-0.6 / >= 0.6  (TXbb = Xbb / (Xbb + QCD))
TXbb from the stored scores: 2022-23 (ParticleNet v12) Xbb is already
Xbb-vs-QCD; 2024 (GloParT) QCD = (Xbb + Xcc)(1/TXbbcc - 1).
Signal (ggF, VBF, VH): study_signal_eff.py --baseline-pt-min 300 arrays
(signal_eff_<Y>/figures_signal_eff_pt300v2), no muon requirement.

Per (year, scheme, category): SF per method in candidate-pT slices and above each
threshold, flatness of the SF across sub-bins of the category's own tagger
score, alpha in the method's MC, signal MC trigger efficiency, triggered signal
yield relative to >= 450 (raw and SF-corrected per method), the signal-weighted
SF above each threshold, and the spread between methods.

Usage (coffea apptainer), one process per year (memory), then combine:
  python3 threshold_report.py --years 2024 --outdir figures_threshold      # -> <outdir>/<year>/*.csv
  python3 threshold_report.py --combine --outdir figures_threshold          # derived csv + figures
"""
import argparse, csv, gc, importlib, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import scale_factor_2d as sf  # noqa: E402
import analyze_dijet_tp as AD  # noqa: E402
from coffea import util  # noqa: E402

YEARS = ["2022", "2022EE", "2023", "2023BPix", "2024"]
SAMPLES = ["ggF", "VBF", "VH"]
SLICES = [(300, 350), (350, 400), (400, 450), (450, 500), (500, 550), (550, 1200)]
THRESH = [300, 350, 400, 450]
SCHEMES = {"tagger": ["fail", "pass_bb", "pass_cc"], "txbb": ["txbb_lt04", "txbb_04to06", "txbb_ge06"]}
LABEL = {"fail": "fail", "pass_bb": "pass-bb", "pass_cc": "pass-cc", "txbb_lt04": "TXbb < 0.4",
         "txbb_04to06": "0.4 ≤ TXbb < 0.6", "txbb_ge06": "TXbb ≥ 0.6"}
SUB = {"fail": ("score", [0, .2, .4, .6, .82]), "pass_bb": ("score", [.82, .9, .95, 1.0001]),
       "pass_cc": ("score", [.82, .9, .95, 1.0001]), "txbb_lt04": ("txbb", [0, .1, .2, .3, .4]),
       "txbb_04to06": ("txbb", [.4, .5, .6]), "txbb_ge06": ("txbb", [.6, .8, .9, .95, 1.0001])}
METHODS = ["ttbar", "qcd_mu", "qcd_dijet"]
MLABEL = {"ttbar": "data/ttbar (isolated μ)", "qcd_mu": "data/QCD (non-isolated μ)",
          "qcd_dijet": "data/QCD (dijet T&P)"}
COLOR = {"ttbar": "#2a78d6", "qcd_mu": "#eb6834", "qcd_dijet": "#1baf7a"}
MARKER = {"ttbar": "o", "qcd_mu": "s", "qcd_dijet": "^"}
SCOLOR = {"ggF": "#2a78d6", "VBF": "#eb6834", "VH": "#1baf7a"}
MIN_N = 30


def add_txbb(c, year, glopart=None):
    """TXbb = Xbb / (Xbb + QCD) from the stored TXbbcc, Xbb, Xcc. glopart: whether the
    record's scores are GloParT (2024, and the private-v14 2022-2023 inputs) or
    ParticleNet (central v12 2022-2023); default by year."""
    xbb, xcc, s = c["xbb"], c["xcc"], c["score"]
    if glopart is None:
        glopart = year == "2024"
    if glopart:
        with np.errstate(divide="ignore", invalid="ignore"):
            qcd = (xbb + xcc) * (1.0 / np.clip(s, 1e-9, None) - 1.0)
            t = np.where(s > 0, xbb / (xbb + qcd), -1.0)
    else:
        t = xbb.copy()
    c["txbb"] = np.nan_to_num(t, nan=-1.0)
    return c


def category(c, r):
    s, wp = c["score"], sf.TXBB_WP
    if r == "fail":
        return (s >= 0) & (s < wp)
    if r == "pass_bb":
        return (s >= wp) & (c["xbb"] > c["xcc"])
    if r == "pass_cc":
        return (s >= wp) & (c["xcc"] > c["xbb"])
    t = c["txbb"]
    return {"txbb_lt04": (t >= 0) & (t < 0.4), "txbb_04to06": (t >= 0.4) & (t < 0.6),
            "txbb_ge06": t >= 0.6}[r]


def weff(w, den, num):
    """Weighted efficiency, binomial error on the effective count."""
    sw, sw2 = w[den].sum(), (w[den] ** 2).sum()
    if sw <= 0:
        return np.nan, np.nan, 0.0
    e = w[den & num].sum() / sw
    neff = sw * sw / sw2
    return e, np.sqrt(max(e * (1 - e), 1.0 / neff) / neff), neff


# ---------------------------------------------------------------- inputs
def _load_rts(year, base, jobs, extra_cols=()):
    os.environ.update(RTS_BASE=base, RTS_YEARS=year, RTS_JOBS=jobs)
    import analyze_ref_trigger_study as A
    A = importlib.reload(A)
    for c in extra_cols:
        if c not in A.COLS:
            A.COLS.append(c)
    A.DROP_QCD_BINS = set()  # 170-300 is physics below 450 GeV
    return A, A.load_year(year)


# --v14: 2022-2023 records on the analysis's private NanoAODv14 (GloParT categories).
# The QCD mu-enriched MC exists only in central v12 (ParticleNet categories), so for
# qcd_mu the data comes from v14 and the MC from v12 ("option 1"; the category
# definition changes the MC efficiency by 0.0% at >= 450, +2.4-4.5% at 350-450).
V14 = False
V14_YEARS = ("2022", "2022EE", "2023", "2023BPix")
MUON_INPUTS = {  # method -> (v12 base, v12 jobs, MC key, v14 base, v14 jobs, MC from v14?)
    "ttbar": ("ref_trig_study_pt300", "ref_trigger_study_jobs_iso_pt300.txt", "ttbar",
              "ref_trig_study_pt300_v14", "ref_trigger_study_jobs_iso_pt300_v14.txt", True),
    "qcd_mu": ("ref_trig_study_anti_pt300", "ref_trigger_study_jobs_anti_pt300_all.txt", "qcd",
               "ref_trig_study_anti_pt300_v14", "ref_trigger_study_jobs_anti_pt300_v14.txt", False),
}


def load_muon_method(year, method, extra_cols=()):
    """(A, D, M, data_glopart, mc_glopart) for 'ttbar' or 'qcd_mu', honouring V14."""
    b12, j12, mc, b14, j14, mc_v14 = MUON_INPUTS[method]
    if V14 and year in V14_YEARS:
        A, Y14 = _load_rts(year, b14, j14, extra_cols)
        D = Y14["data_all"]
        if mc_v14:
            M = Y14[mc]
        else:
            A, Y12 = _load_rts(year, b12, j12, extra_cols)
            M = Y12[mc]
        return A, D, M, True, mc_v14
    A, Y = _load_rts(year, b12, j12, extra_cols)
    return A, Y["data_all"], Y[mc], None, None


def load_muon(year, base=None, jobs=None, mc=None, method=None):
    if method is None:  # legacy call signature: infer the method from the MC key
        method = "ttbar" if mc == "ttbar" else "qcd_mu"
    A, D, M, gd, gm = load_muon_method(year, method)
    if D is None or M is None or not len(D["cand_pt"]) or not len(M["cand_pt"]):
        return None
    nn = len(sf.trigger_dict_periods[year])
    out = {}
    for k, c, g in (("D", D, gd), ("M", M, gm)):
        add_txbb(c, year, g)
        out[k] = dict(c=c, w=c["weight"].astype(float),
                      base=(c["mu_pt"] > 55) & (c["lead_msd"] >= sf.MSD_MIN_AN)
                      & (c["lead_msd"] < sf.MSD_MAX_AN) & (c["cand_pt"] < 1200),
                      ref=A.ref_any(c), sig=A.or_mask(c, nn))
    return out


def load_dijet(year):
    D, Q, _ = AD.load(year)
    if not len(D["cand_pt"]) or not len(Q["cand_pt"]):
        return None
    out = {}
    for k, c in (("D", D), ("M", Q)):
        add_txbb(c, year)
        out[k] = dict(c=c, w=c["weight"].astype(float),
                      base=(c["lead_msd"] >= sf.MSD_MIN_AN) & (c["lead_msd"] < sf.MSD_MAX_AN)
                      & (c["cand_pt"] < 1200),
                      ref=c["ref"], sig=c["sig_bits"] > 0)
    return out


def load_signal(year, sample):
    v14 = V14 and year in V14_YEARS
    sub = "figures_signal_eff_pt300_v14" if v14 else "figures_signal_eff_pt300v2"
    p = os.path.join(HERE, f"signal_eff_{year}/{sub}/{year}/{sample}/sigeff_{year}_{sample}.coffea")
    if not os.path.exists(p):
        return None
    A = util.load(p)["arrays"]["inclusive"]
    out = {}
    for cat in ("baseline", "current_OR"):
        c = {k: np.asarray(v, float) for k, v in A[cat].items()}
        c.setdefault("w", np.ones_like(c["pt"]))
        c["lead_msd"] = c["msd"]
        c["txbb_stored"] = c["txbb"]
        add_txbb(c, year, True if v14 else None)  # identical formula to the control regions
        c["sel"] = (c["lead_msd"] >= sf.MSD_MIN_AN) & (c["lead_msd"] < sf.MSD_MAX_AN) & (c["cand_pt"] < 1200)
        out[cat] = c
    return out


# ---------------------------------------------------------------- measurements
def sf_in(R, r, lo, hi, extra_d=None, extra_m=None):
    md = R["D"]["base"] & R["D"]["ref"] & category(R["D"]["c"], r) \
        & (R["D"]["c"]["cand_pt"] >= lo) & (R["D"]["c"]["cand_pt"] < hi)
    mm = R["M"]["base"] & R["M"]["ref"] & category(R["M"]["c"], r) \
        & (R["M"]["c"]["cand_pt"] >= lo) & (R["M"]["c"]["cand_pt"] < hi)
    if extra_d is not None:
        md &= extra_d; mm &= extra_m
    ed, ede, nd = weff(R["D"]["w"], md, R["D"]["sig"])
    em, eme, nm = weff(R["M"]["w"], mm, R["M"]["sig"])
    if nd < MIN_N or nm < MIN_N or not em > 0:
        return dict(sf=np.nan, sf_err=np.nan, eff_data=ed, eff_mc=em, n_data=nd, neff_mc=nm)
    s = ed / em
    return dict(sf=s, sf_err=s * np.hypot(ede / ed if ed else 0, eme / em), eff_data=ed,
                eff_mc=em, n_data=nd, neff_mc=nm)


def flatness(R, r, lo, hi):
    var, E = SUB[r]
    vals = []
    for a, b in zip(E[:-1], E[1:]):
        x = sf_in(R, r, lo, hi, (R["D"]["c"][var] >= a) & (R["D"]["c"][var] < b),
                  (R["M"]["c"][var] >= a) & (R["M"]["c"][var] < b))
        if np.isfinite(x["sf"]):
            vals.append(x["sf"])
    return (max(vals) - min(vals)) if len(vals) >= 2 else np.nan


def alpha(R, r, lo, hi):
    M = R["M"]
    den = M["base"] & category(M["c"], r) & (M["c"]["cand_pt"] >= lo) & (M["c"]["cand_pt"] < hi)
    es, _, n = weff(M["w"], den, M["sig"])
    er, _, _ = weff(M["w"], den, M["ref"])
    eb, _, _ = weff(M["w"], den, M["sig"] & M["ref"])
    return es * er / eb if (n >= MIN_N and eb > 0) else np.nan


def signal_rows(S, r, year, sample):
    rows = []
    B, T = S["baseline"], S["current_OR"]
    for lo, hi in SLICES + [(t, 1200) for t in THRESH]:
        mb = B["sel"] & category(B, r) & (B["cand_pt"] >= lo) & (B["cand_pt"] < hi)
        mt = T["sel"] & category(T, r) & (T["cand_pt"] >= lo) & (T["cand_pt"] < hi)
        yb, yt = B["w"][mb].sum(), T["w"][mt].sum()
        rows.append(dict(year=year, sample=sample, cat=r, lo=lo, hi=hi,
                         kind="slice" if (lo, hi) in SLICES else "cumulative",
                         y_base=yb, y_trig=yt, n_base=int(mb.sum()), eff=yt / yb if yb > 0 else np.nan))
    return rows


# ---------------------------------------------------------------- figures
def fig_sf(rows, scheme, kind, path):
    cats = SCHEMES[scheme]
    fig, axs = plt.subplots(len(YEARS), 3, figsize=(13, 2.4 * len(YEARS)), sharex=True, squeeze=False)
    for i, y in enumerate(YEARS):
        for j, r in enumerate(cats):
            ax = axs[i][j]
            for k, m in enumerate(METHODS):
                sel = [x for x in rows if x["year"] == y and x["cat"] == r and x["method"] == m and x["kind"] == kind]
                if not sel:
                    continue
                if kind == "slice":
                    xc = np.array([0.5 * (x["lo"] + min(x["hi"], 650)) for x in sel]) + (k - 1) * 6
                else:
                    xc = np.array([x["lo"] for x in sel]) + (k - 1) * 4
                ax.errorbar(xc, [x["sf"] for x in sel], yerr=[x["sf_err"] for x in sel], color=COLOR[m],
                            marker=MARKER[m], ms=5, lw=2 if kind == "cumulative" else 0,
                            elinewidth=1.2, capsize=0, label=MLABEL[m])
            ax.axhline(1, color="#888", lw=0.8, ls="--")
            ax.axvline(450, color="#888", lw=0.8, ls=":")
            ax.set_ylim(0.55, 1.3); ax.grid(alpha=0.25)
            if i == 0:
                ax.set_title(LABEL[r], fontsize=11)
            if j == 0:
                ax.set_ylabel(f"{y}\nSF", fontsize=10)
            if i == len(YEARS) - 1:
                ax.set_xlabel("candidate-jet $p_T$ slice [GeV] (last: ≥550)" if kind == "slice"
                              else "candidate-jet $p_T$ threshold [GeV]")
    axs[0][0].legend(fontsize=8, loc="lower right")
    fig.tight_layout(); fig.savefig(path, dpi=140); plt.close(fig)


def fig_signal(srows, scheme, path):
    cats = SCHEMES[scheme]
    fig, axs = plt.subplots(2, 3, figsize=(13, 6.5), squeeze=False)
    for j, r in enumerate(cats):
        for s in SAMPLES:
            for i, y in enumerate(YEARS):
                sel = [x for x in srows if x["year"] == y and x["cat"] == r and x["sample"] == s and x["kind"] == "slice"]
                if not sel:
                    continue
                xc = [0.5 * (x["lo"] + min(x["hi"], 650)) for x in sel]
                axs[0][j].plot(xc, [x["eff"] for x in sel], color=SCOLOR[s], marker="o", ms=3, lw=1.2,
                               alpha=0.35 + 0.13 * i, label=s if i == len(YEARS) - 1 else None)
            g = []
            for y in YEARS:
                c = {x["lo"]: x["y_trig"] for x in srows if x["year"] == y and x["cat"] == r
                     and x["sample"] == s and x["kind"] == "cumulative"}
                g.append([c[t] / c[450] if c.get(450) else np.nan for t in THRESH])
            g = np.nanmean(np.array(g), axis=0)
            axs[1][j].plot(THRESH, g, color=SCOLOR[s], marker="o", ms=6, lw=2, label=s)
        axs[0][j].set_title(LABEL[r], fontsize=11); axs[0][j].set_ylim(0.5, 1.02); axs[0][j].grid(alpha=0.25)
        axs[0][j].axvline(450, color="#888", lw=0.8, ls=":")
        axs[1][j].axhline(1, color="#888", lw=0.8, ls="--"); axs[1][j].grid(alpha=0.25)
        axs[1][j].set_xlabel("candidate-jet $p_T$ threshold [GeV]")
        axs[0][j].set_xlabel("candidate-jet $p_T$ slice [GeV] (last: ≥550)")
    axs[0][0].set_ylabel("signal MC trigger eff.\n(5 years, darker = later)")
    axs[1][0].set_ylabel("triggered signal yield\nrelative to ≥450 (5-year mean)")
    axs[0][0].legend(fontsize=9, loc="lower right"); axs[1][0].legend(fontsize=9)
    fig.tight_layout(); fig.savefig(path, dpi=140); plt.close(fig)


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--years", default=",".join(YEARS))
    ap.add_argument("--outdir", default="figures_threshold")
    ap.add_argument("--v14", action="store_true",
                    help="2022-2023 from the private-NanoAODv14 (GloParT) records; see MUON_INPUTS")
    ap.add_argument("--combine", action="store_true",
                    help="read <outdir>/<year>/*.csv of all years, write derived csv + figures")
    a = ap.parse_args()
    global V14
    V14 = a.v14
    os.makedirs(a.outdir, exist_ok=True)
    if a.combine:
        return combine(a.outdir)
    for y in a.years.split(","):
        measure_year(y, os.path.join(a.outdir, y))


def measure_year(y, outdir):
    os.makedirs(outdir, exist_ok=True)
    rows, srows, checks = [], [], []
    loaders = {"ttbar": lambda: load_muon(y, "ref_trig_study_pt300", "ref_trigger_study_jobs_iso_pt300.txt", "ttbar"),
               "qcd_mu": lambda: load_muon(y, "ref_trig_study_anti_pt300", "ref_trigger_study_jobs_anti_pt300_all.txt", "qcd"),
               "qcd_dijet": lambda: load_dijet(y)}
    for m, loader in loaders.items():  # one method in memory at a time
        Rm = loader()
        print(f"[{y}] {m}: " + ("MISSING" if Rm is None else
              f"data {int((Rm['D']['base'] & Rm['D']['ref']).sum())} / MC {int((Rm['M']['base'] & Rm['M']['ref']).sum())} selected"),
              flush=True)
        if Rm is None:
            continue
        for scheme, cats in SCHEMES.items():
            for r in cats:
                if True:
                    for lo, hi in SLICES + [(t, 1200) for t in THRESH]:
                        x = sf_in(Rm, r, lo, hi)
                        rows.append(dict(year=y, scheme=scheme, cat=r, method=m, lo=lo, hi=hi,
                                         kind="slice" if (lo, hi) in SLICES else "cumulative", **x,
                                         flat=flatness(Rm, r, lo, hi), alpha=alpha(Rm, r, lo, hi)))
        del Rm; gc.collect()
    for s in SAMPLES:
        S = load_signal(y, s)
        if S is None:
            print(f"[{y}] signal {s}: MISSING"); continue
        B = S["baseline"]
        ok = B["txbb_stored"] >= 0
        checks.append(f"{y} {s}: derived vs stored TXbb max |diff| "
                      f"{np.max(np.abs(B['txbb'][ok] - B['txbb_stored'][ok])):.2e}; "
                      f"candidate = leading jet in {np.mean(np.isclose(B['cand_pt'], B['pt'])):.0%}")
        for scheme, cats in SCHEMES.items():
            for r in cats:
                for x in signal_rows(S, r, y, s):
                    srows.append(dict(scheme=scheme, **x))
    for fn, rr in (("threshold_sf.csv", rows), ("threshold_signal.csv", srows)):
        if rr:
            with open(os.path.join(outdir, fn), "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(rr[0])); w.writeheader(); w.writerows(rr)
    open(os.path.join(outdir, "checks.txt"), "w").write("\n".join(checks) + "\n")
    print("\n".join(checks))


def _read(path):
    if not os.path.exists(path):
        return []
    out = []
    for r in csv.DictReader(open(path)):
        for k, v in r.items():
            if k in ("year", "scheme", "cat", "method", "kind", "sample"):
                continue
            r[k] = float(v) if v not in ("", "nan") else np.nan
            if k in ("lo", "hi"):
                r[k] = int(r[k])
        out.append(r)
    return out


def combine(outdir):
    matplotlib.rcdefaults()  # scale_factor_2d installs the mplhep style, which inflates fonts
    rows, srows = [], []
    for y in YEARS:
        rows += _read(os.path.join(outdir, y, "threshold_sf.csv"))
        srows += _read(os.path.join(outdir, y, "threshold_signal.csv"))
    for fn, rr in (("threshold_sf.csv", rows), ("threshold_signal.csv", srows)):
        if rr:
            with open(os.path.join(outdir, fn), "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(rr[0])); w.writeheader(); w.writerows(rr)
    years = sorted({r["year"] for r in rows}, key=YEARS.index)

    # signal-weighted SF and SF-corrected gain: slice SFs weighted by the triggered
    # signal yield of each slice (all three samples summed with equal weight per
    # sample, i.e. each sample's yield normalised to its own >= 450 total)
    derived = []
    for y in years:
        for scheme, cats in SCHEMES.items():
            for r in cats:
                sl = {}
                for s in SAMPLES:
                    tot = sum(x["y_trig"] for x in srows if x["year"] == y and x["cat"] == r and x["sample"] == s
                              and x["kind"] == "cumulative" and x["lo"] == 450)
                    for x in srows:
                        if (x["year"], x["cat"], x["sample"], x["kind"]) == (y, r, s, "slice") and tot > 0:
                            sl[(x["lo"], x["hi"])] = sl.get((x["lo"], x["hi"]), 0) + x["y_trig"] / tot
                for m in METHODS:
                    sfs = {(x["lo"], x["hi"]): x for x in rows if (x["year"], x["cat"], x["method"], x["kind"]) == (y, r, m, "slice")}
                    for t in THRESH:
                        ks = [k for k in sl if k[0] >= t and k in sfs and np.isfinite(sfs[k]["sf"])]
                        wsum = sum(sl[k] for k in ks)
                        if not ks or wsum <= 0:
                            continue
                        swsf = sum(sl[k] * sfs[k]["sf"] for k in ks) / wsum
                        err = np.sqrt(sum((sl[k] * sfs[k]["sf_err"]) ** 2 for k in ks)) / wsum
                        miss = sum(sl[k] for k in sl if k[0] >= t) - wsum
                        base = sum(sl[k] * sfs[k]["sf"] for k in sl if k[0] >= 450 and k in sfs and np.isfinite(sfs[k]["sf"]))
                        derived.append(dict(year=y, scheme=scheme, cat=r, method=m, thresh=t, sigw_sf=swsf,
                                            sigw_sf_err=err, uncovered_signal_frac=miss,
                                            gain_raw=sum(sl[k] for k in sl if k[0] >= t) / max(sum(sl[k] for k in sl if k[0] >= 450), 1e-12),
                                            gain_sfcorr=sum(sl[k] * sfs[k]["sf"] for k in ks) / base if base > 0 else np.nan))
    if derived:
        with open(os.path.join(outdir, "threshold_derived.csv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(derived[0])); w.writeheader(); w.writerows(derived)

    for scheme in SCHEMES:
        fig_sf(rows, scheme, "slice", os.path.join(outdir, f"sf_slices_{scheme}.png"))
        fig_sf(rows, scheme, "cumulative", os.path.join(outdir, f"sf_cumulative_{scheme}.png"))
        if srows:
            fig_signal(srows, scheme, os.path.join(outdir, f"signal_{scheme}.png"))
    print(f"-> {outdir}/")


if __name__ == "__main__":
    main()
