#!/usr/bin/env python3
"""
Fill (pT, rho, mass, N2) histograms from the analysis skims (signal-ggf region)
with NO rho cut applied, to study where the rho window [-6, -2.1] should sit
for the low-pT (300-450 GeV) bins.

Reads only the needed columns, one parquet file at a time (low memory), and
writes one .npz per (year, process) with histograms split by TXbbXcc pass/fail.

Normalisation follows hbb.utils.load_samples:  w = weight / sum(genWeight)
(sum from the dataset pickles); data weight = 1.
"""
import argparse
import pickle
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq

SKIM = Path("/eos/uscms/store/user/lpchbbrun3/skims")

PROCS = {
    "QCD": ["QCD_HT-200to400", "QCD_HT-400to600", "QCD_HT-600to800", "QCD_HT-800to1000",
            "QCD_HT-1000to1200", "QCD_HT-1200to1500", "QCD_HT-1500to2000", "QCD_HT-2000"],
    "ggFbb": ["GluGluHto2B_PT-200_M-125"],
    "VBFbb": ["VBFHto2B_M-125"],
    "Zjets": ["Zto2Q-4Jets_Bin-HT-400to800", "Zto2Q-4Jets_Bin-HT-800to1500",
              "Zto2Q-4Jets_Bin-HT-1500to2500", "Zto2Q-4Jets_Bin-HT-2500"],
    "Wjets": ["Wto2Q-3Jets_Bin-HT-400to800", "Wto2Q-3Jets_Bin-HT-800to1500",
              "Wto2Q-3Jets_Bin-HT-1500to2500", "Wto2Q-3Jets_Bin-HT-2500"],
    "ttbar": ["TTto4Q", "TTtoLNu2Q", "TTto2L2Nu"],
    "Jetdata": "JetMET_Run",  # prefix
}
# 2022-2023 skims use the older V+jets binning and the dipoleRecoilOn VBF sample
PROCS_2223 = {
    **PROCS,
    "QCD": PROCS["QCD"],  # 2023 has no QCD_HT-2000 skim; missing datasets are skipped
    "VBFbb": ["VBFHto2B_M-125_dipoleRecoilOn"],
    "Zjets": ["Zto2Q-4Jets_HT-200to400", "Zto2Q-4Jets_HT-400to600", "Zto2Q-4Jets_HT-600to800", "Zto2Q-4Jets_HT-800"],
    "Wjets": ["Wto2Q-3Jets_HT-200to400", "Wto2Q-3Jets_HT-400to600", "Wto2Q-3Jets_HT-600to800", "Wto2Q-3Jets_HT-800"],
}
PROCS_BY_YEAR = {"2024": PROCS, "2022": PROCS_2223, "2022EE": PROCS_2223, "2023": PROCS_2223, "2023BPix": PROCS_2223}

COLS = ["weight", "FatJet0_pt", "FatJet0_msd", "FatJet0_ParTmassGeneric",
        "FatJet0_n2b1", "FatJet0_ParTPXbbXcc"]
# analysis trigger OR split into online-b-tag paths and plain jet/HT paths (triggers.json)
_TRIG_2022 = (["AK8PFJet250_SoftDropMass40_PFAK8ParticleNetBB0p35",
               "QuadPFJet70_50_40_35_PFBTagParticleNet_2BTagSum0p65"],
              ["AK8PFJet425_SoftDropMass40", "PFJet500", "PFHT1050"])
_TRIG_2023 = (["AK8PFJet250_SoftDropMass40_PNetBB0p06", "PFHT340_QuadPFJet70_50_40_40_PNet2BTagMean0p70"],
              ["AK8PFJet425_SoftDropMass40", "PFJet500", "PFHT1050"])
TRIGGERS = {
    "2024": (["AK8PFJet250_SoftDropMass40_PNetBB0p06"], ["AK8PFJet425_SoftDropMass30", "PFJet500", "PFHT1050"]),
    "2022": _TRIG_2022, "2022EE": _TRIG_2022, "2023": _TRIG_2023, "2023BPix": _TRIG_2023,
}
TRIG_MODE = "all"  # all | nobb (jet/HT triggers only) | bbonly (b-tag paths only)

WP = 0.82
PT_BINS = np.array([300, 350, 400, 450, 500, 550, 600, 700, 800, 1200], dtype=float)
RHO_BINS = np.linspace(-8, 0, 81)
MASS_BINS = np.linspace(0, 300, 61)
N2_BINS = np.linspace(0, 0.5, 51)
CATS = ["fail", "pass"]


def empty():
    nc, npt = len(CATS), len(PT_BINS) - 1
    nr, nm, nn = len(RHO_BINS) - 1, len(MASS_BINS) - 1, len(N2_BINS) - 1
    h = {}
    for v in ["parT", "msd"]:  # rho / mass built from ParT generic mass or softdrop mass
        h[f"rho_{v}"] = np.zeros((nc, npt, nr))
        h[f"rho_{v}_w2"] = np.zeros((nc, npt, nr))
        h[f"mass_{v}"] = np.zeros((nc, npt, nm))
        h[f"mass_{v}_w2"] = np.zeros((nc, npt, nm))
        h[f"n2_{v}"] = np.zeros((nc, npt, nr, nn))  # N2 vs rho
    return h


def fill_file(args):
    path, norm, trig_mode, (trig_bb, trig_jet) = args
    h = empty()
    try:
        names = set(pq.read_schema(path).names)
        trig_bb, trig_jet = [b for b in trig_bb if b in names], [b for b in trig_jet if b in names]
        cols = COLS + ([] if trig_mode == "all" else trig_bb + trig_jet)
        t = pq.read_table(path, columns=cols, filters=[("FatJet0_pt", ">=", 300.0),
                                                       ("FatJet0_pt", "<", 1200.0)])
    except Exception as e:  # noqa: BLE001
        print(f"  skip {path}: {e}")
        return h, 0
    if t.num_rows == 0:
        return h, 0
    d = {c: t.column(c).to_numpy(zero_copy_only=False).astype(float) for c in cols}
    w = d["weight"] * norm
    if trig_mode != "all":
        none = np.zeros(len(w), bool)
        jet = np.any([d[k] > 0 for k in trig_jet] + [none], axis=0)
        bb = np.any([d[k] > 0 for k in trig_bb] + [none], axis=0)
        w = w * (jet if trig_mode == "nobb" else (~jet & bb))
    pt = d["FatJet0_pt"]
    cat = (d["FatJet0_ParTPXbbXcc"] > WP).astype(int)
    ipt = np.digitize(pt, PT_BINS) - 1
    n2 = np.clip(d["FatJet0_n2b1"], N2_BINS[0], N2_BINS[-1] - 1e-6)
    for v, m in [("parT", d["FatJet0_ParTmassGeneric"]), ("msd", d["FatJet0_msd"])]:
        with np.errstate(divide="ignore", invalid="ignore"):
            rho = 2 * np.log(m / pt)
        rho = np.where(np.isfinite(rho), rho, RHO_BINS[0] - 1)  # m<=0 -> underflow
        rho_c = np.clip(rho, RHO_BINS[0], RHO_BINS[-1] - 1e-6)  # keep over/underflow in edge bins
        m_c = np.clip(m, MASS_BINS[0], MASS_BINS[-1] - 1e-6)
        ok = (ipt >= 0) & (ipt < len(PT_BINS) - 1)
        for ic in range(len(CATS)):
            s = ok & (cat == ic)
            sample = (ipt[s], rho_c[s])
            h[f"rho_{v}"][ic] += np.histogram2d(*sample, bins=[np.arange(len(PT_BINS)), RHO_BINS], weights=w[s])[0]
            h[f"rho_{v}_w2"][ic] += np.histogram2d(*sample, bins=[np.arange(len(PT_BINS)), RHO_BINS], weights=w[s] ** 2)[0]
            h[f"mass_{v}"][ic] += np.histogram2d(ipt[s], m_c[s], bins=[np.arange(len(PT_BINS)), MASS_BINS], weights=w[s])[0]
            h[f"mass_{v}_w2"][ic] += np.histogram2d(ipt[s], m_c[s], bins=[np.arange(len(PT_BINS)), MASS_BINS], weights=w[s] ** 2)[0]
            h[f"n2_{v}"][ic] += np.histogramdd(np.stack([ipt[s], rho_c[s], n2[s]], axis=1),
                                               bins=[np.arange(len(PT_BINS)), RHO_BINS, N2_BINS], weights=w[s])[0]
    return h, t.num_rows


def sumw(ds_dir: Path) -> float:
    tot = 0.0
    for pk in (ds_dir / "pickles").glob("*.pkl"):
        with pk.open("rb") as f:
            out = pickle.load(f)
        for key in out:
            tot += next(iter(out[key]["nominal"]["sumw"].values()))
    return tot


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="26Aug18")
    ap.add_argument("--year", default="2024")
    ap.add_argument("--region", default="signal-ggf")
    ap.add_argument("--procs", nargs="+", default=list(PROCS))  # same keys for every year
    ap.add_argument("--outdir", default="hists")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--trig-mode", default=TRIG_MODE, choices=["all", "nobb", "bbonly"])
    args = ap.parse_args()

    base = SKIM / args.tag / args.year
    out = Path(args.outdir) / args.year
    out.mkdir(parents=True, exist_ok=True)

    procs = PROCS_BY_YEAR[args.year]
    for proc in args.procs:
        spec = procs[proc]
        is_data = isinstance(spec, str)
        datasets = sorted(p.name for p in base.glob(f"{spec}*")) if is_data else spec
        tasks = []
        for ds in datasets:
            dd = base / ds
            files = sorted((dd / "parquet" / "nominal" / args.region).glob("*.parquet"))
            if not files or not (dd / "pickles").is_dir():
                print(f"[{proc}] no files for {ds}")
                continue
            norm = 1.0 if is_data else 1.0 / sumw(dd)
            tasks += [(str(f), norm, args.trig_mode, TRIGGERS[args.year]) for f in files]
        print(f"[{proc}] {len(datasets)} datasets, {len(tasks)} files")
        tot, nev = empty(), 0
        with ProcessPoolExecutor(args.workers) as ex:
            for h, n in ex.map(fill_file, tasks, chunksize=2):
                for k in tot:
                    tot[k] += h[k]
                nev += n
        np.savez_compressed(out / f"{proc}.npz", **tot, pt_bins=PT_BINS, rho_bins=RHO_BINS,
                            mass_bins=MASS_BINS, n2_bins=N2_BINS, nev=nev)
        print(f"[{proc}] {nev} rows -> {out / f'{proc}.npz'}")


if __name__ == "__main__":
    main()
