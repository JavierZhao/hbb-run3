"""How far is the stored NanoAOD AK8 pT (what the trigger-SF code uses) from the
pT the analysis cuts on (main-hbb-run3 re-applies JEC from raw pT, + JER in MC)?

Applies main-hbb-run3's own apply_jerc (same JEC/JER versions, same field
preparation as objects.set_ak8jets / categorizer) to a few files per sample and
compares, for the leading two AK8 jets with |eta| < 2.5 and stored pT > 250:
  ratio = corrected pT / stored pT  (median, 16-84% band) in stored-pT bins
  migrations across 350 and 450 GeV
Writes a CSV used by jec_sf_shift.py.

Usage (coffea apptainer): python3 jec_check.py --out figures_jec/jec_ratio.csv
"""
import argparse, csv, json, os, sys
import numpy as np
import awkward as ak
from coffea.nanoevents import NanoEventsFactory, NanoAODSchema

sys.path.insert(0, "/uscms_data/d3/zzhao2/main-hbb-run3/src")
from hbb.corrections import apply_jerc  # noqa: E402

NanoAODSchema.warn_missing_crossrefs = False
PT_BINS = [250, 300, 350, 400, 450, 500, 600, 800, 1200]
V12, V14 = "infiles", "infiles_v14"
# label, year, infiles dir, json, key, is_data, jec run key
SAMPLES = [
    ("2022EE data v12", "2022EE", V12, "MuonData", "Muon_Run2022F", True, "2022EE_Run2022F"),
    ("2022EE data v14", "2022EE", V14, "MuonData", "Muon_Run2022F", True, "2022EE_Run2022F"),
    ("2022EE ttbar v12", "2022EE", V12, "ttbar", "TTtoLNu2Q", False, "2022EE_mc"),
    ("2022EE ttbar v14", "2022EE", V14, "ttbar", "TTtoLNu2Q", False, "2022EE_mc"),
    ("2022EE QCDmu v12", "2022EE", V12, "QCD_MuEnriched", "QCD_MuEnriched_PT_470to600", False, "2022EE_mc"),
    ("2023BPix data v12", "2023BPix", V12, "MuonData", "Muon0_Run2023D-v1", True, "2023BPix_Run2023D"),
    ("2023BPix data v14", "2023BPix", V14, "MuonData", "Muon0_Run2023D-v1", True, "2023BPix_Run2023D"),
    ("2023BPix ttbar v12", "2023BPix", V12, "ttbar", "TTtoLNu2Q", False, "2023BPix_mc"),
    ("2023BPix ttbar v14", "2023BPix", V14, "ttbar", "TTtoLNu2Q", False, "2023BPix_mc"),
    ("2023BPix QCDmu v12", "2023BPix", V12, "QCD_MuEnriched", "QCD_MuEnriched_PT_470to600", False, "2023BPix_mc"),
    ("2024 data v15", "2024", V12, "MuonData", "Muon0_Run2024G", True, "2024_Run2024G"),
    ("2024 ttbar v15", "2024", V12, "ttbar", "TTtoLNu2Q", False, "2024_mc"),
    ("2024 QCDmu v15", "2024", V12, "QCD_MuEnriched", "QCD_MuEnriched_PT_470to600", False, "2024_mc"),
]


def prep(fj, rho, is_data):
    """main-hbb-run3 objects.set_ak8jets jerc fields, then (categorizer) the
    v14/v15 subjet-index field drop -- same order as the analysis."""
    fj["pt_raw"] = (1 - fj.rawFactor) * fj.pt
    fj["mass_raw"] = (1 - fj.rawFactor) * fj.mass
    fj["event_rho"] = ak.broadcast_arrays(rho, fj.pt)[0]
    if not is_data:
        fj["pt_gen"] = ak.values_astype(ak.fill_none(fj.matched_gen.pt, 0), np.float32)
    keep = [f for f in fj.fields if ("nConstituents" not in f and "IdxG" not in f
                                     and "Idx1G" not in f and "Idx2G" not in f)]
    return ak.zip({f: fj[f] for f in keep}, with_name="FatJet", behavior=fj.behavior)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="figures_jec/jec_ratio.csv")
    ap.add_argument("--files", type=int, default=3)
    ap.add_argument("--events", type=int, default=150000)
    ap.add_argument("--only", default=None, help="run only samples whose label contains this")
    a = ap.parse_args()
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    rows = []
    for lab, year, idir, js, key, is_data, runkey in SAMPLES:
        if a.only and a.only not in lab:
            continue
        files = json.load(open(f"{idir}/{year}/{year}_{js}.json"))[key]
        files = [files[i] for i in np.linspace(0, len(files) - 1, a.files).astype(int)]
        S, C = [], []
        for f in files:
            if not f.startswith("root://"):
                f = "root://cmsxrootd.fnal.gov/" + f
            try:
                ev = NanoEventsFactory.from_root({f: "Events"}, schemaclass=NanoAODSchema,
                                                 entry_stop=a.events, mode="eager").events()
            except Exception as e:  # noqa: BLE001
                print(f"[{lab}] skip {f[-60:]}: {e}"); continue
            fj = prep(ev.FatJet, ev.Rho.fixedGridRhoFastjetAll, is_data)
            cj = apply_jerc(fj, "AK8", year, runkey)
            sel = (fj.pt > 250) & (abs(fj.eta) < 2.5) & (ak.local_index(fj.pt) < 2)
            S.append(ak.to_numpy(ak.flatten(fj.pt[sel]))); C.append(ak.to_numpy(ak.flatten(cj.pt[sel])))
        if not S:
            continue
        s, c = np.concatenate(S), np.concatenate(C); r = c / s
        print(f"[{lab}] jets {len(s)}  median corrected/stored {np.median(r):.4f}")
        for lo, hi in zip(PT_BINS[:-1], PT_BINS[1:]):
            m = (s >= lo) & (s < hi)
            if m.sum() < 30:
                continue
            q16, q50, q84 = np.percentile(r[m], [16, 50, 84])
            rows.append(dict(sample=lab, year=year, data=int(is_data), pt_lo=lo, pt_hi=hi, n=int(m.sum()),
                             ratio_med=q50, ratio_mean=r[m].mean(), q16=q16, q84=q84))
        for t in (350, 450):
            up = np.mean(c[s < t] >= t) if (s < t).any() else np.nan
            dn = np.mean(c[s >= t] < t) if (s >= t).any() else np.nan
            n_s, n_c = (s >= t).sum(), (c >= t).sum()
            print(f"   >= {t}: stored {n_s} corrected {n_c} ({(n_c / max(n_s, 1) - 1) * 100:+.1f}%), "
                  f"stored>=t but corrected<t {dn:.3f}")
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print("->", a.out)


if __name__ == "__main__":
    main()
