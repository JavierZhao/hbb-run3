"""List the batch outputs a submit_mu55_rerun.sh production should have produced and
report the missing ones (same slicing as the submit script: data per era, ttbar MC,
QCD per pT-hat bin, BATCH files each).

Usage:  python3 check_sf_batches.py --year 2024 --tag _mu55tt --batch 25 [--samples data,ttbar,qcd]
        [--infiles infiles_v14]
"""
import argparse, json, os

ERAS = {"2022": ["Muon_Run2022C", "Muon_Run2022D"],
        "2022EE": ["Muon_Run2022E", "Muon_Run2022F", "Muon_Run2022G"],
        "2023": ["Muon0_Run2023C-v3", "Muon0_Run2023C-v4", "Muon1_Run2023C-v3", "Muon1_Run2023C-v4"],
        "2023BPix": ["Muon0_Run2023D-v1", "Muon0_Run2023D-v2", "Muon1_Run2023D-v1", "Muon1_Run2023D-v2"],
        "2024": ["Muon0_Run2024C", "Muon0_Run2024D", "Muon0_Run2024E", "Muon0_Run2024F", "Muon0_Run2024G",
                 "Muon0_Run2024H", "Muon0_Run2024I", "Muon1_Run2024C", "Muon1_Run2024D", "Muon1_Run2024E",
                 "Muon1_Run2024F", "Muon1_Run2024G", "Muon1_Run2024I", "Muon1_Run2024H",
                 "Muon0_Run2024I_v2", "Muon1_Run2024I_v2"]}
QCD_BINS = ["PT_170to300", "PT_300to470", "PT_470to600", "PT_600to800", "PT_800to1000", "PT_1000"]


def nbatch(n, b):
    return (n + b - 1) // b


def expected(year, tag, batch, samples, infiles):
    out = []
    for r in ("fail", "pass_bb", "pass_cc"):
        pre = f"sf_2d_{year}_Inclusive_{r}_"
        if "data" in samples:
            d = json.load(open(f"{infiles}/{year}/{year}_MuonData.json"))
            for era in ERAS[year]:
                for b in range(nbatch(len(d.get(era, [])), batch)):
                    out.append(f"{pre}ttbar{tag}_{era}_b{b:02d}_data.coffea")
        if "ttbar" in samples:
            n = len(json.load(open(f"{infiles}/{year}/{year}_ttbar.json"))["TTtoLNu2Q"])
            for b in range(nbatch(n, batch)):
                out.append(f"{pre}ttbar{tag}_mc_b{b:02d}_mc.coffea")
        if "qcd" in samples:
            q = json.load(open(f"{infiles}/{year}/{year}_QCD_MuEnriched.json"))
            for bn in QCD_BINS:
                for b in range(nbatch(len(q.get(f"QCD_MuEnriched_{bn}", [])), batch)):
                    out.append(f"{pre}qcd_muenriched{tag}_{bn}_b{b:02d}_mc.coffea")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--batch", type=int, required=True)
    ap.add_argument("--samples", default="data,ttbar")
    ap.add_argument("--infiles", default="infiles")
    a = ap.parse_args()
    exp = expected(a.year, a.tag, a.batch, a.samples.split(","), a.infiles)
    od = f"sf_2d_{a.year}/output"
    miss = [f for f in exp if not os.path.exists(os.path.join(od, f))]
    print(f"{a.year} {a.tag}: {len(exp) - len(miss)}/{len(exp)} batch outputs present")
    for f in miss:
        print("  MISSING", f)


if __name__ == "__main__":
    main()
