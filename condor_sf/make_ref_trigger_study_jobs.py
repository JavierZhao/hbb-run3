"""Write ref_trigger_study_jobs.txt: one line per condor job for the ref-trigger study.

Data: the production muon keys per year (all eras together; per-era identity is
kept by the dataset key). ttbar: TTtoLNu2Q, the production ttbar denominator.
QCD: the pT bins with a published cross section that populate pT > 450 (each bin
separately so it can be xsec/sumw weighted offline).
"""
import json, math, os, re, sys
sys.argv = sys.argv[:1]
import scale_factor_2d as sf

FILES_PER_JOB = 40
QCD_BINS = ["PT_170to300", "PT_300to470", "PT_470to600", "PT_600to800", "PT_800to1000", "PT_1000"]
src = open("scale_factor_2d.py").read()
muon_keys = eval(re.search(r"muon_keys_by_period = (\{.*?\n    \})", src, re.S).group(1))

lines = []
for year in ["2022", "2022EE", "2023", "2023BPix", "2024"]:
    groups = [("data", muon_keys[year], "data"),
              ("ttbar", ["TTtoLNu2Q"], "ttbar")]
    groups += [("qcd", [f"QCD_MuEnriched_{b}"], f"qcd_{b}") for b in QCD_BINS]
    for sample, keys, tag in groups:
        jn = {"data": "MuonData", "ttbar": "ttbar", "qcd": "QCD_MuEnriched"}[sample]
        d = json.load(open(f"infiles/{year}/{year}_{jn}.json"))
        bad = sf.load_bad_files(year)
        n = sum(len([u for u in d.get(k, []) if os.path.basename(u) not in bad]) for k in keys)
        if n == 0:
            print("WARN no files", year, tag); continue
        nslice = math.ceil(n / FILES_PER_JOB)
        for i in range(nslice):
            lines.append(f"{year}, {sample}, {'+'.join(keys)}, {i}/{nslice}, {tag}_{i:03d}of{nslice:03d}")
open("ref_trigger_study_jobs.txt", "w").write("\n".join(lines) + "\n")
from collections import Counter
c = Counter((l.split(", ")[0], l.split(", ")[1]) for l in lines)
for k, v in sorted(c.items()): print(k, v)
print("total jobs:", len(lines))
