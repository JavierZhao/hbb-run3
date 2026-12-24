"""Reference-trigger firing fraction in the single-muon dataset itself.

Caveat this measures: our data comes from the Muon primary dataset, which is
defined by a broad muon-trigger OR. So the denominator here is "events the Muon
PD kept that pass our selection", not an unbiased sample. The number below is
therefore the efficiency of our 4-path reference OR *relative to the PD*, not
the absolute single-muon trigger efficiency, which needs an orthogonal dataset
(JetMET) or a Z->mumu tag-and-probe.
"""
import sys, os
sys.argv = sys.argv[:1]
os.environ["DROP_QCD_BINS"] = "PT_170to300"
import numpy as np
import analyze_ref_trigger_study as A

MU_BINS = [(25, 30), (30, 40), (40, 50), (50, 55), (55, 60), (60, 100), (100, 1e9)]
PT_BINS = [(450, 500), (500, 550), (550, 650), (650, 1000)]

print("Fraction of selected Muon-PD data events firing the reference OR")
print(f"{'period':9s} {'region':8s} {'mu>25':>16s} {'mu>55':>16s}    "
      + "  ".join(f"{f'mu {a}-{b if b<1e8 else 99}':>9s}" for a, b in MU_BINS))
for y in A.YEARS:
    Y = A.load_year(y)
    D = Y["data_all"]
    for r in A.REGIONS:
        base = A.window(D) & A.region_mask(D, r)
        row = f"{y:9s} {r:8s}"
        for cut in (25, 55):
            m = base & (D["mu_pt"] > cut)
            e, er, *_ = A.eff(D, m, A.ref_any(D))
            row += f" {A.fmt(e, er, 3):>16s}"
        row += "    "
        for a, b in MU_BINS:
            m = base & (D["mu_pt"] > a) & (D["mu_pt"] <= b)
            row += f" {A.eff(D, m, A.ref_any(D))[0]:9.3f}" if m.sum() >= 20 else f" {'--':>9s}"
        print(row)

print("\nSame, vs leading-jet pT (muon pT > 25):")
print(f"{'period':9s} {'region':8s}" + "".join(f" {f'{a}-{b}':>10s}" for a, b in PT_BINS))
for y in A.YEARS:
    Y = A.load_year(y)
    D = Y["data_all"]
    for r in A.REGIONS:
        base = A.window(D) & A.region_mask(D, r) & (D["mu_pt"] > 25)
        row = f"{y:9s} {r:8s}"
        for a, b in PT_BINS:
            m = base & (D["lead_pt"] >= a) & (D["lead_pt"] < b)
            row += f" {A.eff(D, m, A.ref_any(D))[0]:10.3f}" if m.sum() >= 20 else f" {'--':>10s}"
        print(row)
