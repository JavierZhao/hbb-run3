"""Is the reference trigger fully efficient for our selection, and does it sculpt?

Two things the muon-pT turn-on alone does not answer:
  (1) its efficiency integrated over the SF selection, and
  (2) whether that efficiency depends on the variables the SF is binned in
      (leading-jet pT and mSD). A flat dependence means the reference does not
      sculpt the denominator, so it cancels in the data/MC efficiency ratio.
"""
import sys
sys.argv = sys.argv[:1]
import os
os.environ["DROP_QCD_BINS"] = "PT_170to300"
import numpy as np
import analyze_ref_trigger_study as A

PT_BINS = [(450, 500), (500, 550), (550, 650), (650, 1000)]
MSD_BINS = [(40, 70), (70, 100), (100, 150), (150, 300)]

for cut in (25, 55):
    print(f"\n=== offline muon pT > {cut} ===")
    print(f"{'period':9s} {'region':8s} {'MC':6s} {'eff(ref) integrated':>20s}"
          + "".join(f" {f'pT {a}-{b}':>12s}" for a, b in PT_BINS)
          + "".join(f" {f'mSD {a}-{b}':>13s}" for a, b in MSD_BINS))
    for y in A.YEARS:
        Y = A.load_year(y)
        for r in A.REGIONS:
            for mc in ("ttbar", "qcd"):
                M = Y[mc]
                base = A.window(M) & A.region_mask(M, r) & (M["mu_pt"] > cut)
                if base.sum() < 50:
                    continue
                e, er, *_ = A.eff(M, base, A.ref_any(M))
                row = f"{y:9s} {r:8s} {mc:6s} {A.fmt(e, er, 3):>20s}"
                for a, b in PT_BINS:
                    m = base & (M["lead_pt"] >= a) & (M["lead_pt"] < b)
                    row += f" {A.eff(M, m, A.ref_any(M))[0]:12.3f}" if m.sum() >= 30 else f" {'--':>12s}"
                for a, b in MSD_BINS:
                    m = base & (M["lead_msd"] >= a) & (M["lead_msd"] < b)
                    row += f" {A.eff(M, m, A.ref_any(M))[0]:13.3f}" if m.sum() >= 30 else f" {'--':>13s}"
                print(row)
