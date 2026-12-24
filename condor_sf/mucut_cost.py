import sys, os
sys.argv = sys.argv[:1]
os.environ["DROP_QCD_BINS"] = "PT_170to300"
import analyze_ref_trigger_study as A

print("period    region    data n(>25)  n(>55)   keep     MC keep qcd/ttbar")
for y in A.YEARS:
    Y = A.load_year(y)
    D = Y["data_all"]
    for r in A.REGIONS:
        base = A.window(D) & A.region_mask(D, r) & A.ref_any(D)
        n25 = int((base & (D["mu_pt"] > 25)).sum())
        n55 = int((base & (D["mu_pt"] > 55)).sum())
        mk = []
        for mc in ["qcd", "ttbar"]:
            M = Y[mc]
            b = A.window(M) & A.region_mask(M, r) & A.ref_any(M)
            w = M["weight"]
            mk.append(100 * w[b & (M["mu_pt"] > 55)].sum() / w[b & (M["mu_pt"] > 25)].sum())
        print(f"{y:9s} {r:8s} {n25:9d} {n55:8d} {100*n55/max(n25,1):6.1f}%   "
              f"{mk[0]:5.1f}% / {mk[1]:5.1f}%")
