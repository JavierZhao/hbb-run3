"""Effect of applying genWeight to the ttbar denominator of the trigger SF.

Uses the nominal reference-trigger study records (ref_trig_study/<year>), which
reproduce the SF selection and store genWeight per event: muon pT > 55, the
reference OR, AN window on the leading jet, region split on the candidate. The SF
(data / ttbar) is computed with unit ttbar weights (as in the production) and
with genWeight, against the same data events.

Usage (coffea apptainer):  python3 ttbar_genweight_effect.py
"""
import importlib, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import scale_factor_2d as sf  # noqa: E402

for y in ["2022", "2022EE", "2023", "2023BPix", "2024"]:
    os.environ.update(RTS_BASE="ref_trig_study", RTS_YEARS=y)
    import analyze_ref_trigger_study as A
    A = importlib.reload(A)
    Y = A.load_year(y)
    D, T = Y["data_all"], Y["ttbar"]
    if D is None or T is None:
        print(y, "missing"); continue
    w = T["weight"]
    print(f"\n{y}: ttbar genWeight  N={len(w)}  negative {np.mean(w < 0):.4f}  "
          f"rel. spread {np.std(np.abs(w)) / np.mean(np.abs(w)):.4f}  unique |w| {len(np.unique(np.round(np.abs(w), 6)))}")
    nn = len(sf.trigger_dict_periods[y])
    Tu = dict(T); Tu["weight"] = np.ones_like(w)
    for r in ("fail", "pass_bb", "pass_cc"):
        def m(c):
            return A.window(c) & A.region_mask(c, r) & (c["mu_pt"] > 55) & A.ref_any(c)
        su = A.sf_of(D, Tu, m(D), m(Tu), A.or_mask(D, nn), A.or_mask(Tu, nn))
        sw = A.sf_of(D, T, m(D), m(T), A.or_mask(D, nn), A.or_mask(T, nn))
        print(f"   {r:8s} SF unweighted {su[0]:.4f}±{su[1]:.4f}   genWeight {sw[0]:.4f}±{sw[1]:.4f}   "
              f"diff {sw[0] - su[0]:+.5f}  ({(sw[0] - su[0]) / su[1]:+.2f} sigma)")
