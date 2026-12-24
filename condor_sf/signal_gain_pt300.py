"""Signal gain from lowering the candidate-jet threshold (450 -> 350 / 300).

From study_signal_eff.py outputs made with --baseline-pt-min 300
(signal_eff_<Y>/figures_signal_eff_pt300/<Y>/<S>/sigeff_<Y>_<S>.coffea). Per
sample, region and threshold: triggered signal yield (baseline AND jet OR) above
the threshold, relative to the nominal 450; and the MC trigger efficiency of
the newly admitted slice. Arrays store the leading-jet pT; for signal the
candidate is almost always the leading jet. ggF/VBF are unweighted single
samples; VH carries xsec-normalised weights.

    python3 signal_gain_pt300.py
"""
import numpy as np
from coffea import util

YEARS = ["2022", "2022EE", "2023", "2023BPix", "2024"]
SAMPLES = ["ggF", "VBF", "VH"]
REGIONS = ["fail", "pass_bb", "pass_cc"]

print(f"{'year':9s} {'sample':6s} {'region':8s} {'N(>=350)/N(>=450)':>18s} {'N(>=300)/N(>=450)':>18s} "
      f"{'trig eff 350-450':>17s} {'300-350':>9s}")
for y in YEARS:
    for s in SAMPLES:
        p = f"signal_eff_{y}/figures_signal_eff_pt300/{y}/{s}/sigeff_{y}_{s}.coffea"
        try:
            o = util.load(p)
        except FileNotFoundError:
            print(y, s, "missing"); continue
        for r in REGIONS:
            A = o["arrays"][r]
            def arr(c):
                pt = np.asarray(A[c]["pt"], float)
                w = np.asarray(A[c]["w"], float) if "w" in A[c] else np.ones_like(pt)
                return pt, w
            pb, wb = arr("baseline"); pp, wp = arr("current_OR")
            def ytrig(lo, hi=1e9):
                return wp[(pp >= lo) & (pp < hi)].sum()
            def ybase(lo, hi=1e9):
                return wb[(pb >= lo) & (pb < hi)].sum()
            n450 = ytrig(450)
            g350, g300 = ytrig(350) / n450, ytrig(300) / n450
            e1 = ytrig(350, 450) / ybase(350, 450); e2 = ytrig(300, 350) / ybase(300, 350)
            print(f"{y:9s} {s:6s} {r:8s} {g350:18.3f} {g300:18.3f} {e1:17.3f} {e2:9.3f}")
