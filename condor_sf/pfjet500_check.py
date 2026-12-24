"""Why does PFJet500 efficiency fall with mSD and tagger score?

PFJet500 is an AK4 single-jet path. A boosted two-prong AK8 jet shares its pT
between two AK4 jets once the prongs are resolved, so the leading AK4 pT --
what the path actually cuts on -- drops below the AK8 pT. Higher mSD (wider
opening angle at fixed pT) and higher Xbb+Xcc (balanced two-prong) both make
that split more likely. This measures it directly.
"""
import json, sys, numpy as np, awkward as ak, uproot
sys.argv = [sys.argv[0]]
from scale_factor_2d import get_txbb_txcc_score

d = json.load(open("infiles/2024/2024_QCD_MuEnriched.json"))
files = d["QCD_MuEnriched_PT_600to800"][1:9] + d["QCD_MuEnriched_PT_1000"][1:5]
recs = []
for f in files:
    try:
        ev = uproot.open(f, timeout=180)["Events"]
        br = [b for b in ev.keys() if b.startswith("FatJet_") and ("globalParT3" in b or b in (
              "FatJet_pt","FatJet_eta","FatJet_phi","FatJet_msoftdrop"))]
        a = ev.arrays(br + ["Jet_pt","Jet_eta","HLT_PFJet500"], entry_stop=150000)
    except Exception as ex:
        print("skip", f[-45:], type(ex).__name__); continue
    fj = ak.zip({k[len("FatJet_"):]: a[k] for k in br}, with_name=None)
    lead = fj[:, :1]
    ok = ak.num(lead) > 0
    a, lead = a[ok], ak.firsts(lead[ok])
    sc = ak.to_numpy(get_txbb_txcc_score(lead))
    j4 = a["Jet_pt"][abs(a["Jet_eta"]) < 2.5]
    j4lead = ak.to_numpy(ak.fill_none(ak.max(j4, axis=1), 0))
    recs.append(np.stack([ak.to_numpy(lead.pt), ak.to_numpy(lead.msoftdrop), sc,
                          j4lead, ak.to_numpy(a["HLT_PFJet500"]).astype(float)], 1))
X = np.concatenate(recs)
pt, msd, sc, j4, fired = X.T
base = (pt > 550) & (pt < 700) & (msd > 40)          # fixed AK8 pT slice
print(f"events in AK8 pT 550-700, mSD>40: {base.sum()}")
print("\n-- vs mSD --\n  mSD bin     PFJet500 eff   median(AK4lead/AK8)   frac AK4lead<500")
for lo, hi in [(40,70),(70,100),(100,130),(130,170),(170,300)]:
    m = base & (msd >= lo) & (msd < hi)
    if m.sum() < 30: continue
    print(f"  {lo:3d}-{hi:<3d}     {fired[m].mean():.3f}         {np.median(j4[m]/pt[m]):.3f}"
          f"               {(j4[m]<500).mean():.3f}   (n={m.sum()})")
print("\n-- vs Xbb+Xcc --\n  score bin   PFJet500 eff   median(AK4lead/AK8)   frac AK4lead<500")
for lo, hi in [(0,.2),(.2,.4),(.4,.6),(.6,.8),(.8,1.01)]:
    m = base & (sc >= lo) & (sc < hi)
    if m.sum() < 30: continue
    print(f"  {lo:.1f}-{min(hi,1):.1f}     {fired[m].mean():.3f}         {np.median(j4[m]/pt[m]):.3f}"
          f"               {(j4[m]<500).mean():.3f}   (n={m.sum()})")
m = base
print(f"\nPFJet500 eff | AK4lead>=520: {fired[m & (j4>=520)].mean():.3f}   "
      f"| AK4lead<480: {fired[m & (j4<480)].mean():.3f}")
