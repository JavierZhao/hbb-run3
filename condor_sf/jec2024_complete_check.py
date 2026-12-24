"""Every new 2024 record file (POG JEC/JER) against the old one with the same name: readable, corrected, same number of input events."""
import sys, os
from concurrent.futures import ProcessPoolExecutor
from coffea import util
def one(a):
    new, old = a
    try:
        def n(f):
            o = util.load(f); return {d: c["_n_input"] for d, c in o.items() if d != "__meta__"}, o["__meta__"].get("jec")
        (x, jec), y = n(new), (n(old)[0] if os.path.exists(old) else None)
    except Exception as e: return new, "UNREADABLE " + repr(e)[:120], 0, 0
    sx = sum(x.values())
    if y is None: return new, "no old file", sx, 0
    sy = sum(y.values()); return new, ("ok" if x == y else f"DIFF {sx} vs {sy}") + ("" if jec else " NOJEC"), sx, sy
T = []
for s, n, o in (("anti", "ref_trig_study_anti_pt300_jec", "ref_trig_study_anti_pt300"), ("iso", "ref_trig_study_pt300_tt_jec", "ref_trig_study_pt300_tt")):
    for l in open(f"jobs_jec2024_{s}_all.txt"):
        k = l.split(",")[4].strip(); f = f"{n}/2024/{k}.coffea"
        if os.path.exists(f): T.append((f, f"{o}/2024/{k}.coffea"))
        else: print("MISSING", f)
with ProcessPoolExecutor(6) as p: R = list(p.map(one, T))
bad = [r for r in R if r[1] != "ok"]
for r in bad: print(*r)
for d in ("ref_trig_study_anti_pt300_jec", "ref_trig_study_pt300_tt_jec"):
    for t in ("data", "mc"):
        q = [r for r in R if r[0].startswith(d + "/") and (("/data_" in r[0]) == (t == "data"))]
        print(d, t, len(q), "files, input events", sum(r[2] for r in q), "old", sum(r[3] for r in q))
print("ALL OK" if not bad else f"{len(bad)} to look at")
