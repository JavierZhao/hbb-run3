"""2024 trigger SF from the records with POG AK8 JEC/JER, same definitions as the published numbers.
jec2024_sf.py qcd_mu  -> lowbin_maps.cell   (published: figures_lowbin_v14mc/2024/integrated.csv)
jec2024_sf.py tight   -> lowbin_tight       (published: figures_lowbin_tight/tight_2024_v3.csv)
Second argument 'old' reads the stored-pT records instead (closure on the published tables)."""
import csv, os, sys
which, old = sys.argv[1], len(sys.argv) > 2; sys.argv = sys.argv[:1]
import threshold_report as T
CATS = ["txbb_lt04", "txbb_04to06", "txbb_ge06"]; sfx = "" if old else "_jec"
rows = []
if which == "qcd_mu":
    import lowbin_maps as L
    x = list(T.MUON_INPUTS["qcd_mu"]); x[0] += sfx; x[1] = x[1] if old else "jobs_jec2024_anti_all.txt"; T.MUON_INPUTS["qcd_mu"] = tuple(x)
    R = {"qcd_mu": L.load("2024", "qcd_mu")}
else:
    import lowbin_tight as L
    x = list(T.MUON_INPUTS["ttbar"]); x[0] += sfx; x[1] = x[1] if old else "jobs_jec2024_iso_all.txt"; T.MUON_INPUTS["ttbar"] = tuple(x)
    X = L.load("2024"); R = {"nominal_tt": X, "tight_tt": {k: {**v, "base": v["base"] & v["tight"]} for k, v in X.items()}}
for m, X in R.items():
    for c in CATS:
        for lo, hi in ((350, 400), (400, 450), (350, 450), (450, 1200)):
            y = __import__("lowbin_maps").cell(X, c, lo, hi) if which == "qcd_mu" else T.sf_in(X, c, lo, hi)
            a = __import__("lowbin_maps").flat_alpha(X, c, lo, hi)[1] if which == "qcd_mu" else T.alpha(X, c, lo, hi)
            rows.append(dict(method=m, cat=c, lo=lo, hi=hi, **y, alpha=a))
            print(m, c, lo, hi, " ".join(f"{k}={v:.4g}" for k, v in y.items()), f"alpha={a:.4f}", flush=True)
out = f"figures_jec/sf_2024_{which}{'_oldpt' if old else '_jec'}.csv"
w = csv.DictWriter(open(out, "w", newline=""), fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows); print("->", out)
