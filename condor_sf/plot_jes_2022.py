"""Figure for the 2022 trigger turn-on shift (slide 8f).

Left: AK8PFJet425_SoftDropMass40 efficiency vs leading-jet pT in the dijet
tag-and-probe fail region, JetMET data split by period (2022 C-D, 2022E,
2022 F-G) and QCD MC (2022 / 2022EE). Right: median HLT/offline pT of the
leading AK8 and AK4 jet per era, read from figures_txbb_study/online_offline_jet_2022.txt
(online_offline_jet_2022.py).

Usage (coffea apptainer):  python3 plot_jes_2022.py --out <png>
"""
import argparse, gc, re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import scale_factor_2d as sf
import analyze_dijet_tp as A

A.COLS = A.COLS + ["run"]
E = np.arange(380, 701, 10.0)
C = 0.5 * (E[1:] + E[:-1])
F_RUN = 360390  # first run of 2022F


def curve(c, m, i):
    w = c["weight"][m]; x = c["lead_pt"][m]; b = ((c["sig_bits"][m] >> i) & 1) == 1
    n, _ = np.histogram(x, E, weights=w); k, _ = np.histogram(x, E, weights=w * b)
    n2, _ = np.histogram(x, E, weights=w * w)
    with np.errstate(all="ignore"):
        e = k / n; u = np.sqrt(np.clip(e * (1 - e), 1e-6, None) * n2 / n ** 2)
    return e, u


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--out", required=True); a = ap.parse_args()
    curves = []
    for year, periods in (("2022", [("data 2022 C-D", 0, 10 ** 7, "#1f3a93")]),
                          ("2022EE", [("data 2022E", 0, F_RUN - 1, "#e67e22"),
                                      ("data 2022 F-G", F_RUN, 10 ** 7, "#27ae60")])):
        D, Q, _ = A.load(year)
        i = [t.replace("HLT_", "") for t in sf.trigger_dict_periods[year]].index("AK8PFJet425_SoftDropMass40")
        sel = lambda c: c["ref"] & (c["lead_msd"] >= sf.MSD_MIN_AN) & (c["score"] < sf.TXBB_WP)  # noqa: E731
        for lab, r0, r1, col in periods:
            curves.append((lab, col, "o", "-") + curve(D, sel(D) & (D["run"] >= r0) & (D["run"] <= r1), i))
        curves.append((f"QCD MC {year}", "grey" if year == "2022" else "black", "", "--" if year == "2022" else ":")
                      + curve(Q, sel(Q), i))
        del D, Q; gc.collect()

    ratios = {}
    for l in open("figures_txbb_study/online_offline_jet_2022.txt"):
        m = re.match(r"(.+?)\s+AK8 online/offline median ([0-9.]+).*AK4 ([0-9.]+)", l)
        if m:
            ratios[m.group(1).strip()] = (float(m.group(2)), float(m.group(3)))

    matplotlib.rcdefaults()  # scale_factor_2d imports mplhep, whose style inflates fonts
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 4.3), gridspec_kw={"width_ratios": [1.5, 1]})
    for lab, col, mk, ls, e, u in curves:
        if mk:
            ax.errorbar(C, e, yerr=u, color=col, marker=mk, ms=3.5, lw=1.2, ls=ls, label=lab)
        else:
            ax.plot(C, e, color=col, lw=1.6, ls=ls, label=lab)
    ax.axvline(450, color="k", lw=0.8, ls="-."); ax.text(453, 0.05, "AN threshold", fontsize=9)
    ax.set_xlabel(r"leading AK8 jet $p_T$ [GeV] (offline)"); ax.set_ylabel("HLT_AK8PFJet425_SoftDropMass40 efficiency")
    ax.set_title("Dijet tag-and-probe, fail region", fontsize=11); ax.set_ylim(0, 1.05); ax.set_xlim(380, 700)
    ax.grid(alpha=0.3); ax.legend(fontsize=9, loc="lower right")

    eras = ["2022C", "2022D", "2022E", "2022F", "2022G"]
    x = np.arange(len(eras))
    bx.bar(x - 0.18, [ratios[e][0] for e in eras], 0.36, color="#1f3a93", label="AK8 (TrigObj id 6)")
    bx.bar(x + 0.18, [ratios[e][1] for e in eras], 0.36, color="#7fa7d9", label="AK4 (TrigObj id 1)")
    for k, mc in (("MC 2022 QCD", "--"), ("MC 2022EE QCD", ":")):
        if k in ratios:
            bx.axhline(ratios[k][0], color="grey" if "EE" not in k else "black", ls=mc, lw=1.2, label=f"{k} (AK8)")
    bx.set_xticks(x); bx.set_xticklabels(eras); bx.set_ylim(0.85, 1.04)
    bx.set_ylabel(r"median HLT / offline jet $p_T$ (lead jet $>$450)")
    bx.set_title("Online vs offline jet scale per era", fontsize=11); bx.grid(alpha=0.3, axis="y")
    bx.legend(fontsize=8, loc="upper left")
    fig.tight_layout(); fig.savefig(a.out, dpi=170); print("->", a.out)


if __name__ == "__main__":
    main()
