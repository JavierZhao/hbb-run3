"""tab:trig_sigeff rows: 2022-2023 from the v14 (GloParT) 450-baseline signal production
(figures_signal_eff_an_v14), 2024 unchanged (figures_signal_eff_v2). Prints rows + min event counts.
Usage: python3 an_sigeff_table.py
"""
import csv, os
HERE = os.path.dirname(os.path.abspath(__file__))
SRC = {"2022": "figures_signal_eff_an_v14", "2022EE": "figures_signal_eff_an_v14", "2023": "figures_signal_eff_an_v14",
       "2023BPix": "figures_signal_eff_an_v14", "2024": "figures_signal_eff_v2"}


def eff(y, s, c):
    p = os.path.join(HERE, f"signal_eff_{y}", SRC[y], y, s, c, "per_trigger_efficiency.csv")
    for row in csv.reader(open(p)):
        if row[:2] == ["summary", "augmented_OR"]:
            return float(row[4]), float(row[5]), float(row[3])


for y in SRC:
    for i, s in enumerate(("ggF", "VBF", "VH")):
        try:
            v = [eff(y, s, c) for c in ("inclusive", "fail", "pass_bb", "pass_cc")]
        except FileNotFoundError as e:
            print(f"% missing {y} {s}: {e.filename}"); continue
        head = f"\\multirow{{3}}{{*}}{{{y}}}" if i == 0 else ""
        cells = " & ".join(f"${100 * e:.2f}\\%$" for e, _, _ in v)
        print(f"        {head:26s}& {s:3s} & {cells} \\\\   % N = {', '.join(f'{n:.0f}' for *_, n in v)}; err% = {', '.join(f'{100*u:.2f}' for _, u, _ in v)}")
    print("        \\hline")
