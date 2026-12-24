"""Re-split the merged sf_2d outputs from the TXbbcc categories (fail / pass_bb / pass_cc)
into TXbb bins of the same candidate jet, TXbb = Xbb/(Xbb+QCD) (score_bb, stored per event):
    txbb_lt04    TXbb < 0.4
    txbb_04to06  0.4 <= TXbb < 0.6
    txbb_ge06    TXbb >= 0.6
fail + pass_bb + pass_cc is the whole selected sample, so concatenating the three and cutting
on score_bb gives the TXbb bins exactly (every array leaf is per event: x, y, w, score,
score_bb, score_cc and their pass_ counterparts).

Writes sf_2d_<Y>/output/sf_2d_<Y>_Inclusive_<txbb region>_<key>_<kind>.coffea for the keys the
AN uses (an_regen_annom.py), so the AN chain runs unchanged with --region txbb_*.

Usage (coffea container): python3 resplit_txbb.py --year 2024 [--keys k1,k2]
"""
import argparse, os, sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from coffea import util  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = ["fail", "pass_bb", "pass_cc"]
BINS = {"txbb_lt04": (-np.inf, 0.4), "txbb_04to06": (0.4, 0.6), "txbb_ge06": (0.6, np.inf)}
V14_YEARS = ("2022", "2022EE", "2023", "2023BPix")


def keys(year):
    """[(key, kind)] as read by an_regen_annom.py (QCD-mu data/MC, tight ttbar data/MC)."""
    if year in V14_YEARS:
        q, qm, t = "qcd_muenriched_mu55antic_v14", "qcd_muenriched_mu55antic_v14_noPT170", "ttbar_mu55tt_v14"
    else:
        q, qm, t = "qcd_muenriched_mu55antic", "qcd_muenriched_mu55antic_noPT170", "ttbar_mu55tt"
    return [(q, "data"), (q, "per_era"), (qm, "mc"), (t, "data"), (t, "per_era"), (t, "mc")]


def is_leafdict(d):
    return isinstance(d, dict) and any(k in d for k in ("score_bb", "pass_score_bb"))


def concat(nodes):
    """Concatenate per-event leaves of the same node from the three source regions."""
    if is_leafdict(nodes[0]) or any(is_leafdict(n) for n in nodes):
        out = {}
        for k in sorted(set().union(*(n.keys() for n in nodes))):
            parts = []
            for n in nodes:
                if k in n:
                    parts.append(np.asarray(n[k]))
                else:  # a leaf dropped when empty (e.g. w / pass_w): only legal for an empty node
                    ref = n.get("score_bb", n.get("pass_score_bb", []))
                    assert len(ref) == 0, f"leaf {k} missing in a non-empty node"
            out[k] = np.concatenate(parts) if parts else np.zeros(0)
        return out
    if all(isinstance(n, dict) for n in nodes):
        return {k: concat([n[k] for n in nodes if k in n]) for k in nodes[0]}
    return nodes[0]  # non-array metadata: identical across regions


def select(node, lo, hi):
    if is_leafdict(node):
        s = np.asarray(node["score_bb"] if "score_bb" in node else node["pass_score_bb"])
        m = (s >= lo) & (s < hi)
        out = {}
        for k, v in node.items():
            v = np.asarray(v)
            out[k] = v[m] if len(v) == len(s) else v
            assert len(v) == len(s) or len(v) == 0, f"leaf {k}: {len(v)} vs {len(s)}"
        return out
    if isinstance(node, dict):
        return {k: select(v, lo, hi) for k, v in node.items()}
    return node


def nbase(o):
    b = o["Baseline"]["pt_vs_msd"] if "Baseline" in o else None
    return len(b["score_bb"]) if b is not None else sum(len(v["Baseline"]["pt_vs_msd"]["score_bb"]) for v in o.values())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", required=True)
    ap.add_argument("--keys", default=None, help="comma-separated key filter")
    a = ap.parse_args()
    y = a.year
    pre = os.path.join(HERE, f"sf_2d_{y}", "output", f"sf_2d_{y}_Inclusive_")
    for key, kind in keys(y):
        if a.keys and key not in a.keys.split(","):
            continue
        srcs = [util.load(f"{pre}{r}_{key}_{kind}.coffea") for r in SRC]
        n_src = sum(nbase(s) for s in srcs)
        allc = concat(srcs)
        del srcs
        n_out = 0
        for name, (lo, hi) in BINS.items():
            o = select(allc, lo, hi)
            n_out += nbase(o)
            util.save(o, f"{pre}{name}_{key}_{kind}.coffea")
            print(f"[{y}] {key}_{kind} -> {name}: {nbase(o)} baseline events")
        assert n_out == n_src, f"{key}_{kind}: {n_out} != {n_src}"
        sb = allc["Baseline"]["pt_vs_msd"]["score_bb"] if "Baseline" in allc else None
        if sb is not None and len(sb):
            print(f"[{y}] {key}_{kind}: TXbb min/median/max {np.min(sb):.3f}/{np.median(sb):.3f}/{np.max(sb):.3f}, "
                  f"zeros {np.mean(sb == 0):.3%}")
        del allc


if __name__ == "__main__":
    main()
