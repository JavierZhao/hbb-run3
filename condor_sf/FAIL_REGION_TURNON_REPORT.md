# Fail-region trigger turn-on vs $p_T$, and a TXbbcc lower-bound scan

**H→bb Run 3 trigger SF study — 2026-07-31**
Script: `fail_region_turnon.py` · Figures: `figures_fail_turnon_{2023,2024}/`

---

## 1. Motivation

The trigger scale factors are measured in a muon-orthogonal control region, split by the
AN Sec. 5.1 tagger regions. The **fail** region is defined by an *upper* bound only:

$$\mathrm{TXbbcc} \equiv \frac{X_{bb}+X_{cc}}{X_{bb}+X_{cc}+\mathrm{QCD}} < 0.82$$

Two questions were raised:

1. What does the trigger turn-on actually look like in the fail region as a function of the
   candidate-jet $p_T$?
2. If we impose a *lower* bound on the tagger score as well, do jets in the
   **350–450 GeV** window survive? The concern was that the fail region might be populated
   only by high-$p_T$ jets, which would make it useless for measuring a SF at a lowered
   $p_T$ threshold.

Both bear on the proposal to lower the analysis candidate-jet cut from 450 GeV.

## 2. Inputs and method

Everything is derived offline from the **low-baseline** control production
(`scale_factor_2d.py --baseline-pt-min 300`), which stores per-event $(m_{SD}, p_T,
\mathrm{TXbbcc})$ for the baseline sample, the combined trigger OR, and each individual
leg. The score floor is therefore a post-processing cut — no reprocessing was needed.


Two deliberate choices:

- **Differential, not cumulative.** `pt_threshold_scan.py` reports the efficiency for
  $p_T \ge$ threshold, which smears the turn-on shape. Here the efficiency is computed
  *per $p_T$ bin*, which is the actual turn-on curve.
- **The scan variable is TXbbcc**, the combined score that defines the regions and the
  only per-event score the processor stores. $X_{bb}$ alone is not saved separately
  (see §7).

Data are the muon PDs; MC is $t\bar{t}$. 2024 has ~13× the fail-region statistics of 2023,
so 2024 carries the result and 2023 serves as a consistency check.

---

## 3. Result 1 — the fail region is *low*-$p_T$ dominated

2024 fail region, 37,287 data events above the 300 GeV floor:

| $p_T$ [GeV] | data events | share |
|---|---|---|
| 300–350 | 11,378 | 30.5% |
| 350–400 | 8,043 | 21.6% |
| 400–450 | 5,823 | 15.6% |
| 450–500 | 3,845 | 10.3% |
| 500–600 | 4,400 | 11.8% |
| 600–800 | 2,870 | 7.7% |
| >800 | 928 | 2.5% |

**Two-thirds of the fail region sits below the current 450 GeV cut**, and 37.2% falls in
the 350–450 window specifically. The spectrum simply follows the falling jet $p_T$
distribution. 2023 is the same within its statistics (35.7% / 23.6% / 14.1% in the first
three bins).

The premise of the concern — that the fail region holds only high-$p_T$ jets — is not
borne out.

## 4. Result 2 — a TXbbcc floor does not drain the 350–450 window

Scanning the lower bound (2024 data):

| TXbbcc floor | N fail | N(350–450) | fraction in window |
|---|---|---|---|
| none | 37,287 | 13,866 | 37.2% |
| 0.40 | 36,210 | 13,565 | 37.5% |
| 0.50 | 28,034 | 10,616 | 37.9% |
| 0.60 | 20,016 | 7,620 | 38.1% |
| 0.70 | 11,446 | 4,397 | 38.4% |
| 0.75 | 6,760 | 2,591 | 38.3% |
| 0.80 | 1,884 | 769 | 40.8% |

The window fraction is flat to slightly *rising* — the floor mildly **enriches** the low-$p_T$
population rather than depleting it. The normalised $p_T$ spectra for floors 0, 0.5, 0.7 and
0.8 lie essentially on top of one another (`failpop_*_scorescan.png`, left panel).

2023 reproduces this: 37.7% → 38.0% over the same scan.

**What the floor does cost is statistics**, and steeply: 13,866 → 769 events in the window
between no floor and 0.80. In 2023 the same scan runs 1,083 → 63. The binding constraint
is sample size, not kinematic coverage.

*(Note that a floor of 0.80 leaves only the thin sliver $0.80 \le \mathrm{TXbbcc} < 0.82$,
which is why the statistics collapse there.)*

## 5. Result 3 — the turn-on, and where the plateau really starts

2024 fail region, differential combined-OR efficiency, no score floor:

| $p_T$ bin | N data | eff data | eff MC | SF |
|---|---|---|---|---|
| 300–325 | 6,109 | 0.397 | 0.518 | 0.767 ± 0.013 |
| 325–350 | 5,269 | 0.452 | 0.582 | 0.776 ± 0.013 |
| 350–375 | 4,331 | 0.498 | 0.640 | 0.779 ± 0.013 |
| 375–400 | 3,712 | 0.558 | 0.702 | 0.796 ± 0.012 |
| 400–425 | 3,193 | 0.600 | 0.806 | 0.745 ± 0.011 |
| 425–450 | 2,630 | 0.696 | 0.922 | 0.755 ± 0.010 |
| **450–475** | 2,034 | **0.822** | 0.961 | **0.855 ± 0.009** |
| 475–500 | 1,811 | 0.888 | 0.976 | 0.909 ± 0.008 |
| 500–550 | 2,637 | 0.939 | 0.991 | 0.948 ± 0.005 |
| 550–600 | 1,763 | 0.984 | 0.998 | 0.986 ± 0.003 |
| 600–700 | 2,005 | 0.992 | 0.999 | 0.993 ± 0.002 |
| 700–850 | 1,102 | 0.995 | 1.000 | 0.995 ± 0.002 |

**450 GeV is not on the plateau in the fail region.** Data efficiency in the first bin above
the cut is 0.82, and the plateau (>0.99) is only reached around 550–600 GeV. The
differential SF at 450–475 is **0.855**, well below the cumulative value.

This is worth stating carefully: the quoted 2024 fail-region SF of **0.964 ± 0.002** is the
*cumulative* number for $p_T > 450$, and it is dominated by the high-$p_T$ plateau where
the SF is ~0.99. It is a correct number for the current selection — but it should not be
read as "the SF is 0.96 everywhere above 450."

2023 shows the same shape with much larger errors (SF 0.941 ± 0.026 at 450–475, reaching
~0.98 above 550).

## 6. Result 4 — the SF depends on the tagger score, but only below 450

This came out of the scan and is the finding with real consequences. Splitting the score
scan into two $p_T$ windows (2024):

| TXbbcc floor | SF (350–450) | SF ($p_T$>450) |
|---|---|---|
| none | 0.767 ± 0.006 | 0.948 ± 0.002 |
| 0.40 | 0.773 ± 0.006 | 0.947 ± 0.002 |
| 0.50 | 0.792 ± 0.006 | 0.953 ± 0.003 |
| 0.60 | 0.813 ± 0.007 | 0.954 ± 0.003 |
| 0.70 | 0.836 ± 0.009 | 0.956 ± 0.004 |
| 0.75 | 0.852 ± 0.011 | 0.957 ± 0.005 |
| 0.80 | 0.867 ± 0.020 | 0.960 ± 0.009 |

**Below 450 the SF moves 13% across the scan; above 450 it moves 1.3%** — an order of
magnitude difference, and the low-$p_T$ trend is monotonic and far outside the statistical
errors.

### Why: the leg decomposition

Per-leg data efficiency in the fail region (2024):

| Trigger leg | 350–450 | >550 (plateau) |
|---|---|---|
| **Combined OR** | **0.575** | **0.991** |
| AK8PFJet250_SoftDropMass40_**PNetBB0p06** | 0.442 | 0.657 |
| PFHT340_QuadPFJet70_50_40_40_PNet2BTag | 0.250 | 0.281 |
| AK8PFJet425_SoftDropMass30 | 0.066 | 0.851 |
| PFJet500 | 0.000 | 0.683 |
| PFHT1050 | 0.037 | 0.687 |

In the 350–450 window the OR is carried almost entirely by
`AK8PFJet250_SoftDropMass40_PNetBB0p06` — the only leg with a low $p_T$ threshold, and the
one that **carries an HLT b-tag**. Its efficiency therefore tracks the offline tagger
score, which is exactly the score-dependence seen above. The pure-kinematic legs
(`AK8PFJet425`, `PFJet500`, `PFHT1050`) contribute essentially nothing below 450 and only
take over above ~500, at which point the score sensitivity washes out.

Note also that `PNetBB0p06` plateaus at only ~0.66 in the fail region — by construction
these are jets the offline tagger did *not* like, so the HLT b-tag frequently fails too.

---

## 7. Implications

1. **The fail region is a viable place to measure a SF at 350–450 GeV**, kinematically. It
   holds 13,866 data events there in 2024 with no score floor, and the population is
   robust against a tagger-score floor.

2. **But the SF at 350–450 is not a single number** — it depends on the tagger score at the
   13% level. The 2D $(m_{SD}, p_T)$ factorisation that the current SF map assumes
   **breaks down below 450 GeV**. A fail-region SF measured at 350–450 would not transfer
   cleanly to the pass regions, because the pass regions sit at high score where the
   b-tagged leg behaves differently.

   Above 450 the factorisation holds well (1.3% score dependence), which is consistent with
   the closure tests: the score-projection closure is 1.3% in the 2024 fail region.

3. **This sharpens the threshold recommendation.** The signal study showed trigger
   efficiency on ggF/VBF stays >96% down to 300 GeV, so signal efficiency was never the
   limitation — the limitation is SF measurability. This report identifies the specific
   mechanism: below 450 the OR is carried by a b-tagged leg whose efficiency depends on the
   tagger score, so a factorised SF is not adequate there.

4. **If we do lower the threshold**, the SF below 450 should be parametrised in the tagger
   score as well as $(m_{SD}, p_T)$ — or measured separately per region rather than
   transferred from fail. The 350–450 statistics support this in 2024 (13.9k events, and
   4.4k even at a 0.70 floor); 2023 does not (1.1k / 347).

---

## 8. Caveats

- **The scan variable is TXbbcc, not $X_{bb}$.** The combined score is what defines the
  regions and what is stored per event. An $X_{bb}$-only floor would require a reprocessing
  pass to add the branch. Given the fail region is defined on TXbbcc, the combined score is
  the natural variable, but the distinction should be stated if this goes in the AN.
- **The low-$p_T$ control production is reduced-statistics** (`--quick-test
  --quick-files-per-dataset 150`). Absolute yields here are not the full-sample yields; the
  full 2024 production has ~3× more data above 450. Ratios and shapes are unaffected, but a
  full-statistics rerun is needed before any of these numbers go in the AN.
- **MC is $t\bar{t}$ only.** The QCD μ-enriched denominator has not been cross-checked for
  the score-dependence result. Given ttbar and QCD agree to ~0.5% on the inclusive SF, a
  large discrepancy is unlikely, but it is unverified.
- **2023 is statistics-limited** (2,874 fail-region events total) and is used only as a
  consistency check, not as an independent measurement.
- The 350–450 SF values here are *not* corrected for any residual non-closure and carry
  statistical errors only.
---

# Addendum (2026-08-18) — TXbbcc floor vs pT turn-on, on full statistics

Script: `fail_score_pt_study.py` · Figures: `figures_scorept_2024/`

The original scan above used the 150-file `_ptlow` quick test. The full-statistics `_pt350`
fan-out is now available (**35,273 fail-region data events in 350–450**, ~3× the earlier
sample), so the floor scan is repeated properly and extended in both directions:
turn-on in $p_T$ per score floor, and efficiency vs score per $p_T$ slice.

## A. Turn-on in pT, per TXbbcc floor

`effpt_by_scorefloor_2024_pt350.png`. Raising the floor lifts the whole sub-450 turn-on —
data efficiency at 350–375 goes 0.48 (no floor) → 0.57 (floor 0.70) — while leaving the
plateau above 500 untouched. The SF panel moves with it:

| TXbbcc floor | N(350–450) | kept | SF 350–450 | SF $p_T>450$ |
|---|---|---|---|---|
| none | 35,323 | 100% | 0.7762 ± 0.0037 | 0.9680 ± 0.0011 |
| 0.20 | 34,507 | 98% | 0.7856 ± 0.0037 | 0.9677 ± 0.0012 |
| 0.40 | 34,317 | 97% | 0.7864 ± 0.0037 | 0.9675 ± 0.0012 |
| 0.50 | 26,173 | 74% | 0.7998 ± 0.0041 | 0.9711 ± 0.0013 |
| 0.60 | 18,410 | 52% | 0.8090 ± 0.0046 | 0.9729 ± 0.0014 |
| 0.70 | 10,248 | 29% | 0.8204 ± 0.0059 | 0.9752 ± 0.0017 |
| 0.75 | 6,043 | 17% | 0.8265 ± 0.0075 | 0.9759 ± 0.0022 |

The *integrated* SF barely moves (0.776 → 0.827 across the whole scan) while the sample
shrinks 6×. On its own this looks like a poor trade.

## B. The reverse view — efficiency vs TXbbcc, per pT slice

`effscore_by_pt_2024_pt350.png` and the 2D surface `eff2d_score_pt_2024_pt350.png`.
This is where the effect is unmistakable. Spread of the SF **across score, within a single
$p_T$ slice**:

| $p_T$ slice | SF min | SF max | **spread** |
|---|---|---|---|
| 350–400 | 0.238 | 0.849 | **+0.611** |
| 400–450 | 0.490 | 0.842 | **+0.353** |
| 450–500 | 0.917 | 0.949 | +0.032 |
| 500–600 | 0.979 | 0.988 | +0.009 |
| 600–1000 | 0.973 | 1.000 | +0.027 |

Below 450 the SF varies by 0.35–0.61 across the tagger score at fixed $p_T$; above 450 it
varies by 0.01–0.03. **A factor 20–60.** The $(m_{SD}, p_T)$ factorisation the SF map assumes
is not merely strained below 450 — it is broken, and the broken part is entirely at low score.

## C. What the floor actually buys

The right question is not what the floor does to the *average* SF, but whether it removes the
*dependence*. Residual SF spread across the score bins that survive the floor, in 350–450:

| floor | N kept | score bins left | SF min | SF max | **residual spread** |
|---|---|---|---|---|---|
| none | 35,273 | 7 | 0.364 | 0.837 | +0.473 |
| 0.20 | 34,459 | 6 | 0.623 | 0.837 | +0.214 |
| **0.40** | **34,269** | 5 | 0.758 | 0.837 | **+0.079** |
| 0.50 | 22,274 | 4 | 0.781 | 0.837 | +0.056 |
| 0.60 | 14,376 | 3 | 0.800 | 0.837 | +0.037 |
| 0.70 | 8,549 | 2 | 0.816 | 0.837 | +0.021 |

**A floor of 0.40 cuts the residual score dependence 6× (0.473 → 0.079) while keeping 97%
of the sample.** Everything beyond 0.40 buys little and costs a lot: 0.70 improves the
spread by a further 0.058 but discards three quarters of the events.

The reason is structural rather than accidental. The event preselection already requires at
least one AK8 jet with TXbbcc > 0.4 (`create_baseline_selection_mask_new`, step 2), but the
*candidate* jet is chosen from a separate mask with no score requirement. Candidate jets
below 0.4 are therefore an odd ~3% population in which the candidate is not the preselected
jet, and they carry SF as low as 0.14/0.69 = 0.20. A 0.4 floor simply makes the candidate
selection consistent with the preselection that is already applied.

## D. Recommendation

1. **Apply a TXbbcc $\geq 0.4$ floor to the fail region.** It costs 3% of the sample, leaves
   the SF above 450 unchanged (0.9680 → 0.9675), and makes the sub-450 SF a far better-defined
   quantity. It also removes an existing inconsistency between the event preselection and the
   candidate-jet selection.
2. **Below 450 the SF must be parametrised in the tagger score**, or measured per region
   rather than transferred from fail. A floor alone tames the pathology but a +0.079 residual
   is still 8%, well outside the statistical errors.
3. Above 450 nothing changes: the surface is flat in score to 1–3%, which is why the current
   2D map works.

**Caveats.** 2024 $t\bar{t}$ only; the QCD $\mu$-enriched denominator has not been checked for
this effect. The lowest score bins have few events at high $p_T$, so the 600–1000 spread of
0.027 is statistics, not structure.
