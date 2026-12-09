# What the record tried in the Gaia DR4 window, and what it settled

Window: the DR4 release day (2026-12-02, `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/`)
through 2026-12-09. Computed by `tools/dr4_window_inventory.py` against committed history:

- **1,862 commits** in the window (at review time; sibling lanes keep landing).
- **352 lane directories** (`closure_2026_12_02` … `closure_2026_12_09`).
- **347 `RESULT` files** scanned; the words below are the files' own frozen words.

This is a review of the record, not a new grade. It changes no gate word, adopts nothing,
and does not pool the footings. kappa = 1/2 and 5.41 are FITTED. Cold dark energy is the
record's gravitating field component, never a particle.

## 1. What DR4 itself delivered (2026-12-02)

| reading | number (canonical / alt) | word |
|---|---|---|
| Wide binaries, registered 7,416 pairs | gamma-hat 1.1375 ± 0.0629 / 1.1575 ± 0.0572; (gamma−1)/sigma +2.19 / +2.75; (anchor−gamma)/sigma +0.38 / +0.60 | **UNDECIDED** |
| Wide binaries, R statistic (CFG816, once) | R 1.1033 ± 0.1590, N_R 435 | **UNDECIDED** |
| Milky Way, LFL1 vs the halo predicted in advance | vector, V20, Vc(R0) | **LEVEL** (G12 passes) |
| Milky Way, MWB1 self-built curve | every row | **NOT DIAGNOSTIC** |
| Stability requirements (reported, no verdict weight) | R_chance < 0.001 rung: **0 of 51 builds pass** | reported beside the label |

The registered result did not decide G2 or G15, and the release-day file says so in the same
sentence as the label. The R_chance rung moving gamma-hat up by +0.07 to +0.11 in every build
was the first warning that part of the "rise" is a population/estimator effect.

## 2. The wide-binary follow-up: the rise is partly real, partly population

The record spent the largest single block of the window here: about seventy `DR4*` lanes plus
the Devine-catalogue block (`DLC1`–`DLC4`) and the mock block (`EBM1`–`EBM4`). The net words:

| lane | question | word (both footings unless stated) |
|---|---|---|
| `DLC1` | Devine's published DR4 Tier 1 pairs through the record's frozen estimator | **HIS ESTIMATOR CARRIES THE DIFFERENCE**: 4,132 pairs, gamma-hat 1.1700 ± 0.0500 / 1.1625 ± 0.0525, 3.4 / 3.1 sigma_fit from Newton, 0.7 / 0.1 sigma from the registered 1.1375 / 1.1575 |
| `DLC2` | his pairs below 2 kAU | **SHORT PAIRS DO NOT MOVE IT**: 10,739 pairs, 1.1050 ± 0.0337 / 1.0900 ± 0.0300 |
| `DLC3` | his low-latitude pairs | **LOW-LATITUDE PAIRS DO NOT MOVE IT**: 5,670 pairs, 1.1450 ± 0.0450 / 1.1200 ± 0.0450; the |b| ≤ 15 subsample alone is 0.9825 ± 0.0775 (N = 1,538), i.e. Newtonian but with no power to decide |
| `DLC4` | his pairs inside 14 kAU | **CANNOT TELL**: 3,668 pairs, 1.1250 ± 0.0775 / 1.0975 ± 0.0687, within 2 sigma_fit of both the planted Newton and planted boost lines |
| `EBM1` | both estimators on one planted mock with unresolved companions | **NOT EVALUABLE (K1)** as frozen; as computed ours recovers both truths (1.0175 / 1.0150 on planted Newton, 1.1625 / 1.1375 on planted boost) |
| `EBM2` | Newtonian mock plus a non-orbital population with a rising tail | **A RISING TAIL ACCOUNTS FOR PART OF IT**; flag S1 SHAPE NOT HIS |
| `EBM3` | co-moving unbound population fitted to the tail, asked to predict the rest | **IT ACCOUNTS FOR PART**: P2 our estimator on Newton + fitted population 1.0475 / 1.0492, share of our excess 0.279 / 0.303; flags TAIL FIT POOR, TAIL SHAPE NOT HIS |
| `EBM4` | EBM2's test with Devine's own tail shape | OURS **TAIL CARRIES PART OF OUR READING**; HIS and PRIMARY **NOT EVALUABLE (K2)** |
| `GUM1` | frozen estimator on Gaia's simulated sky | **NOT EVALUABLE (GATE E1, E2, E4)**: the simulated catalogue gives the two stars one shared sky motion; there is no Newtonian relative proper motion to recover, so no estimator was run |
| `TWV1` | union of 19 DR4 multiple-star tables on the 7,416 pairs | 222 removed, shifting the answer toward Newton; information only |
| `VET1` | DR4 information vetoes | no verdict weight for any theory |

**Net.** DR4's wide binaries did not kill the framework and did not confirm it. Part of the
registered excess is a rising, possibly unbound, pair population (about 28–30 % of the excess
at the fitted shape); part of it survives every cut that keeps power. The Newtonian reading
of Devine's catalogue comes from his estimator or from pairs outside the record's frozen
domain, not from a cleaner set of pairs inside it (`DLC1`). G2 and G15 are unchanged.

## 3. The real DR4-window gain: G2's data side is solved as a template

`TSS1`, `TWR1` and `SGS1` found that a smooth screen of the law's extra field,

    S(T) = 1 / (1 + (T/T*)^n),

with n = 0.7 and T* = 4.22e-26 s^-2 (window 4.22–5.62e-26; n = 1 also works), meets **every G2
data line on both footings at one setting**:

- Gaia DR4's seven wide-binary bins: chi2 8.19 / 9.12 (line 14.067);
- Cassini on both Hees's and Park's stricter line;
- the planets;
- SPARC under its own grader (0.0563 / 0.0558, untouched);
- Arm A's pooled band on 4 and 16 populations (1.1628 / 1.1983);
- the half-point sits at about **15 kAU for a 1.5 Msun pair** — a definite, predictive scale.

Why a screen is needed at all: the bare law overshoots DR4's outer bins (+0.166 / +0.199
against +0.067 ± 0.021). The data themselves ask for one. That is the one positive result of
the DR4 window: the G2 data side is a solved template, with a scale.

## 4. The theory side of G2: every carrier on record hits a wall

The template is not an action. The window tried five families of carrier and closed each:

| carrier | result | lane |
|---|---|---|
| tide key inside C5 (khronon) | **GHOST** (energy unbounded at every screen width); a general no-go for every local F(y, I2, I3) | `GMA1` |
| tide key, static two-Poisson (generalised QUMOND) | no field ghost, but **UNSTABLE IN COLD SHEETS** (KT40's theorem; 0.5 km/s turbulence or more stabilises) | `GQS1`, `GQS1 A1` |
| key on an auxiliary field's value | **HEALTHY, ROWS FAIL**: a budget lemma caps the screen edge at ≈17 AU under the Mars/PPN bound, so it cannot reach kAU | `HSK1` |
| symmetric filter action on the law (SFA1) | **NOT EVALUABLE** as frozen; beside it the Gaussian member meets every line on canonical at ell = 6.49 kAU and has no window on alt | `SFA1` |
| static-exact floor with secant/tangent apart (SEF2) | **A STATIC-EXACT FLOOR EXISTS**: the bare cross term 2u P chi; 660 of 2,300 cells in the joint window | `SEF2` |
| floored filter symbol (F_eta) | floor window exists but **WITHDRAWN** (the frozen planet measure split the phantom wrongly); a simple floor is a poor candidate | `FSY1`, `SFR1` A2–A4 |
| joint potential-kinetic symbol | **NO JOINT WINDOW IN THIS FAMILY** | `JPK1` |
| SFA1's filter lifted into C5 (SFR1) | **no ghost, but UNSTABLE**: the unfiltered negative clock charge divided by a vanishing filter grows as exp(k²ell²/2) | `SFR1` |
| tidal screen's own key-variation (S') term in the action | **the template passes, the carrier fails**: at the Sun the S' quadrupole is 0.772 / 0.857 x Park with the template's sign, total 1.428 / 1.602 x Park; in binaries it pushes outward −0.02, −0.60, −3.3, −9.5 x g_N at 5, 12, 20, 30 kAU | `TWA1`, `RGT1` |

The last row is the decisive one. Two structural facts finish the case. A single screen length
cannot pass G2 and G6: the binary at 20 kAU needs the screen short, Pal 4 at 23 pc = 4,744 kAU
needs it long, and no L satisfies both. The stronger form: Pal 4's interior tide (≤ 7.9e-29 s^-2)
is below the binary's (~4e-26 s^-2), so any screen nonincreasing in the tide that leaves the
binary boosted leaves Pal 4 at least as unscreened and cannot read it Newtonian. Both are
certified in `lean/CLOSURE2026.lean` (`no_single_length_passes_both`,
`no_monotone_tide_screen_passes_both`). G6 is a structural fail for every monotone tidal screen,
not a tuning miss.

Carl's decision 12-08d swapped the tidal screen in for the
L* = 25 pc screen as form B-T. `RGT1` then regraded it: **4 PASSES / 7 FAILS / 2 NOT DECIDED /
4 NOT GRADED** on each footing — worse than form B's 10/5/2, because the carrier's own S' term
kills G1 and G2, the two rows the swap was meant to fix. The template alone passes both; the
carrier does not. So the currently adopted completion is not a closed table: four rows (G4, G5,
G8, G9) carry no word at all, and G1/G2 fail on the carrier.

The static two-Poisson carrier is the only one on record with no field ghost that meets every
G2 data line. Its cost is a falsifiable prediction: quiet, near-thermal, sheet-like molecular
gas near 1e4 cm^-3 should fragment about ten times faster than it falls in (`GQS1`).

## 5. The other lanes: what they settled, in one line each

| lane | word |
|---|---|
| `PSR1` | pulsar line-of-sight accelerations: **HALO PREFERRED** on both footings; every row also reads NEITHER DESCRIBES THE DATA |
| `DPS1` | Donlon et al. 2025's 24 new pulsars: every reading **and Newton** excluded (errors understate the scatter); per Carl's 12-09 decision a kill that also kills Newton does not count, so G16 stays NOT DECIDED |
| `KLG1` | KiDS-Legacy host-free lenses: **FAILS AROUND HOST-FREE LENSES ON THE NEW SHEAR** (+2.4 sigma), FRAGILE; G11a unchanged |
| `EHS1` | one common halo edge: **NO EDGE FITS** on B21 canonical; on HF230 one edge fits all five groups only on alt and exceeds supply |
| `HSB1` | G13a like for like at the measured hydrostatic bias: **CANNOT BE DECIDED WITH DATA IN HAND**; form B's own +4.41 / +4.07 stands |
| `HCR1` | G10c with all justified corrections combined: **STANDS** on both footings (−0.422 still fails) |
| `MSP1` / `MSB1` | a Sun moving at 370 km/s through the khronon frame: planet lines met in part; the filtered phantom's boost is **KEPT IN PART** (92 of 660 cells, the galaxies set the cut) |
| `OHS1` | oracle harness gate: **GATE HOLDS ON THE ORACLE SET** |
| `A0ZB5` | a0 tracking the dark-energy density: **UNPOWERED** — no high-z kinematic sample on record separates flat a0 from a0(z) at 2 sigma |
| `CDR1` | deriving the cold-to-baryon ratio 5.41: **NO ROUTE ON RECORD** among 31 frozen formulas |
| `MAS3` | nested mass motif: **NOT EVALUABLE** (K2); the D1 post-hoc word is NO FASTER MOTIF |
| `JGS1` | one joint grader over all seventeen rows, 1,509,789 members per footing: **NO MEMBER PASSES** on both footings; best tally 10/5/2 (R) and 11/4/2 (N), reached only by form B itself |
| `ALT1` | one switch in one local variable to pass G2 and G6 together: **ALTERNATES IN EVERY VARIABLE** |
| `SWE1` | the no-go's supply leg in the actual external field: **SUPPLY WALL DEPENDS ON THE FIELD**; G0b stays FAILS |
| `EFG1` | external field on G11a: **EFE DOES NOT HELP** (the halo ends where the law's field is 0.09–0.14 a0) |
| `OSK1` | one outer multiplier on the cold share, fitted on KiDS and carried to clusters: **ONE NUMBER CANNOT FIT KIDS** (m-hat 1.454, chi2 131.2/48; the shape is wrong; mass budget exceeded +18–31 %) |
| `CRL1` | form B's own correlated matter added to G11a: **FAILS EVEN AT THE UPPER BOUND** |
| `TAS1` | a gravitating shell at turnaround: **SHELL FITS CLUSTERS ONLY** (post hoc); G11a and G13a stay FAILS |
| `TAS1` / `CSC1` | turnaround shell / cluster-shear generous corner: **NOT EVALUABLE** / under-line only at the generous corner |
| `MGMI1` | mixed modified-gravity/modified-inertia family: **no lensing window beyond pure AQUAL** (the KiDS lensing RAR rejects eta = 0.01) |
| `NLW1` | Deffayet-Woodard nonlocal cell: static + lensing **PASSES**, but **LAW LOST TODAY** (mu_eff = 0 on a shell, the law folds; +0.29 / +0.22 dex at y = 0.1), a0 DRIFTS at z = 0.5–2, and **FAILS CASSINI** (Q2 3.11e-26 / 3.48e-26 vs 9.0e-27) |
| `AFS1` | symbolic regression across the gates: **NO HIT IN THIS GRAMMAR**; a formula cannot be graded on G0, G1, G4, G5, G8, G9 or G14 |
| `KAP1` | kappa from the DR4 Milky Way curve: 1/2 is **INSIDE** the B1 envelope on both footings |

## 6. The gate table today

**Form B as adopted (the historical tally, `FRZ1`): 10 PASSES / 5 FAILS / 2 NOT DECIDED, each
footing.** The five fails are G0 (via G0b), G2, G10 (via G10c), G11 (via G11a), G13 (via G13a).
The two not-decided are G15 and G16 (G16 by Carl's 12-07n).

**Form B-T as adopted 12-08d (`RGT1`): 4 PASSES / 7 FAILS / 2 NOT DECIDED / 4 NOT GRADED.**
The four ungraded rows are G4, G5, G8, G9 (no relativistic action exists for the tidal screen).

**Form B-G (`RGT2`): 6 PASSES / 5 FAILS / 2 NOT DECIDED / 4 NOT GRADED; read with SFR1's lift,
9 PASSES / 5 FAILS / 2 NOT DECIDED / 1 NOT EVALUABLE (G8) — the only completion on record whose
table has a word on every row, and it still does not pass all gates.**

The like-for-like ledger (`LFX1`) is the part that decides what the fails mean:

- **SHARED FAIL with LCDM: G2, G10c, G11a.** LCDM also predicts Newton (1.000) at 20 kAU; LCDM
  also fails the HUD offset (−0.60 to −0.68 dex) and the KiDS outer lensing (over-predicts by
  −0.46 to −0.63 dex, chi2 8954). They do not separate the frameworks — but only G2 is
  theory-actionable. **G11a is closed against the cold sector**: `OSK1`'s one outer multiplier
  fits inadequately (m-hat 1.454, chi2 131.2/48; it overshoots 0.15–0.45 Mpc by 0.05–0.06 dex,
  is still short at 1.3–2.7 Mpc, and exceeds the mass budget by 18–31 %), `CRL1` fails even at
  its upper bound, and `TAS1`'s turnaround shell fits clusters only.
- **FORM B ONLY: three rows graded (G10b, G10d, G13a), two on alt; by decision one (G13a).**
  Every one of them is FRAGILE on LCDM's side: a frozen LCDM variant fails the same line
  (DC14 cores / Duffy c(M); Behroozi's SHMR; a 20 % hydrostatic bias).
- **LCDM ONLY: 0.** No row is a robust LCDM pass where form B fails.

So the five fails are not five independent facts. Three are data/analysis rows (**G10c** needs
resolved HI for the HUDs; **G11a** is closed by `OSK1`/`CRL1`/`TAS1`; **G13a** needs an outer-shear
re-analysis), and two are theory-actionable: **G0b** (rule 6's charge) and **G2** (the screen
carrier). Both sit in the same sector: the clock's cold charge and its screen.

## 7. What the window actually bought

1. **A solved G2 data side with a scale**: n ≈ 0.7, T* ≈ 4.22e-26 s^-2, half-point ≈ 15 kAU.
2. **A mapped carrier wall**: ghost (C5), matter instability (QUMOND), 17 AU reach (value key),
   no action (SFA1), no joint symbol (JPK1), unstable lift (SFR1), and the S' obstruction (RGT1).
3. **A precise, falsifiable cost** of the only ghost-free carrier: cold-sheet fragmentation at
   1e4 cm^-3.
4. **A wide-binary reading that survived every honest cut** at gamma-hat ≈ 1.10–1.17, with the
   population share quantified (≈28–30 % of the excess), and no kill either way.
5. **A gate table under one stated theory**, with a Lean certificate of the tally and a
   like-for-like ledger that shows no robust LCDM-only row.

What it did **not** buy: a completion that passes all seventeen gates. No such object is on
record. The next document states the only route the record leaves open, with its numbers.
