# G11R1 RESULT: the three G11a graders reconciled; one light-reading profile tested on G11a and G13a (2026-12-09)

Carl's decision (2026-12-09): keep researching.
Spec: `FROZEN_CRITERIA.md` (committed alone first: origin aece40733d, local 28a9da6bf1). Code `g11r1.py` (origin
4d8635da9d, local 1dcddb170b, committed before its first run). D1 script and DEPARTURES origin 5192fc8a38; RESULT origin
d1c1efb5c7. Correction: the code commit's message names the criteria as local 96019b0b95; that hash is another
lane's commit (the shared index). The criteria commit is 28a9da6bf1. Departures D1-D3 in `DEPARTURES.md`. **Information only: adopts nothing, changes no gate word.**
kappa = 1/2 and 5.41 FITTED. Cold dark energy is a gravitating field component. Footings never pooled. No network.

## Verdict

1. **GRADERS RECONCILED.** All three lanes ran the same model code. They differ in two bookkeeping inputs:
   - **The neighbour counts.** These carry the whole sign flip at 1.3-2.7 Mpc. FBR1's frozen row (which JLS1, EFG1,
     TAS1 and WEB1 reproduce) takes the a1 neighbour excess from SLS1's 40,667 host-free lenses. GLX1, LFX1 and Astra
     use ISO1's recount around the 181,477 isolated lenses the grader actually stacks. Swapping only the counts moves
     G3M from **-0.316 to +0.273** (+0.59 dex) and G1M from +0.142 to +0.185, and takes chi2 from 319.0 to 199.1
     (canonical).
   - **The data vector.** This carries Astra's small numbers. Astra graded ISO1's model on RAW11's own raw K1000 stack
     with GRADE-S: a free level per mass bin and a jackknife covariance, not B21's published profile and covariance.
     That takes chi2 from 199 to 59 and G3M from +0.273 to +0.083.
   - GLX1's 118 (neighbours inside r_ta at full layout) is a third variant. It breaks rule 5 (counted once).
2. **ERRATUM CANDIDATE (for Carl; the word FAILS does not change).** FRZ1's G11a row quotes FBR1's numbers (+0.142 /
   +0.139 at 0.5-1.1 Mpc) and describes 1.3-2.7 Mpc as over-predicted. Those numbers pair the host-free subset's
   neighbour counts with the isolated sample's stack. By the frozen row's own definition (a1 = the measured neighbours
   around the stacked lenses), the row's numbers are ISO1's:
   - CENTRAL chi2 **199.1 / 195.8**;
   - G1M **+0.185 / +0.181**;
   - G3M **+0.273 / +0.272**.

   The model is **low at every radius beyond 0.5 Mpc**. PRX1 already calls ISO1 "the record's correction", but the frozen
   row was never updated.
3. **JOINT PROFILE DOES NOT EXIST**, on both chains, both scalings and both footings. On the corrected chain the sign
   door is open (the model is low at G1M and at G3M), but no non-negative light-reading mass scaled by M_b at
   0.3-3 Mpc closes G11a even alone:
   - **Best chi2:** 98.7 / 95.1 (shells scaled to r_ta) and 113.1 / 109.6 (fixed Mpc), against the line 73.7.
     0.28-0.45 Mpc stays short (data above the model) by 2.4-3.1 sigma.
   - **What it costs on clusters.**
     - Fixed-Mpc shells: the best G11a profile adds **72 M_b** inside 3 Mpc. Carried to clusters by M_b, that profile
       drives G13a's Z_out to **-225 / -210**, about 50 times too much (k = 0.020 to reach Z_out = 0; 0.011 / 0.010 to
       reach the line).
     - r_ta-scaled shells: the best profile adds 562 M_b inside 3 r_ta. These never reach the clusters' outer band, so
       Z_out stays +4.41 / +4.07.
   - **On the frozen (host-free) chain** adding mass only hurts. NNLS returns zero, as JLS1 found.

## 1. The walk (CENTRAL; logA = log10 data / model; canonical, alt in brackets for the endpoints)

One harness for every step: GLX1's joint-grid build of ISO1's KRR1 harness, layout C0 (rule 6, R6cX), a1, c_F 0.013.
Raw data: K1000, D7 (as published). D8 (reweighted) and LEGACY are in `g11r1.out`; they read the same within 0.02 dex.

| step | one change | G100 | G200 | G300 | G1M | G3M | chi2 / dof |
|---|---|---|---|---|---|---|---|
| **W0** = JLS1 / FBR1 frozen row | SLS1 host-free counts, B21 data, KRR1 grade | +0.036 | +0.028 | +0.052 | +0.142 | **-0.316** | **319.0** / 48 (316.9) |
| **W1** = GLX1 D6 / ISO1 / LFX1 | counts -> ISO1's W10 recount | +0.036 | +0.028 | +0.053 | +0.185 | **+0.273** | **199.1** / 48 (195.8) |
| W1b = GLX1 D5 (side) | neighbours inside r_ta at full layout (breaks rule 5) | +0.022 | +0.000 | +0.003 | +0.085 | +0.110 | 118.0 / 48 (119.3) |
| W2 | per-bin levels lambda_b (GRADE-S) on B21 data and covariance | -0.008 | -0.011 | +0.020 | +0.152 | +0.231 | 162.7 / 44 |
| W3 | data mean -> RAW11 raw K1000 stack (B21 covariance kept) | -0.005 | -0.003 | +0.008 | +0.104 | +0.018 | 127.6 / 44 |
| **W4** = Astra `midpoint` | covariance -> RAW11 jackknife + Hartlap | -0.018 | +0.003 | +0.010 | +0.113 | +0.083 | **58.8** / 44 (63.4) |
| **W5** ~ Astra `pairweighted` | pair-weighted bin averages | -0.019 | +0.004 | +0.009 | +0.111 | +0.084 | 57.9 / 44 (Astra 57.0) |

What each step does (canonical; alt the same within 0.02 dex):

| step | what moves |
|---|---|
| W0 -> W1, counts | G3M +0.589, G1M +0.043; the inner groups do not move |
| W1 -> W2, levels | about -0.04 at every group; lambda 1.25, 1.26, 1.01, 1.06 |
| W2 -> W3, raw mean | G1M -0.05, **G3M -0.21** |
| W3 -> W4, jackknife covariance | chi2 halves (raw errors larger); G3M +0.065 |
| W4 -> W5, pair weights | 0.003 dex or less |

- **Order check (W3r):** the raw mean graded without levels reads every group high (+0.09 to +0.20, chi2 227). RAW11's
  own calibration differs from B21's by 0.1-0.15 dex in level (W-A, GRADE-A: +0.07 to +0.21, chi2 92). The levels take
  that out. So "Astra's model is low by only 0.08 at G3M" is a statement about the raw stack's shape after per-bin
  levels, not about B21's published profile.
- **Old counts on the raw stack (information):** W0's counts on GRADE-S read G3M -0.43 / -0.41 (K1000), -0.38 / -0.36
  (LEGACY). This is RAW11's own central number. The counts flip the sign on every data vector.

## 2. Which grader is the record's, and what each lane graded

| lane | what it graded | same as the frozen row? |
|---|---|---|
| FBR1 / FRZ1 row | W0 | **is** the frozen row |
| JLS1, EFG1, TAS1, WEB1 | W0 exactly (chi2 319.0077, rel 0) | yes |
| ISO1, GLX1 D6, LFX1 | W1 | variant in the counts only: the definitions-consistent one |
| GLX1 D5 | W1b | variant breaking rule 5 |
| Astra | W4 / W5 | variant in data mean, covariance, levels and (W5) pair weights, on W1's model |
| RAW11 central | W0's model on the raw stack | variant in the data |

**Physics or bookkeeping.**
- **Form B's prediction (physics):** rule 6's layout, the counted-once fix (rule 5), and the neighbours' layout outside
  r_ta.
- **Bookkeeping:** which lenses' counts feed a1, B21's data vs RAW11's raw stack, B21's covariance vs jackknife, levels,
  and point values vs pair weights.
- **The only bookkeeping choice that contradicts the frozen definition** is W0's counts (from a different lens sample
  than the stack). It moves a group by 0.59 dex, far above the 0.02 line. Hence **ERRATUM CANDIDATE**: FRZ1's G11a row
  should quote ISO1's 199.1 / 195.8, +0.185 / +0.181, +0.273 / +0.272, and drop "over-predicted at 1.3-2.7 Mpc". The
  word stays FAILS. Carl decides.
- **Not errors:**
  - The raw-stack choices are a different measurement, which RAW11 froze as its own grade, not the gate's.
  - The counted-once fix is rule 5.

## 3. The profile test (chain A = W1 headline; chain B = W0 beside)

**Residuals on chain A (logA per mass bin 1-4, canonical; alt within 0.04).** The deficit at 0.5-2.7 Mpc grows with bin
at G3M and falls with bin at G1M. Bin 1's G3M data are negative.

| group | bin 1 | bin 2 | bin 3 | bin 4 |
|---|---|---|---|---|
| G1M | +0.392 | +0.281 | +0.215 | +0.118 |
| G3M | neg | +0.227 | +0.371 | +0.281 |

**The added mass.** Delta M_L = M_b sum a_j s_j(r), with six uniform shells at edges 0.3, 0.5, 0.75, 1.1, 1.6, 2.3,
3.0. It is added to every body the harness builds (lens, neighbours outside r_ta, host). Light reads it.
- Linearity of every unit response: <= 4e-11.

| chain, scaling | best G11a profile, Delta M_L(<r) / M_b at 0.5 / 0.75 / 1.1 / 1.6 / 2.3 / 3 Mpc | regraded G11a (canonical / alt) | G13a Z_out with that profile | k to Z_out = 0 |
|---|---|---|---|---|
| A, L (Mpc) | 14 / 27 / 53 / 62 / 72 / 72 | chi2 113.1 / 109.6, G300 +0.085 (3.1 s) FAILS | -225 / -210 | 0.020 / 0.019 |
| A, T (x r_ta) | 20 / 53 / 73 / 121 / 260 / 562 (edges x r_ta) | chi2 98.7 / 95.1, G300 and G1M fail | +4.41 / +4.07 | 5.6e4 / 730 |
| B, L or T | 0 (adding mass only worsens G3M) | 319.0 / 316.9 | +4.41 / +4.07 | - |

- In Msun, the L profile is 72 x M_b. M_b is 10^10.22 to 10^11.16 over the four bins, so that is 1.2e12 to 1.0e13
  Msun inside 3 Mpc per lens. That is 1.2 times the whole rule-6 share (59.5 M_b of cold) again.
- **G13a's need** is +49.9 % / +48.6 % in the outer shear to reach Z_out = 0, or +27.3 % / +24.7 % to reach the line
  (D2). Under L, clusters get 25.6 / 25.1 times their outer shear instead. Under T, nothing reaches the outer band,
  because cluster r_ta is 5.8 Mpc or more.
- **Joint SLSQP:** no start is feasible (D3). Words, per chain and footing: **DOES NOT** (4 / 4).

**D1 (post hoc, information only).**
- **Seven shells from 0.1 Mpc, shared amplitudes:** chi2 104.4 / 102.6. Still FAILS.
- **Amplitudes free per mass bin:** G11a passes (chi2 57.6 / 56.1, p 0.16 / 0.20). The price:
  - 28 free amplitudes;
  - added mass inside 3 Mpc of 87, 435-924, 4500-5000 and 70 M_b for bins 1-4.

  Bin 3 needs about 70 times bin 4's mass per M_b. So no single profile per M_b, or per r_ta, closes B21's G11a with
  ISO1's counts. Only a fit for each mass bin separately does, and that is not a profile law.

## 4. Controls

| control | result |
|---|---|
| K0 JLS1 / FBR1 (W0) | 319.0076962027 rel 0 / 316.8995892535 rel 5e-14: PASS |
| K0 GLX1 (W1, W1b) | 199.1117588282 / 195.8266541520 rel 0; D5 117.9532 / 119.2686 rel 0: PASS |
| K0 Astra midpoint (K1000 + LEGACY, D7 + D8, both footings) | 8 / 8, chi2 rel <= 5e-15, logA <= 8e-16: PASS |
| K0 Astra pair-weighted | 8 / 8 within the line: max 0.0034 dex, chi2 within 0.86. Not exact (no script shipped); GLX1's weights |
| K0 G13a | Z_out +4.408133798721 / +4.073680705868, \|dZ\| <= 4e-13: PASS |
| K1 planted (G1M +0.1, G3M -0.1) | KRR1 grade on W0 and W1, GRADE-S on raw: recovered within 1e-16: PASS (6 / 6) |
| K1 profile machinery | planted a* (0.5, 1.0) recovered within 2e-15: PASS |
| Linearity | 8 / 8 <= 4e-11 |
| MUTATE (i) counts swap | G3M moves 0.588 / 0.590 dex: BITES |
| MUTATE (ii) G13a responses x 0 | Z_out stays +4.41 / +4.07, reads DOES NOT: BITES |
| MUTATE (iii) removed mass only | G11a fails (chi2 174-190): BITES |
| Lean | `G11R1.lean` exit 0; `G11R1_MUTATE.lean` (one K0 flag flipped) exit 1 |
| Machine | peak RSS 1.84 GB (main) / 1.69 GB (D1); watchdog never paused; no network |

## 5. By-hand guess against the outcome

**Right:**
- Reconciled by the counts and the data vector.
- Counts give the G3M flip (guessed -0.32 -> +0.27; got +0.273).
- Levels worth about 0.03-0.04.
- Pair weights about 0.003.
- ERRATUM CANDIDATE.
- DOES NOT, with clusters overshot under L.

**Wrong:**
- **A non-negative profile does NOT close G11a even alone.** I guessed it could; the shape across mass bins and the
  0.28-0.45 Mpc group stop it.
- **k is 0.02 under L, not 0.05-0.2.**
- **The data-mean step (W3) is -0.21 at G3M,** larger than my 0.07-0.19.
- **The G13a need to Z_out = 0 is +50 %**, not +25 % (+27 % reaches the line).

## 6. What this changes for JLS1's conclusion

- JLS1 concluded that no single extra lensing mass closes G11a, "because the two groups fail in opposite directions".
  That reason holds only on the frozen row's stale counts.
- On the definitions-consistent counts both outer groups are low, so the sign objection is gone. But the conclusion
  survives for a different reason: the deficit's radial shape changes with lens mass. Any profile per M_b that lifts
  1.3-2.7 Mpc enough for bins 3-4 overshoots elsewhere. Carried to clusters, the fixed-Mpc version breaks G13a by a
  factor of about 50.

## 7. Files

- Spec and departures: `FROZEN_CRITERIA.md`, `DEPARTURES.md`.
- Main run: `g11r1.py` -> `g11r1.json` / `g11r1.out`, logs `run_main.txt`, `run_main_err.txt` (time -l).
- D1: `g11r1_info_d1.py` -> `g11r1_info_d1.json` / `.out`, logs `run_info_d1*.txt`.
- Lean: `g11r1_make_lean.py`, `G11R1.lean`, `G11R1_MUTATE.lean`, `*_lean.out`.
- Watchdog: `watchdog.sh`, `watchdog.log`. No raw data is added (RAW11's stage files are read in place, git-ignored).
