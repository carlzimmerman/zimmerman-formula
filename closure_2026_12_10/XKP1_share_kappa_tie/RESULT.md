# XKP1 RESULT: H INCONSISTENT (on the letter, and against the record's own tied CMB); where it agrees, NUMEROLOGY-LEVEL. Card with the tie: CHANGES (G14)

Criteria b51ce37cc8 (committed alone, before any script, Lean module, run or number); lakefile block 07efbdfd3b.
Carl's decision (2026-12-10): investigate the share-kappa near-miss. Information only: adopts nothing, changes no gate word.
kappa = 1/2 and 5.41 FITTED (5.41 read as a free initial condition, Carl's decision 2026-12-10). Footings never pooled.
Cold dark energy is a gravitating field component, never a particle.

**H: X = Omega_d/Omega_b = (4/3)/kappa^2 = (c H/a0)^2/(2 pi).** At kappa = 1/2, X = 16/3 = 5.3333.

## Verdict, plain

The tie does not survive. It matches Planck's own fitted share (5.364 +- 0.05) to 0.6 sigma, but only on the alt footing
read literally (the formula needs the footing's own expansion rate, otherwise canonical gives 7.79). Nothing in form B's action
can produce it: the share is an initial condition on a flat direction, so no relation X = f(kappa) follows. A number that close
turns up by chance 82 % of the time in its own grammar, and in DeepSeek's grammar the claim has 31 peers inside Planck's
window. The galaxy test does not decide it. The frozen deep-limit estimator reads INCONSISTENT, but it is biased high, and form
B's own nu fit reads CONSISTENT with a 59 % error. The decisive line is the record's own CMB likelihood. With h tied to a0, as form
B ties it, fixing X = 16/3 costs Delta chi2 = +21 (canonical) and +25 (alt): about 5 sigma. In form B's own cosmology the
CMB wants 5.41, not 16/3, so the two fitted constants stay two. (With H0 freed from a0, which is not form B, the CMB
accepts 16/3 at Delta chi2 +2.7.)

**Word: H INCONSISTENT** (frozen rule: step 2's frozen estimator fails under both H0s; and G14 under the tie FAILS on both
footings). Beside it: where H agrees (Planck's LCDM-fitted share; form B's RAR a0), it is **CONSISTENT BUT NUMEROLOGY-LEVEL**.
**H DERIVED: no.**
**Card with the tie: CHANGES:** G14 PASSES -> FAILS on both footings by this lane's line (Delta chi2 > 4); G13a, G11a, every
other word SAME; S15's baryon fraction 100/641 -> 3/19.

## 1. Footing dependence (`xkp1_core.py` S1, sympy exact; Lean `share_from_kappa`, `footing_map`, `crit_reading`, `crit_ne_own`)

The equivalence (4/3)/kappa^2 = (c H/a0)^2/(2 pi) holds only when a0 and H use the same density. So H has two readings.

| reading | footing | kappa against rho_crit | X | vs Planck 5.364 +- 0.05 | vs CSA1 B6P 5.2137 +- 0.058 | word |
|---|---|---|---|---|---|---|
| H-crit (H = H0, literal) | alt | 1/2 | 5.3333 | -0.62 sigma | +2.06 sigma | HOLDS |
| H-crit (H = H0, literal) | canonical | (1/2) sqrt(Omega_L) = 0.414 | 7.7859 | +48.4 sigma | +44.4 sigma | FAILS |
| H-own (H = footing's own rate) | alt | 1/2 | 5.3333 | -0.62 sigma | +2.06 sigma | HOLDS |
| H-own (H = H_L on canonical) | canonical | 1/2 against rho_DE | 5.3333 | -0.62 sigma | +2.06 sigma | HOLDS |

The footings' own a0 through the formula: alt with H0 gives 5.3334; canonical with H0 gives 7.789; canonical with H_L gives 5.3357.
**Read literally, H holds only on alt: H would pick the footing.** It can be made to hold on canonical only by swapping H0 for
H_L = H0 sqrt(Omega_L), which is the canonical footing's definition restated, not new content.

## 2. The independent test: galaxy a0 (`xkp1_core.py` S2, `xkp1_rar.py`)

X_pred = (c H0/a0)^2/(2 pi), with a0 from SPARC and no CMB input. The a0 H needs for Planck's X is 1.128e-10 (Planck H0) or
1.222e-10 (SH0ES H0).

**Frozen estimator** (deep-limit BTFR, a0 = V_f^4/(G M_b), Upsilon 0.5, gas 1.33, Q <= 2, i >= 30, N = 123):
log a0 = -9.7941 +- 0.0209 (stat), intrinsic 0.148 dex, so a0 = 1.607e-10. Systematics: Upsilon 0.4 / 0.6 gives +0.058 / -0.050
dex, gas 1.4 gives -0.009, distance +-5 % gives -0.042 / +0.045, deep half gives +0.001 (D2: the cut could not bite). Total 0.070 dex (16 %).

| H0 | X_pred | error | vs Planck | word |
|---|---|---|---|---|
| Planck 67.4 +- 0.5 | 2.644 | +-0.887 (33.5 %) | -3.06 sigma (stat only -10.4) | INCONSISTENT |
| SH0ES 73.04 +- 1.04 | 3.105 | +-1.044 (33.6 %) | -2.16 sigma | INCONSISTENT |

**Post hoc, beside (D2; no word changes):** the frozen estimator is not deep. Form B's nu sqrt y = 1 + sqrt(y)/2 at small y, so
V_f^4/(G M_b) reads a0 high even at the median y = 0.03 at R_HI. The lower-y half reads 0.12 dex below the higher-y half.

| a0 estimator (post hoc except the first) | a0 | X_pred (Planck H0) | X_pred (SH0ES H0) |
|---|---|---|---|
| deep-limit BTFR (frozen) | 1.607e-10 | 2.644 | 3.105 |
| lower-y half | 1.372e-10 | 3.623 | 4.255 |
| nu-corrected BTFR (form B, point mass at R_HI) | 1.207e-10 | 4.687 | 5.505 |
| form B's nu on the RAR (153 galaxies, 0.124 dex sys) | 1.075e-10 | 5.907 +- 3.462: +0.16 sigma, CONSISTENT | 6.937 +- 4.069: +0.39 sigma, CONSISTENT |

Under H-own on canonical the comparison multiplies X_pred by Omega_L (D5): 1.81 (frozen) and 4.05 (RAR), Planck H0.

**What a sharp test needs:** Planck's X carries 0.93 %, so sigma(a0)/a0 and sigma(H0)/H0 must each reach 0.47 %. SPARC carries
16.8 % (frozen) to 28 % (RAR) in a0, 36-60x too coarse. The estimators also spread by 0.17 dex. Planck's H0 is 0.74 % and SH0ES's
1.42 %, and the H0 tension alone moves X_pred by 17 %. **The galaxy test cannot decide H today.** It reads INCONSISTENT on the
frozen estimator and CONSISTENT on form B's own nu.

## 3. A mechanism (equations frozen before their numbers; Lean `flat_direction`, `no_selection`, `sphere_gravity`, `m5_restates`)

- **M0, the action:** the share's normalisation is an initial condition on the flat direction sigma -> lambda sigma, rho -> lambda^2
  rho (G0B_FIRST A2/A3; G0BH `quantization_insufficient`), while kappa is a coupling of P5-P7. Lean: a property invariant under
  X -> s X that holds at one X0 > 0 holds at every X > 0 (`flat_direction`), so it cannot single out X = f(kappa)
  (`no_selection`). **No relation X kappa^2 = 4/3 follows from form B's action.** It matches Carl's decision (2026-12-10): 5.41 is
  a free initial condition.
- Candidates outside the action (alt / canonical a0, Planck H0):

| candidate | equation | X alt | X canonical | status |
|---|---|---|---|---|
| M1 | sqrt(a0/g_Nb(R_H)), g_Nb = Omega_b c H0/2 | 2.649 (-54 sigma) | 2.409 (-59 sigma) | misses |
| M2 | a0/g_Nb(R_H) | 7.016 (+33 sigma) | 5.806 (+8.8 sigma) | misses |
| M3 | area ratio (c H0/a0)^2 | 33.5 | 48.9 | misses; needs an unnamed 1/(2 pi) |
| M4 | (T_GH/T_U)^2/(2 pi) | 5.333 | 7.789 | is H itself; the 2 pi's of T_GH and T_U cancel, so the 1/(2 pi) is unsupplied |
| M5 | LEAN2's sphere path, (4/3)(c H/g(R_H))^2, g(R_H) = c H/2 | 5.333 | 5.333 | restates kappa = 1/2 (`m5_restates`: 16/3 for every c, H, no charge input) |

**H DERIVED: no.** Nothing ties the charge per baryon to a0's coefficient. The only candidate that lands on 16/3 (M5) contains no
charge at all.

## 4. Look-elsewhere, redone (`xkp1_core.py` S4; `step4_g2_planck_window.out`; K0 reruns)

- **G1, H's own class** X = (p/q) kappa^a pi^b (p, q <= 12, |a| <= 4, |b| <= 3, kappa = 1/2): kappa = 1/2 is rational, so it folds
  into p/q (Lean `rational_fold`). Numerically H is just the rational 16/3 (cheapest form (8/3) kappa^-1, c = 3; D6). Inside
  Planck's 1 sigma: 3 values at c <= 4 (16/3, 6 pi^2/11 = 5.383, 12 pi/7 = 5.386), 5 at c <= 6; 7 inside 2 sigma at c <= 6.
  Chance that a random target (log-uniform 2-15) has a value within H's 0.62 sigma: **p_H = 0.824 at c <= 4**, 0.194 at c <= 2, 0.955 at c <= 6.
- **G2, G0B_HORIZON's frozen grammar re-targeted to Planck's window:** 32 hits at c <= 4 against a null mean of 33.3 (**p = 0.497**);
  1954 at c <= 6 against 1238 (p = 0.011). The claim has 31 peers at its own complexity.
- G0B_HORIZON's p = 0.065 was for a 0.05 % window around 5.41. Against Planck's actual 1 sigma it does not survive.
- A mechanism written before its number was the only route past the null, and step 3 has none.

## 5. The scorecard with one fewer fit

| gate | X used by the grader | with the tie | word (canonical / alt) |
|---|---|---|---|
| **G14** CMB (CSA1 likelihood, X fixed, h tied to a0) | 5.4096 / 5.4112 (fitted) | X = 16/3: Delta chi2 **+21.15** (canonical, T4c) / **+25.24** (alt, T4a); with tau prior +21.65 / +25.78 | **PASSES -> FAILS / FAILS** (this lane's line Delta chi2 <= 4) |
| G14, H-crit canonical (X = (16/3)/Omega_L, self-consistent) | | X = 8.640, H0 70.98: Delta chi2 +41366 (T4cC) | FAILS (canonical) |
| G14, H0 free (not form B's tie; against B6P, X = 5.2137 +- 0.058) | | X = 16/3, H0 68.01: Delta chi2 **+2.74** (T5P), chi2 vs LCDM L6P +2.74 | PASSES by the line (information: only with H0 untied from a0) |
| S15 baryon fraction | 100/641 = 0.15601 | 3/19 = 0.15789 (+1.2 %) | rule value only |
| G13a outer cluster shear (RTG13 / ZN4 chain) | **5.2715** (native background, D10) | 16/3: raw Z +4.408 -> +4.306 (canonical headline); carried SHIFT generous +2.69 -> **+2.59** / +2.65 -> **+2.55**; easiest cell +2.18 -> **+2.08** / +2.15 -> **+2.05** (clean carry, D4) | **FAILS / FAILS, SAME** (line Z <= 2 in both h cells). Secondary WIDEN generous on alt only moves to NOT DECIDED. |
| G11a KiDS outer lensing (FBR1 / RGK1) | X_s = 59.49 / 59.50 (PD1 cap, D9) | at most -0.006 dex against +0.139 / +0.142 dex at 6 sigma | **FAILS / FAILS, SAME** |

Controls on the G14 path: KA re-evaluates CSA1's B5c, B5a and B6P points to 0.0 in chi2 (`xkp1_cmb_ka.out`). The tie fits start
from the X-free best fit. Four independent tied fits (two footings, with and without the tau prior) agree on +21 to +26.
In form B's tied cosmology H0 is fixed (67.40-67.45) and theta* pins omega_m, so X is held to about 0.3 % around 5.41. With H0
freed (T5P, not form B's tie) the CMB moves H0 to 68.0 and accepts 16/3 at Delta chi2 +2.7: the failure is the tie of H0 to a0,
not the CMB peaks alone.

**Card with the tie: CHANGES (G14: FAILS / FAILS by this lane's line). Every other word SAME.** Information only: no gate word
of the record changes.

## 6. Controls

- **K0:** G0B_HORIZON's scripts re-run from a scratch copy (their folder untouched). `g0bh_horizon.py` passes 42/42, with the
  identities Z^2/(2 pi) = 4/3, (2Z)^2/(2 pi) = 16/3, (c H/a0)^2/(2 pi) = (4/3)/kappa^2. `g0bh_lookelsewhere.py` gives p = 0.0650
  at c = 4 (exact). **PASS** (`k0_*.out`).
- **K1 (planted world, X kappa^2 = 4/3 true):** 91/100 within 2 sigma, against a frozen line of 95. **FAILS as frozen** (D3). Post
  hoc on 1000 worlds: 91.5 % coverage, bias +0.008 dex. The planted world uses deep-limit velocities, so K1 cannot see D2's bias.
- **MUTATE (kappa = 1/3, X = 12):** step 1 FAILS on every footing and reading; the planted kappa = 1/3 world reads INCONSISTENT in
  100/100 (`xkp1_core_MUTATE.out`, exit 0 = every flip check holds); G13a moves to Z -6.5 (`xkp1_g13a.out`); G14 X = 12: Delta chi2 +83720 (MUT_c);
  the Lean false twin `(4/3)/(1/3)^2 = 16/3` fails (exit 1, `xkp1_mutate_lean.out`).
- **G13a control:** the native share reproduces RTG13's BASE cells to 1e-6 on both footings and both f* (`xkp1_g13a.out`).
- **Lean:** `lake build XKP1` exit 0 (LEAN_NUM_THREADS=2, peak 3.08 GB), 13 theorems, 13 `#print axioms` lines, all on
  {propext, Classical.choice, Quot.sound}, 0 sorry (`xkp1_build.out`).
- By-hand guesses that missed: S2b (I guessed CONSISTENT on the frozen estimator; it reads INCONSISTENT) and G14 (I did not
  expect the tied CMB to pin X to 0.3 %). Both are reported as they came out. `xkp1_core.py` exits 1 on S2b and K1.

## 7. What this does to the record

- kappa = 1/2 and 5.41 stay two FITTED constants. The tie would cut one only if form B's tied CMB allowed X = 16/3. It does not, by
  Delta chi2 21-26. This quantifies G0B_HORIZON's remark that the two fitted numbers are a 0.71 %-inconsistent pair when tied:
  the CMB resolves 0.71 % in kappa (1.4 % in X) at about 5 sigma.
- Planck's LCDM share (5.364) and the record's H0-free share (5.214) bracket 16/3. That is why the near-miss looked good. It
  is the H0-tied fit, form B's own cosmology, that decides.
- Finding for the record (D10): the G13a cluster grader carries the share 5.2715 from its native background, not 5.41.

## 8. Reproduction

```
cd closure_2026_12_10/XKP1_share_kappa_tie
python3.13 xkp1_core.py               # steps 1-4, K1            exit 1 (S2b by-hand guess, K1 91/100)
MUTATE=1 python3.13 xkp1_core.py      # kappa = 1/3 twin           exit 0 (every flip holds)
python3.13 xkp1_rar.py                # post hoc RAR a0 (D2)
python3.13 xkp1_k1_posthoc.py         # post hoc K1 coverage (D3)
python3 xkp1_cmb_ka.py; python3 xkp1_cmb.py; python3.13 xkp1_g14_summary.py     # G14 (about 40 min)
python3.13 xkp1_g13a.py CTRL_0.034 CTRL_0.0615 TIE_0.034 TIE_0.0615 TIE-GASP_0.034 TIE-GASM_0.034 TIE-GASP_0.0615 TIE-GASM_0.0615 MUT_0.034
python3.13 xkp1_g13a_carry.py; python3.13 xkp1_g13a_clean.py
cd ../../fable_independent_2026/lean_2026 && LEAN_NUM_THREADS=2 lake build XKP1
```

Adopts nothing. Changes no gate word. kappa = 1/2 and 5.41 FITTED. Footings never pooled.
