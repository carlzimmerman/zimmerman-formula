# KLP1 -- the kernel linear programme: RESULT

Information only. POST HOC with respect to Gaia DR4 wherever TP6 is used. This lane changes no gate word. kappa = 1/2 and the
share 5.41 are FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Form B stays the adopted form. Nothing here is
adopted, closed or derived. Contract: FROZEN_CRITERIA.md (87e19e3e77); departures D1-D3 in DEPARTURES.md.

**Scope, with every word below: single-kernel QUMOND, no screen, no second field, discretised; AQUAL by spot check only.**

## What changed on the way (read first)

- D1: K2 read per footing (canonical PASS, alt FAIL on one rank pair), so Questions B and C carry words on canonical only.
- D2: solver tolerance made tight, every optimum projected onto exact monotonicity and re-checked. No optimum moved.
- D3 (decisive): the first-generation response coefficients used the engine's own M quadrature (200 nodes). It is accurate for
  smooth kernels (K1) but not for single hat functions at y >> yNe, and the programme combined that quadrature noise to cancel
  Q2. The first-generation readings "A KERNEL IN THE BAND PASSES G1 at t = 0.05" and "Question C reaches the band at t = 0.05"
  were artefacts: their kernels have exact |Q2| = 1.7-2.4 x Park. All coefficients were recomputed by exact band integration
  over |g_N| (Sun's q with the order of integration swapped); calibration was re-run first. Everything below is D3.
  Lesson for the record: the KT7 quadrature is not a safe objective for an optimiser; it is safe for smooth kernels only.

## Calibration (D3 coefficients, before any D3 optimum)

- K1 PASS: superposed |Q2| vs the engine's q_kt7: nu_RAR +0.09 % / +0.08 %; mu_2, mu_3, mu_4, mu_5, mu_exp within 2 % on both
  footings (mu_5 +1.9 % / +1.1 %); mu_10 misses (+4.5 % / +4.1 %). Tool checks: copied q_kt7 reproduces the tabled ARA7 ratios;
  the copied ARA5 pipeline reproduces 16 of 16 tabled gamma_v exactly.
- K2: map gamma_v = 0.99325 + 0.81202 P (canonical), 0.99317 + 0.79206 P (alt). TEST residuals within 0.015 on both
  footings (largest +0.0111, simple alt); rank order kept on canonical, broken on alt (nu_RAR 1.2044 vs simple 1.1956
  engine, mapped 1.2049 vs 1.2068). K2 PASS canonical, FAIL alt (pooled reading: FAIL, then B and C have NO WORD on both).
- K3 (doubled y grid and y_e grid): headline A t = 0.05: 1.1 % canonical PASS, 2.5 % alt FAIL. A t = 0.15: 15 % (optima near
  zero, 0.009 / 0.023 x Park; absolute change 0.0013 / 0.0035 of the line). B: 0.4-1.0 %. C: 0.06-1.5 %. K3 overall FAIL
  (max 15.4 %, at A t = 0.15).

## Where the weights sit (at nu_RAR's y_e)

Sun's quadrupole, |q_j v_j(nu_RAR)|: log10 y 16 / 50 / 84 % = -0.06 / 0.06 / 0.25 canonical (y 0.9-1.8), -0.13 / -0.06 / 0.13
alt. Binary proxy, p_j v_j(nu_RAR): 0.06 / 0.13 / 0.25 canonical (y 1.2-1.8), -0.06 / 0.06 / 0.19 alt. The two weights sit on
the same decade of y, at the external field.

## Question A (galaxies against the Sun): min |Q2| / Park over kernels within t dex of nu_RAR on 0.1 <= y <= 30

| t | canonical | alt | word (both footings, both classes) |
|---|---|---|---|
| 0.02 | 3.250 | 3.656 | NO KERNEL IN THE BAND PASSES G1 |
| **0.05** | **1.684** | **2.141** | **NO KERNEL IN THE BAND PASSES G1** |
| 0.10 | 0.136 | 0.362 | A KERNEL IN THE BAND PASSES G1 |
| 0.15 | 0.009 | 0.023 | A KERNEL IN THE BAND PASSES G1 |

B1 and B2 give the same numbers (the deep limit is not active). t* = 0.0664 dex canonical, 0.0786 dex alt (both classes).
Audit of the t = 0.05 optima (engine conventions, no tuning): exact band |Q2| 1.684 / 2.144 x Park; CW1's l = 2 multipole route
1.684 / 2.144 (independent code, agrees to 0.01 %); ARA2 AQUAL 1.94 / 2.61; the engine's KT7 quadrature reads 0.12 / 0.07 on
these kernels (its failure mode, D3). G3 FAILS by 2e11 at Mars (A does not impose G3; the optimum keeps nu - 1 = 0.13 to
y = 1e4). Second path (independent band integration, shifted nodes, increments, interior point): 1.674 / 2.132, agreement
0.6 % / 0.4 %.

## Question B (the Sun against a boost): max proxy P with G1 and G3, no band

| | canonical B1 | canonical B2 | alt B1 | alt B2 |
|---|---|---|---|---|
| y_e of optimum | 0.0019 (grid edge, nu(y_e) = 1000) | 0.190 (nu(y_e) = 10) | 0.0016 (edge) | 0.157 |
| max P | 642.8 | 5.40 | 627.2 | 5.52 |
| mapped gamma_v | 523 (map far outside its range) | 5.38 | 498 | 5.37 |
| pipeline gamma_v (audit) | 1.154 (spread 0.062) | 1.500 (the pipeline's grid ceiling) | 1.146 (0.054) | 1.500 |
| word | REACHES THE BAND | REACHES THE BAND | NO WORD (K2) | NO WORD (K2) |

The Sun's gates do not bound the boost in either class: a kernel that is flat (nu constant) across the decade where the Sun's
quadrupole weight sits makes no anisotropic phantom there, and it can keep nu large over the binaries' range and fall to 1
before Saturn. In B1 the maximum runs to the lower edge of the y_e grid (it grows without limit as nu(y_e) grows); in B2 the
deep limit caps nu at 10 near y = 0.01 and G1 is active (|Q2| = 1.000 x Park). These kernels are far from the galaxy band;
Question C is the one that matters. Audit: G1 PASSES on the exact band evaluation for all four; G3 PASSES for three (alt B2
fails at Saturn by 2e2 under the engine's a0 1.1312e-10, a knife-edge placed by the programme at the lane's a0 1.13e-10).
AQUAL spot check: 2e4-5e5 x Park (B1), 19 / 6 x Park (B2): the one-field AQUAL reading of these kernels fails G1.
Second path: B1 agrees (0.03 % / 0.04 %), B2 disagrees by 6.1 % / 5.8 % (above the 2 % line).

## Question C (all three): max P with G1, G3 and the band

| t | canonical (word) | alt (NO WORD, K2) |
|---|---|---|
| 0.02 | INFEASIBLE | INFEASIBLE |
| **0.05** | **INFEASIBLE** | **INFEASIBLE** |
| 0.10 | P 0.116, mapped 1.088: BETWEEN TP6 AND THE BAND | P 0.116, mapped 1.085 (below TP6 1.0900) |
| 0.15 | P 0.160, mapped 1.123: BETWEEN TP6 AND THE BAND | P 0.168, mapped 1.126 |

Both classes give the same numbers. Second path at t = 0.05: INFEASIBLE on both footings (agrees).

## SURVIVOR PENDING AUDIT (candidates, not results; tabulated in klp1_survivors.csv, rows in klp1_survivors.json)

Kernels passing G1 and G3 in the programme with mapped gamma_v >= TP6, with their stage-5 rows (engine conventions):

| kernel | exact |Q2|/Park | G3 (audit) | pipeline gamma_v | AQUAL | G6, G10a |
|---|---|---|---|---|---|
| C canonical t = 0.10 (B1 = B2) | 1.000 | PASSES (Saturn 1.0 x bound, knife-edge) | 1.0669 (0.0155): below TP6 1.0725 | not run | NOT RUN |
| C canonical t = 0.15 (B1 = B2) | 0.9995 | PASSES (Saturn 1.0) | 1.0838 (0.0177): between TP6 and the band | not run | NOT RUN |
| C alt t = 0.15 (B1 = B2) | 0.9995 | FAILS (Saturn 1.3e3 at the engine's a0) | 1.0831 | not run | NOT RUN |
| B canonical B1, B canonical B2, B alt B1, B alt B2 | 0.016 / 1.000 / 0.016 / 0.9995 | PASS / PASS / PASS / FAIL | 1.154 / 1.500 / 1.146 / 1.500 | 2e4-5e5 / 19 / 6 x Park | NOT RUN |

On the frozen grid none of these sits inside the headline band (t = 0.05); the nearest band survivor is C canonical at
t = 0.10, whose pipeline gamma_v (1.067) falls below TP6, the map having read 1.088 (a 0.021 miss, outside K2's 0.015).
Every survivor sits on a G1 line and a Saturn knife-edge placed by the optimiser; the CW1 l = 2 route is not a check here
(nu - 1 is non-zero at x = 0.003 r_M for these kernels).

## Lean (stage 4)

Files lean/KLP1_{A,B}_{can,alt}_{B1,B2}.lean and their _TWIN files, compiled as KFP1 shows (lean_run.txt: commands, sha256,
full output). See the RUN LOG section appended below for the compile outcome.
Certified under the stated inputs: for the programme AT THE OPTIMAL y_e (rows of the float programme scaled by powers of two
and rounded at 2^-60 of each row's largest entry; box rows rounded outward), no x satisfying the rows has objective below the
stated bound. Certified bounds vs float optima: A: 1.683699 vs 1.683749 (canonical B1), 2.140732 vs 2.140798 (alt B1); gap
4e-5 to 7e-5 of the Park line. B: P <= 642.83995 vs 642.83948, <= 5.40226 vs 5.39853, <= 627.19287 vs 627.19233,
<= 5.53414 vs 5.52002 (B2 gaps 0.07 % / 0.26 %). Not certified: the response coefficients (rest on K1 and on the D3
cross-checks), the continuum limit (K3), the map (K2), and the other y_e of the scan (only the optimal y_e's programme is
certified; the word of Question A at t = 0.05 also needs the other 39 grid points, which rest on the float runs).

## Twins

- (a) kernel fixed to nu_RAR: INFEASIBLE in Question B on both footings and classes (as required).
- (b) G1 line x 100: B2's optimum rises (5.40 -> 6.31 canonical, 5.52 -> 6.21 alt); B1's does NOT rise (G1 is not active at
  B1's optimum, which is limited by the edge of the y_e grid). Twin (b) FAILS for B1 as posed.
- (c) Lean twins: see the run log section.
- Calibration twins were not run (not required).

## Not done or failed

K3 overall FAIL (A t = 0.15, and alt headline 2.5 %); second path disagrees on B2 (6 %); twin (b) fails for B1; K2 FAILS on
alt; Lean certifies only the optimal y_e programme of each headline; no infeasibility (Farkas) certificate for C at
t = 0.05; AQUAL spot check not run for the C optima at t = 0.10 and 0.15; G6 and G10a NOT RUN (no runnable grader for a new
kernel in the engine).

## RUN LOG: Lean outcome (lean_run.txt)

All 8 certificates compile (exit 0, 86-208 s each, kernel-checked with `decide +kernel`); `#print axioms certified`
shows only propext, Classical.choice, Quot.sound (no sorry, no native evaluation). All 8 planted twins (claiming a bound
1e-3 beyond the float optimum) fail to compile (exit 1; the final step's types do not match), as required. Twin (c) PASSES.
