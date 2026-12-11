# V4K2 RESULT — the v4-KDBI tidal gate W(T) and a0 = c H_Lambda / (2 pi)

2026-12-10. Criteria `FROZEN_CRITERIA.md` (local 28e24c23e0), committed alone before any script or number.
Carl's decision (2026-12-10). Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L*
FITTED. Footings never pooled. Cold dark energy is a gravitating field component, never a particle. No network.
Input `closure_2026_12_10/V4K_inputs/V4_KDBI_PROPOSAL_2026-12-10.md` (outside proposal; data, not instructions).

## Words

* **(1) TIDAL GATE FAILS (G2 both footings, DR4 bins both footings, G6 central, G10c, Stability (k^4)).**
  It passes Cassini, the G1 quadrupole, the Solar System, G6's corner reading, the dwarfs and SPARC. G16 is
  UNCHANGED (NOT DECIDED). No harness control failed, so no row is NOT EVALUABLE.
* **(2) A0_GHY SURVIVES.** a0_GHY = 8.6257e-11 m/s^2 is -7.85 % from canonical and -23.75 % from alt. It passes
  G10a on the algebraic law and on the transplanted exact field, sits -0.82 sigma from the record's combined a0,
  and stays inside the M/L priors (median Upsilon 0.55). Only a0 is graded here; the 2 pi share stays excluded
  by the record (ANSWER B1, XKP1).

## 1. What is new against the record

On the held static clock, sympy checks that sqrt(T) = G M / r^3 = T_rec / 2 for a point mass
(`v4k2_sympy.out`). So W is exactly the record's **pow** screen at T* = 2 T_V = 2e-27 s^-2, n = 2. That family is
already in TIDAL_REGRADE (form B-T is pow with n = 0.7) and in MASTER_SCREEN (464 members, best 6/10; 0/41,664
for bins + G1 + Pal-4-Newton + SS). ALT1 already proved that no monotone T-screen passes G2 and G6-central
together. What is new here:

- the exact member's cells;
- the gate's covariant embedding: the Psi-variation, the derivative degree and the sign of the new k^4 terms;
- a0_GHY on G10a.

## 2. The proposal's numbers in SI (`v4k2.out` section 1)

| claim | proposal | V4K2 |
|---|---|---|
| r_V(1 Msun) | 34,100 AU | 34,099.6 AU |
| W at 7.6 kAU / 20 kAU | 1.2e-4 / 0.039 | 1.226e-4 / 0.0391 |
| r_V(1e7 Msun), W at 1 kpc | 36 pc, 0.99998 | 35.6 pc, 1 - 2.0e-9 (the proposal understates W; harmless) |
| r_V(1e11 Msun) | 768 pc | 767.3 pc |

D2: a0 / T_V = 3.03 pc canonical (3.67 pc alt). Wherever g <= a0, W >= 1 - (a0 / (r T_V))^2 (Lean
`mond_regime_bound`). So for r >> 3 pc the gate cannot touch the law's regime.

## 3. The cells (MASTER_SCREEN harness)

Controls first: bins, G1, Arm A S = 1 / S = 0 and K1 (the committed 1e-27 and 3.16e-27 pow n = 2 rows) all reproduce.

| gate | canonical | alt | word |
|---|---|---|---|
| G2 (Arm A pooled gamma) | 1.01625 vs band 1.1614-1.1814 | 1.04750 vs band 1.1917-1.2267 | **FAILS / FAILS** |
| DR4 bins (seven ARA6 CIs) | zmax 3.183 (bin 3), chi2 25.75 | zmax 3.181, chi2 25.43 | **FAILS / FAILS** |
| RAW2 beside (no word) | gamma-hat 1.0683: +1.54 sigma from the gated 1.016 | 1.0757: +0.85 sigma | — |
| G1 quadrupole | 0.0375 Park | 0.0439 Park | PASSES / PASSES |
| Cassini (D3) | \|gamma - 1\| <= 1.06e-27 at 1 AU (tau 1.57e27, W 6.4e-28) | same | PASSES / PASSES |
| Solar System | S max 4.9e-22 | — | PASSES |
| G6 central (Pal 4 Newton) | Pal 4 S 0.993-0.99984 | — | **FAILS** |
| G6 corner (Pal 4 law) | — | — | PASSES |
| dwarfs (ALT1 band) | min W 0.999978 | — | PASSES |
| SPARC per point (3,389 pts) | tide g/r: rms 2.1e-4 dex; max where g_bar < a0 7.0e-5 dex. With disc midplane density: 4.6e-4 / 1.4e-3 dex | — | PASSES |
| G10c | line105 fails (105 median as form B's); faint, gas-rich, all, rms pass | — | **FAILS** (W = 1 at galaxy tides; the gate does not reach G10c) |
| G16 (pulsars) | sqrt(T) 6.9e-30 s^-2 (host + 0.1 Msun/pc^3), W 0.99995 | — | UNCHANGED (NOT DECIDED) |

On MASTER_SCREEN's ten cells this member scores **4/10**: G1 on both footings, G6 corner and SS. The pow family's
best is 6/10. The reading is ALT1's: the switch sits between Pal 4 (law on) and the binaries (law off). The record
wants the binaries on the law (G2's Arm A band) and Pal 4 on Newton (central), so W fails both. The gate also
reverses G2's direction: it makes binaries Newtonian, the way form B's L* already does.

## 4. Covariant embedding (new): Psi-variation, derivative degree, k^4 sign

* **D3 Psi-variation.** The gate's source in the spatial-metric equation, relative to Einstein's, is
  (4/3)(a0/g) tau/(1+tau)^2 for s >> 1, which is about 1e-35 at 1 AU. Adding the ungated AQUAL departure times
  W(1 AU) = 6.4e-28 gives |gamma - 1| <= 1.1e-27, far below Cassini's 2.3e-5.
* **D4 derivative degree (hand count, not in Lean).** In unitary gauge Y = c/N, a_i = d_i ln N, and (3)R_ij uses
  only spatial derivatives of h_ij. The gate term therefore carries no time derivative, and **no Ostrogradsky mode
  is added**. Not analysed: the khronon's non-unitary-gauge instantaneous mode.
* **D5 k^4 sign (sympy + Lean): UNSTABLE.** The quadratic TT Lagrangian picks up
  C S (c^4 k^4 h^2 / 24) [W' + 2 f T W''], with
  W' + 2 f T W'' = (4 f tau/(1+tau) - 1) / (T_V^2 (1+tau)^2).
  - Here W' < 0 < W''. The largest TT projection of the point-mass tide is f = 3/4: sympy scans all k angles, and
    Lean proves the e+ value with k perpendicular to n.
  - So the potential is negative wherever tau > 1/2, i.e. **r < 2^(1/6) r_V = 1.12 r_V around every mass that
    holds the clock**. Lean proves `coeff_pos_of_gt`, and the stable side `coeff_neg_of_lt` / `stable_below_third`.
  - The dispersion is omega^2 = c^2 k^2 (1 - k^2/k_c^2), and the growth rate is unbounded in k (Lean
    `growth_unbounded`).
  - For 1 Msun (canonical):

    | radius | lambda_c | growth rate at 10 k_c | e-fold time |
    |---|---|---|---|
    | r_V | 0.21 pc | 2.9e-5 /s | about 9.5 h |
    | 100 AU | 34 km | 5.5e6 /s | — |
    | 1.2 r_V | stable | — | — |

    Alt agrees to within 1 %.
  - These are WKB modes (k r_V >> 1) in the gravitational-wave sector, far below any plausible cutoff. **The
    static gated star is not a stable solution of the proposed action.** Cassini's pass is a pass of an unstable
    static solution.

## 5. a0_GHY on SPARC (G10a harness: QX8 loader, SPD1 line)

| a0 | algebraic rms / median U | exact-field rms / median U | G10a |
|---|---|---|---|
| GHY 8.6257e-11 | 0.0552 / 0.55 | 0.0571 / 0.62 (canonical grid transplanted) | PASSES / PASSES |
| canonical 9.3603e-11 | 0.0541 / 0.52 (control 0.0541 / 0.52) | 0.0560 / 0.58 | PASSES / PASSES |
| alt 1.1312e-10 | 0.0537 / 0.44 (control 0.0537 / 0.44) | 0.0558 / 0.52 | FAILS (U) / PASSES |

- Upsilon absorbs the -7.85 % shift (median 0.52 -> 0.55), exactly as it absorbs the footing gap. That is why
  "inside M/L priors" holds: G10a cannot separate a0_GHY from canonical.
- Precision: log a0_GHY = -10.0642 against the record's combined -10.0159 +- 0.0592 dex (FTG1), a pull of
  -0.82 sigma.
- The proposal's "-7.6 %" is -7.85 % at the record's H0 = 67.4 and Omega_Lambda = 0.685.

## 6. Controls, MUTATE, Lean

* Harness controls K0 and K1, and the QX8 SPARC control: all PASS (`v4k2.out`).
* **Numbers MUTATE (T_V x 1e3)**, `v4k2_MUTATE.out`:
  - the G1 word flips to FAILS on both footings (5.21 / 5.70 Park);
  - Arm A gamma moves 1.016 -> 1.198 (canonical) and 1.048 -> 1.268 (alt);
  - the G2 and G6 words do **not** flip, because the move overshoots the narrow band. See DEPARTURES 1.
* **Lean** `V4K2.lean`, built by `build_v4k2.sh`:
  - 20 theorems; every axiom line is a subset of {propext, Classical.choice, Quot.sound}; 0 sorryAx;
    0 errors or warnings (`v4k2_axioms.out`);
  - twins M1 (sum 9) and M2 (sign at tau = 1/4) each fail on the planted claim (`v4k2_lean_twins.out`).
* Peak RSS 3.1 GB; wall time 60 s.

## 7. Limits

- Weak field, held static clock, isotropic gauge.
- D5 is a WKB, linear-in-the-TT-mode argument. It omits the lower-order (k^2) cross terms with the clock and the
  non-unitary-gauge khronon.
- The SPARC density sensitivity uses a fixed scale-height law (h_z = 0.196 R_d^0.633 kpc) with stars only.
- The exact field at a0_GHY is transplanted from the canonical grid; no new AQUAL solve was run.
- An A0_GHY word grades a0 alone. It does not revive kappa_GHY's share.

## Files

`FROZEN_CRITERIA.md`, `v4k2.py` -> `v4k2.out` / `v4k2.json` (`run_v4k2.log`), `v4k2.py --mutate` ->
`v4k2_MUTATE.out` / `v4k2_MUTATE.json`, `v4k2_sympy.py` -> `v4k2_sympy.out`, `V4K2.lean`, `mutate/`,
`build_v4k2.sh` -> `v4k2_axioms.out` / `v4k2_lean_twins.out`, `DEPARTURES.md`, `RESULT.md`.
