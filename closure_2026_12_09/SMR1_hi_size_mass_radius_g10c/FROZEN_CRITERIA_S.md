# SMR1 part S FROZEN CRITERIA: the symmetric convention, both samples at R_out = 3 R_HI (2026-12-09)

Carl's GO, relayed from the starting session with his words in chat 2026-12-09: "Yes, run it". Frozen and committed
BEFORE any part-S number. Not blind: the author knows SMR1's route P (HUDs at 3 R_HI, SPARC at 0.923 R_HI: PASSES) and
route L (both at ~0.92 R_HI: FAILS). Information only; the record's G10c word is Carl's decision. kappa = 1/2 and 5.41
FITTED. Footings canonical / alt, never pooled. No network, no fetch. Everything not stated here is as in
`FROZEN_CRITERIA.md` (grid, CIs, alt shift, W3, words, seeds).

## 1. The symmetric convention

- **HUDs:** R_out,i = 3 R_HI,i, with R_HI from Wang+2016 (raw, primary; FRIDA-calibrated /0.869 as the secondary row).
  q_i = q3_i (3 rh_i / R_out,i)^2 (SMR1 route P/S1, unchanged).
- **SPARC (new):** R_out,j = 3 RHI_j, with RHI_j SPARC's own measured radius at 1 Msun pc^-2 (Table 1).
  PRIMARY q: the committed q scaled as a point mass from the grading radius R_S,j (mean of the outer three tabulated
  radii): `q_j(3 RHI) = q_j * (R_S,j / (3 RHI_j))^2`. This is the same construction as the HUD side (committed q at the
  data radius, scaled by the inverse square to the new radius). SECONDARY q: a point mass from the catalogue,
  `M_b = 0.5 L36 + 1.33 MHI` (Msun, catalogue units x 1e9), `q = G M_b / (3 RHI)^2 / (0.015 a0_canonical)`.
- SPARC rows with no RHI (RHI = 0): R_out = 3 R_S / c_S, c_S = 0.923 (SMR1's K6 median), i.e. q scaled by (c_S/3)^2.
  The count of such rows is printed.
- D (both samples) stays the committed residual at its own data radius; only q moves (the G10C_FIRST construction).

## 2. What SPARC must do at 3 R_HI (the symmetric test is meaningful only if this holds)

- **SPARC-side pass:** at least one grid point keeps all three SPARC medians inside their CIs AND the SPARC rms of the
  injected correction <= W3 = 0.0344 dex (the record's G10a-quadrature bar). Count of such points is printed per
  footing ("SPARC-feasible"). If SPARC-feasible = 0, SPARC itself fails at 3 RHI and G10c is FAILS under the symmetric
  convention (the band-pass cannot leave SPARC alone).
- G10c feasibility at a grid point = SPARC-side pass AND 105 median D_pred >= -0.10 (unchanged).

## 3. Monte Carlo (both samples)

- **MC-R:** N = 300 per footing, seed 20261211: every HUD gets log10 R_HI += N(0, 0.06) and every SPARC row gets
  log10 RHI += N(0, 0.06) (the same 0.06 dex applied to both, per row, independent); both sides re-masked, full re-scan;
  a draw passes with >= 1 feasible point. f_R.
- **MC-Q:** MC-R plus each row's committed q error (HUD `sq`, SPARC hypot(0.30, 0.15)), seed 20261212. f_Q.

## 4. Words (per footing; primary = raw HUD radius, SPARC primary q)

PASSES if central feasible >= 1 and f_R >= 0.84; FAILS if central feasible = 0 and f_R <= 0.16; else UNDECIDED.
ROBUST if f_Q >= 0.50, else FRAGILE. Also printed: SPARC-feasible counts, central and per-draw share with
SPARC-feasible >= 1.

## 5. Controls, mutant, Lean

- Controls (must reproduce exactly, else NOT EVALUABLE): SMR1 route P canonical 3,043 / alt 2,934 feasible; route L
  canonical 0 / alt 0; K1 record 3 rh 0 feasible, best 105 -0.566.
- **MUTATE** (`--mutate`): plants the record's radii on both samples inside the symmetric code path (HUD q = q3 at 3 rh,
  SPARC q = committed q at R_S). Required: central feasible 0 on both footings and word FAILS (it is K1 by
  construction); exit 1 when it bites.
- `SMR1_S.lean`: the SPARC scaling arithmetic (q(3 RHI) = q (R_S/(3 RHI))^2; at R_S = c RHI the factor is (c/3)^2,
  so HUD and SPARC q scale by the same factor when both move from c R_HI to 3 R_HI) and the word logic on the printed
  integers; `SMR1_S_MUTATE.lean` claims the opposite word, must fail. 0 sorry, axiom audit.

## 6. Outputs

`smr1s.py`, `smr1s.out`, `numbers_S.json`, `smr1s_MUTATE.out`, `numbers_S_MUTATE.json`, `SMR1_S.lean`,
`SMR1_S_MUTATE.lean`, their `.out`, `RESULT_S.md`.
