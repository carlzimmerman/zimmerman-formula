# SMR1 part S RESULT: the symmetric convention, HUDs and SPARC both at 3 R_HI (2026-12-09)

**SPARC still passes at 3 R_HI:** with its own measured RHI it keeps all three CIs and the W3 rms bar at 7,403
(canonical) / 7,301 (alt) band-pass settings, and in 300/300 radius-scatter draws on both footings.
**G10c FAILS under the symmetric convention on both footings:** 0 feasible settings, 0/300 draws with the 0.06 dex
scatter on both samples, and 0/300 with all q errors added. The calibrated-HUD row and the point-mass SPARC row fail
the same way.

The SMR1 pass (route P) came from moving only the HUDs to 3 R_HI. Moving SPARC there as well lowers SPARC's q too
(median 4.71 to 0.43), and the 105 and SPARC end up back in the same overlap that fails at the record's radius.

Carl's GO ("Yes, run it") was relayed by the starting session. Criteria were frozen before any number:
`FROZEN_CRITERIA_S.md`, local commit 131091c5c8. Information only: the record's G10c word (FAILS) is Carl's decision,
and this run gives no reason to move it. kappa = 1/2 and 5.41 FITTED. Footings never pooled. No fetch.

## Numbers

| route | footing | HUD q med | SPARC q med | SPARC-feasible | G10c feasible | best 105 median (SPARC words held) | f_R | f_Q | word |
|---|---|---|---|---|---|---|---|---|---|
| **SYM primary** (HUD raw W16, SPARC scaled from R_S) | can | 0.210 | 0.433 | 7,403 | **0** | -0.598 | **0.000** (SPARC ok 300/300) | 0.000 (SPARC ok 278) | **FAILS** |
| | alt | 0.210 | 0.433 | 7,301 | **0** | -0.637 | **0.000** (300/300) | 0.000 (277) | **FAILS** |
| SYM S1 (HUD FRIDA-calibrated) | can | 0.158 | 0.433 | 7,403 | 0 | -0.584 | 0.000 | 0.000 | FAILS |
| | alt | 0.158 | 0.433 | 7,301 | 0 | -0.624 | 0.000 | 0.000 | FAILS |
| SYM PM (SPARC point mass 0.5 L36 + 1.33 MHI) | can | 0.210 | 0.378 | 8,022 | 0 | -0.598 | not run (central only) | | FAILS centrally |
| | alt | 0.210 | 0.378 | 7,986 | 0 | -0.638 | | | FAILS centrally |

The -0.10 line for the 105 median is missed by about 0.5 dex in every symmetric row. The best-loss settings (canonical
primary: 105 -0.042, rms 0.289) satisfy the four medians only by breaking W3: SPARC's rms of 0.29 dex is 8 times the
0.0344 bar.

## Controls, mutant, Lean

- Controls reproduce exactly: SMR1 route P 3,043 / 2,934 feasible; route L 0 / 0; K1 record 3 rh 0 feasible with best
  105 -0.5661.
- Four SPARC rows have no RHI. They were placed at 3 R_S / 0.923, as frozen.
- **MUTATE** (record radii planted on both samples inside the symmetric path): 0 feasible and FAILS on both footings,
  which is K1. The script exits 1, so the mutant bites. As a harness check this is weak, because the expected answer
  is FAILS either way. Its job is to show that the symmetric code path reproduces the record exactly when given the
  record's radii (SPARC-feasible 12,549 / 12,394, best 105 -0.566 / -0.609, identical to K1 and G10C_FIRST's alt row).
- `SMR1_S.lean` compiles (exit 0, 0 sorry; axioms propext / Classical.choice / Quot.sound only). It proves the SPARC
  scaling: at R_S = c RHI, q(3 RHI) = q (c/3)^2. It also proves that the HUD side scales by the same (c/3)^2 law, so
  where both samples sit at the same c, moving both to 3 R_HI leaves their q ratio unchanged. It also checks the word
  logic on the printed integers. `SMR1_S_MUTATE.lean` claims PASSES and fails to compile (exit 1).

## Reading

- Like-for-like at ~0.92 R_HI (route L): FAILS.
- Like-for-like at 3 R_HI (this part): FAILS.
- HUDs at 3 R_HI against SPARC at 0.92 R_HI (route P): PASSES.

The pass is therefore an artefact of grading the two samples at different multiples of their HI radius. It is not
something the HUDs' radius measures. The size-mass radius does not close G10c. What it does settle is that the
"radius-convention artefact" reading of Wave 8 does not hold once the convention is applied to both samples.

Files: `FROZEN_CRITERIA_S.md`, `smr1s.py`, `smr1s.out`, `numbers_S.json`, `smr1s_MUTATE.out`, `numbers_S_MUTATE.json`,
`SMR1_S.lean`, `SMR1_S_MUTATE.lean`, `run_lean_s.sh`, `SMR1_S_lean.out`, `SMR1_S_MUTATE_lean.out` (`*.log` files are
gitignored; `smr1s.out` is the run log).
