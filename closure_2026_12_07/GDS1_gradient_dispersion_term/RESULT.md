# GDS1 RESULT: Neon's gradient-of-expansion term on form B's clock is GRADIENT UNSTABLE at P9 (stage 2 FAILS; stages 3 not run)

A TEST lane. Adopts nothing. kappa = 1/2 and 5.41 FITTED. Form B, rule 6 and P9 stay ADOPTED. Footings never pooled;
no number below depends on the footing (a0 does not enter the linear system graded). Cold dark energy is a gravitating
field component, never a particle.

- Order: criteria alone (e6b3a252a2, not blind: the hand guess is stated there); then script, outputs, D1, Lean.
- Run: `PYTHONHASHSEED=0 OMP_NUM_THREADS=1 nice -n 15 python3 gds1_symbolic.py` exit 0, 8 s; `--mutate` exit 1.
- Departure D1 (code defect in S2c's time-derivative test; first run kept as `gds1_symbolic_run1_defect.out`; the
  stage-2 word is the same in both runs).

## Stage 1 (RECORD_CHECK.md; 13 / 13 quotes verbatim at 79a559306e)

- G0 on the record FAILS because rules 5 and 6 are put in by hand (ARA3 G0b; RTS1). The task's "1+1D collapse folds
  or saturates" is **OVERSTATED**: folds and the flux cap are X14's analytic results (CAUSTICS GENERIC; cap
  |K P| < a0), not G0's row.
- "R_Phi^2 multiplier on L_kh": **NOT FOUND** (as FPP1 already found). Form B's clock has no lambda_kh k^2 term.
- "|P| < 4 a0": **OVERSTATED**: the cap is |K P| < a0 (W's pole), not 4 a0.

## Stage 2 (X3's PN system through X14's own `disp`; KA1, KA2, KA3 pass)

The term's PN representative -(D/(2K)) sigma_zzz^2 (D = 2K xi^2 = (c l)^2) has EL contribution (D/K) sigma^(6), i.e.
rho_tau -> rho_tau + D k^4 / K (X14's C1 with one more k^2). The dispersion is a product, not a sum:

    omega^2 = (rho0 + D k^4 / K) (k^2 / chi - K) = (K rho0 + D k^4) [(M_theta - 1) k^2 - M_theta mu_K^2] / [K (k^2 + M_theta mu_K^2)]

| item | word | the line |
|---|---|---|
| S2b dispersion | **DISPERSION FAILS** | Minkowski at mu_K = 0: omega^2 = 0 (no k^2 and no k^4 term: form B has no lambda_kh). At P9: omega^2 = -D mu_K^2 k^4 / (k^2 + mu_K^2) < 0. A positive k^4 branch, D (M_theta - 1) k^4, exists only where the law's field is on (M_theta > 1). Neon's omega^2 = (lambda/2) k^2 + (xi^2/2) k^4 is a different theory's (a khronon with its own k^2 term). |
| S2c ghost | **NO GHOST HOLDS** (PN system) | no time derivative in the term; 1 omega^2 root + 2 tensor = 3 (DOF1's count); added energy +(D/2K) sigma_zzz^2 >= 0. The covariant unitary-gauge count is not done. |
| S2d gradient stability | **GRADIENT UNSTABLE (FATAL)** | Minkowski and FRW-like at P9: Gamma^2 = mu_K^2 (D k^4 + K rho0) / (k^2 + mu_K^2), so Gamma / k -> sqrt(D) mu_K: the growth rate rises without bound in k (Hadamard ill-posed) for every D > 0. Keeping the rate <= H0 even at k = 1/AU needs l <= 3.4 cm. Static MOND background (M_theta > 1): stable at large k, unstable band k < mu_K sqrt(M_theta / (M_theta - 1)), rate 72 H0 already at l = 1 m when M_theta - 1 = 1e-6 (far field). |
| S2e static limit | **LAW EXACT** | the EL term vanishes on the standing clock sigma = -C t + const, so SPARC moves by 0 dex exactly: **SPARC sets no bound on xi**. |

**Stage-2 word: FAILS** (at S2d). The mechanism is P9's own dust stiffness: the k^4 term multiplies (k^2/chi - K),
which is -K mu_K^2 / (k^2 + mu_K^2) wherever the law's field is off, turning X14B's bounded C1 IR band
(rate <= sqrt(B) mu_K) into an unbounded one. At mu_K = 0 (pre-P9) the term is marginal on Minkowski (omega = 0) and
dispersive only inside the law's field.

MUTATE (D -> -D): S2c reads GHOST (negative energy) and S2d's graded backgrounds read stable, so the words change; the
planted quote fails Q (exit 1). Neither sign of D is healthy: D > 0 is gradient-unstable at P9 off the law's field;
D < 0 carries negative energy and is unstable at large k inside it (omega^2 -> D (M_theta - 1) k^4).

## Stage 3 and the fold / saturation words

**NOT RUN** (stop at the first fatal fail, as frozen). FOLD REMOVED / NOT REMOVED: **NOT EVALUATED**. SATURATION
REMAINS / LIFTED: **NOT EVALUATED**; structurally the term cannot touch the cap: it vanishes on static
configurations, and the cap |K P| < a0 sits in W, which the term does not enter.

## Lean

`GDS1.lean` (7 theorems on the printed rational instance D = mu_K = K = 1: omega^2(k=2) < 0, Gamma^2 >= k^2 - 1 at
k = 2, 10, 1000, no k^4 term on Minkowski at mu_K = 0, static term zero): exit 0. `GDS1_MUTATE.lean` (planted
positive omega^2): exit 1.

## Open (not in scope)

PPN alpha_1 / alpha_2 with the term, the GW speed, lensing, strong coupling, the covariant (unitary-gauge) Hamiltonian
and DOF count, l >= 1 modes, any nonlinear evolution. A variant that might evade S2d (a term that switches off where
M_theta = 1, or one at mu_K = 0) would be a different class and would need its own criteria.

kappa = 1/2 FITTED. Adopts nothing.
