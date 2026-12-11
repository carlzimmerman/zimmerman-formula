# TKS1 verdict: a cold stiffness keyed on the clock's own expansion

2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; not theory closed. Cold dark energy. Footings canonical / alt never pooled.
Criteria `FROZEN_CRITERIA.md` (committed alone), addendum `FROZEN_CRITERIA_A1.md` (committed alone before its script).

## Words

| word | value |
|---|---|
| Lean | **THETA KEY EQUATIONS PROVED** (L1 to L5, 28 declarations, standard axioms, 0 sorryAx, four twins fail as planted) |
| numbers, as frozen and first run | **NOT EVALUABLE** on both footings (KA4 at 1.77e-8 against 1e-8) |
| numbers, addendum A1 | **LAYOUT UNSTABLE, RATE GROWS WITH k (A1)** on both footings |
| lane, addendum A1 | **CLASS CLOSED (smooth theta-keyed stiffness, stiffer at rest) (A1)** |

An A1 word is weaker than a frozen word: the method of one known answer was fixed after the numbers were seen
(section 2 of the addendum lists what was seen). No gate, radius, mass, wavelength, tolerance or word rule was
changed; the gates are read on the main run's rows.

## Why the frozen known answer failed, and what A1 checked

KA4's first implementation compared a dense eigensolver's eigenvalues with the formula relative to each one's own
size. Its worst row is the k = 0 mode, 23.5 per Gyr^2 in a matrix of 2-norm 1.18e9 per Gyr^2, where rounding alone
gives 1.1e-8; the miss is 1.6 eps times the norm. A1: the stencil applied to each grid Fourier mode reproduces the
formula to 8.0e-12 (line 1e-8; the assembled-matrix product, beside, 1.5e-9); the eigensolver's spectrum agrees to
2.9e-14 of the largest value (line 1e-8); a second case frozen before it was run (6e10 Msun, alt, r = 10 kpc, n = 800)
gives 3.2e-11 and 1.4e-14; and the instability gate re-read on an independent full static solve that keeps the cold
mass passes for the three masses on both footings, every e-fold number within a factor 1.00 to 1.20 of the main
run's (line 1.5).

## Findings

1. **Field equations (Lean in 1+1, sympy 34 of 34 with every residual exactly 0, three dimensions by sympy).** With
   the cold term K rho^2 / (2 m(theta_e)), theta_e the clock's expansion: the lock rho = -(m(theta_e)/K) S, the law
   equation S_x = W'(P), Poisson's equation and the clock's equation of motion keep their form. The charge is still
   conserved but gains a flux: N_t + (N v)_x = -d_x d_x [ m'(theta_e) S^2 / (2K) ] (in three dimensions the flux is
   the gradient of the same quantity). It is no longer carried by the clock's flow alone.
2. **Static zones need a flat key (Lean L3).** A static held zone forces m'(0) (S^2)_xx = 0, so a static zone where
   the law is on exists only if m'(0) = 0.
3. **The law's layout is then unstable at short wavelengths.** About a static state with m''(0) = m_2 > 0 (stiffer at
   rest, which is what the key is for) the charge answers the clock's divergence with an effective inertia
   Nbar - l_2 k^2, l_2 = m_2 Sbar^2/(2K), negative above k* = sqrt(Nbar/l_2). On a uniform background that gives
   bounded oscillation; where the law is on (D = W'' - K > 0) it gives growth at sqrt(D (l_2 k^2 - Nbar)), unbounded
   in k (Lean L5; the mode systems follow from the exact linearised equations at leading short-wave order, dropped
   terms listed in `tks1_sympy.out`).
4. **Numbers (minimal family m_0 + m_2 theta_e^2/2, m_0 at CTS1's window, m_2 at its smallest value allowed by the
   forest floor at z 2: 1.568e-9 canonical / 1.571e-9 alt s^2 m^-2).** e-folds per Gyr at 1 kpc wavelength at
   r = 10 / 30 kpc: 915 / 331 (1e9 Msun), 4.20e4 / 1.57e4 (6e10), 1.36e5 / 4.78e4 (2e11) canonical; 929 / 332, 4.20e4 /
   1.61e4, 1.33e5 / 4.86e4 alt; the gate line is 10. k* = 1.2 to 20.6 per Mpc, so every wavelength inside a galaxy is
   above it. The discretised operator on 2 to 60 kpc (6e10 Msun): every mode grows, and the largest rate goes 3.17e5,
   6.73e5, 1.40e6 per Gyr at 400, 800, 1600 points (ratios 2.12, 2.08 canonical; 2.12, 2.07 alt): no finest scale.
   Mutations: m_2 = 0 gives no growth in 36 of 36 rows; m_2 reversed gives oscillation only (but then the key is
   softer at rest and cannot do its job); dropping the flux leaves a nonzero residual.
5. **Beside, not gates.** The key does its job on the mean: mu = 5.55 / 7.38 / 10.03 / 17.02 per Mpc at z 0 / 0.5 /
   1 / 2, the early rows are met, and CTS1's own harness run read-only on this history passes its three growth gates
   (dchi2 0.0022, amplitude shift +0.008 %, T^2(1 h/Mpc, z 0) 0.981). It fails in the held zones only. A key flat to
   second order at rest (theta_e^4) matched to the same floor reaches 10 e-folds per Gyr at 1 kpc once the zone's
   own divergence exceeds 2.5e-3 to 2.7e-3 H0. Modes on the mean oscillate above 26.0 / 25.0 / 47.0 per Mpc at
   z 0 / 0.5 / 2.

## Independent checks by the lead

Lean rebuilt from source (exit 0; twins exit 1; outputs identical to the agent's). `tks1_sympy.py`, `tks1.py`,
`tks1.py --mutate` re-run: outputs identical apart from wall-time strings. The lead's hand derivation in the
criteria survived the agent's sympy check, signs included (a notational point: the "theta_1" of section 1 is the
divergence perturbation). The lead's separate static solver is the one in A1-K2.

## What this says about the one-stiffness problem

The expansion of the clock is the right kind of second variable (it separates the mean from a held galaxy at the
same density, and the mean history passes), but a smooth key that is stiffer at rest removes the state it was meant
to protect: the law's static layout has modes that grow without bound in k. With CTS1 and SHL1 (clock-time key),
OSP1 (any function of the cold density), OSP2 (local-density keys) and DJN1 (the dynamic join), the stiffness keys
graded so far are: density, local density, clock time, expansion.

## Limits

Linear analysis about a static held zone, short waves, stiff limit, Newtonian weak field; no covariant health
analysis, no nonlinear evolution, and the mean's perturbations are not graded beyond the beside rows. The closed
class is: m smooth, m'(0) = 0 (forced), m''(0) > 0. Keys flat to second order at rest and non-smooth keys are outside
it (the flat-key beside row says how little motion such a key tolerates; it is not a gate). The 1+1 equations are
Lean statements; the spherical forms are reductions. The Lean mode theorems are algebra on the given linear
systems; the systems themselves rest on the sympy linearisation. G11a stays FAILS; rule 6 stays an input; the card
is unchanged.

## Departures

The numbers agent's mutate outputs are named `tks1_num_MUTATE.*`: the frozen name collided on this case-insensitive
disk with the Lean twins' `tks1_mutate.out`, which was overwritten once and regenerated by the lead with
`build_tks1.sh` (identical to the copy saved before the overwrite). m_2 is fixed with the radiation-free H; beside
row (i) uses omega_c 0.11958; beside row (iii) uses this lane's H(z). The rest are listed in `NUM_RESULT.md` and
`LEAN_RESULT.md` (smoothness hypotheses on m and m' for L2 and L3; form only otherwise).

## Files

`TKS1.lean`, `mutate/`, `build_tks1.sh`, `tks1_axioms.out`, `tks1_mutate.out`, `LEAN_RESULT.md`; `tks1_sympy.py`,
`tks1_sympy.out`, `tks1.py`, `tks1.out`, `tks1.json`, `tks1_num_MUTATE.out`, `tks1_num_MUTATE.json`, `run_tks1.txt`,
`NUM_RESULT.md`; `tks1_a1.py`, `tks1_a1.out`, `tks1_a1.json`.
