# BHS1 addendum A3 RESULT — the static spherical vacuum with gamma_L F(Pi) kept

Criteria `FROZEN_CRITERIA_A3.md` (committed alone first). Departures: `DEPARTURES.md` (D30-D33). Carl's decision
(2026-12-10). Information only: adopts nothing, changes no gate word, edits no DRV1 or SKY1 file (S18 patch
`BHS1_A3_S18_PATCH.md`). kappa = 1/2, 5.41 and L* stay POSTULATE-FITTED. Both footings (no number here depends on a0).
Cold dark energy is a gravitating field component.

## Verdict in plain words

**STEALTH SURVIVES, for every gamma_L >= 0 (every L*), raw and blend.** Schwarzschild-de Sitter on the
Painleve-Gullstrand clock (Q = 1, A = 0, P = 0, charge 0) is an exact solution of the full action (A).
- P = 0 makes Pi = D.P = 0, and F(0) = F'(0) = 0, so the stiffness term contributes nothing.
- With F left generic, the only residual is -gamma_L F(0) r^2 in the two metric equations. That is a shift of Lambda,
  and it is 0 for both of the record's F forms.
- A linear term F'(0) != 0 drops out too.

So the photon sphere, the shadow (**EHT CONSISTENT**) and the health word (**HEALTHY**, c_0 = 0) all survive.

**A1's NO JOINED SOLUTION STANDS with gamma_L > 0.** The argument changes (P is no longer algebraic in the clock's
acceleration), but the conclusion does not.
- A regular falling core carries no charge, so P = 0 and F'(Pi) = 0 there.
- F'(Pi) must be continuous at the interface.
- On the held side, the P equation at P <= 0 then forces gamma_L (F')' = W'(Y) - Y - g_N < 0. F' >= 0 forbids that.

**A2's weak-class shells are REMOVED for gamma_L > 0.** An upward jump of r^2 P puts +delta into Pi, and its F action
grows as 1/width (1249.9 at width 1e-4). So the free-radius family A2 found exists only at gamma_L = 0. The screen with
gamma_L > 0 is not a join at all: it is the held clock everywhere, stiffened inside about L* (QX17C, LSB1, SKY1).
L* stays an independent coupling, so its value stays FITTED.

## Words

| item | word |
|---|---|
| S stealth | **STEALTH SURVIVES** (every gamma_L >= 0; raw Pi_+^2/2 and the adopted Pi^6 blend; any F with F(0) = 0) |
| E photon sphere / shadow | unchanged (metric unchanged): **EHT CONSISTENT** (BHS1's bounds, PROVISIONAL) |
| H health | **HEALTHY** (same qualifiers: c_0 = 0 marginal, strong-field perturbations OPEN) |
| J1 A1's join | **NO JOIN STANDS** |
| J2 A2's shells | **SHELLS REMOVED** (gamma_L > 0) |
| J2 Lambda branch | **PERSISTS** in structure; numbers **NOT RECOMPUTED** |
| J2 moving body | **UNCHANGED** |
| S18 | **OPEN REASON UNCHANGED** (still a sympy step with no named postulate); scope now includes gamma_L |

## Items

| item | result | grade |
|---|---|---|
| reduced EL with P as a field | BHS1's ansatz plus p(r) along the unit radial e orthogonal to n. Pi = (r^2 e^{A+B} p e^r)'/(r^2 e^{A+B}) - p sigma, generic F. EL in A, B, H, p (`bhs1_a3.out`) | **DERIVED** |
| stealth, generic F, both Painleve signs | EL_A = EL_B = -gamma_L F(0) r^2, EL_H = EL_p = 0; with F(0) = 0 all four are 0, with F'(0) free too | **DERIVED** |
| Lambda shift | -Lambda/(2K) - gamma_L F(0) = -(Lambda + 2 K gamma_L F(0))/(2K) (Lean `lambda_shift`); linear F only rescales P.A (`linear_rescale`) | **PROVED** |
| F'(0) = 0 | blend A6 q^6 (`blend_deriv_zero`); raw max(Pi,0)^2/2 (`raw_deriv_zero`, via \|F\| <= Pi^2/2) | **PROVED** |
| visibility | at p = eps/(1+r)^3, F = Pi^2/2, r = 5, d EL/d gamma_L is nonzero in all four equations and linear in eps (EL_p: 6.17e-6, 6.17e-7 at eps = 1e-3, 1e-4). For the blend's q^6 branch the scaling is eps^5. The test sees the term | **NUMERICAL** |
| covariant re-check | Pi = h^{mn} nabla_m P_n in Painleve coordinates (Christoffels, 40 digits) minus the reduced (r^2 p)'/r^2: max \|diff\| = 0.0 over 3 test fields x 3 radii; Q = 1 | **NUMERICAL** |
| health | about P = 0: delta Pi = D.delta P to first order, independent of delta tau. So the clock's quadratic action is unchanged and c_0 = 0 stays. Blend: F''(0) = 0, no new quadratic term. Raw: a one-sided term gamma_L (delta Pi)_+^2/2 >= 0, no ghost. SKY1 M1(i): the fallen-clock dispersion with the f2 gamma_L term still gives omega = 0 (double) | **DERIVED / CITED** |
| J1 weak-field equations | sympy, 3 random trials, residual 0: P equation W'(P) = (1 + gamma_L F') E' + gamma_L (F')'; Phi equation (r^2 Phi'/K)' = r^2 rho + (r^2 (1 + gamma_L F') P)'; clock (r^2 w rho_ph)' = 0 with rho_ph = (r^2 (1 + gamma_L F') P)'/r^2 | **DERIVED** |
| J1 core | a regular centre forces zero charge D = r^2 (1 + gamma_L F') P (both signs of D lead to a contradiction near r = 0, by hand), so P = 0 and Pi = 0 in the core | **DERIVED** (by hand) |
| J1 interface | F' is continuous (its derivative is bounded on both sides), so F' = 0 at R. Held side: P(R+) <= 0 (an upward jump costs infinite F action), and gamma_L (F')' = W'(Y) - Y - g_N < 0 (Lean `held_rhs_neg`). Since F' = 0 at R, F' < 0 just beyond (`interface_step`), but F' >= 0. Contradiction; while F' = 0, r^2 P cannot rise, so no law zone ever starts | **PROVED** (core steps) |
| J2 shell cost | width 1e-1 / 1e-2 / 1e-3 / 1e-4: Int F r^2 dr = 1.136 / 12.38 / 124.9 / 1249.9 (x width -> 0.125 = dD^2/(2 R^2)). Lean `shell_cost` | **NUMERICAL / PROVED** |
| J2 Lambda branch | gamma_L acts only where Pi > 0. A2's window r_j >= r_pk has rho_ph = Pi < 0, and the exterior has Pi = 0, so the junction equations are untouched. The held interior is stiffened inside about L*, so m(r_j) shifts; not recomputed | **ARGUED** |
| J2 moving body | (C) keeps its form with rho_ph = div[(1 + gamma_L F') P], so A2's stream-tube statement holds. The deep halo tail (r >> L*) is the law (SKY1: q -> 0), so the drift exponents 2 / -1 are unchanged | **ARGUED** |

## What changes in A1's wording

A1 said the only regular static clock around a star is held everywhere, carrying the law to the centre including the
a0 boost in the Newtonian zone. That holds at gamma_L = 0 only. With gamma_L > 0, the held-everywhere solution is
QX17C / LSB1's stiffened Sun:
- the extra field is the hedgehog G M/L*^2 inside about L*;
- the a0 law is recovered at 1e3 L* (LSB1, blend: 0.99984 / 0.99996);
- the Solar System lines PASS.

That is the screen, from the action's own term (SKY1's KEY IN THE ACTION), with L* an independent coupling.

## Controls

| control | result |
|---|---|
| K0 (gamma_L = 0) | stealth residuals 0 in all four equations = BHS1's base reduction. **PASS** |
| M-a (F(0) = 3/7) | EL_A = EL_B = -3 gamma_L r^2/7 != 0: stealth with the same Lambda fails. **Bites** (`bhs1_a3_MUTATE.out`) |
| M-b (Lean twin `BHS1_A3_MUTATE.lean`) | 5/5 wrong statements fail (blend slope 1, wrong Lambda-shift sign, held side pushing F' up, wrong-sign interface, bounded shell cost); exit 1. **Bites** |

## By-hand guess against the result

Right on every word. Extra beyond the guess: the generic-F residual is exactly the Lambda shift, nothing else.

## Lean (library `BHS1`, module `BHS1/Stiff.lean`)

8 theorems.
- `lake build BHS1`: exit 0 (`bhs1_a3_build.out`).
- 50/50 axioms propext / Classical.choice / Quot.sound only (`bhs1_axioms.out`).
- Twin: exit 1 (`bhs1_a3_mutate_lean.out`).

Peak RSS of the sympy run: 81 MB.

## Files

- `FROZEN_CRITERIA_A3.md`, `RESULT_A3.md`, `BHS1_A3_S18_PATCH.md`
- `bhs1_a3.py` (+ `.out`, `.err`, `.json`; MUTATE `.out`, `.err`, `.json`)
- `bhs1_a3_build.out`, `bhs1_a3_mutate_lean.out`
- Lean: `BHS1/Stiff.lean`, `BHS1_A3_MUTATE.lean`, `BHS1_Axioms.lean` (extended), `BHS1.lean` (import added)
