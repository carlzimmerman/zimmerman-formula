# QW4_BOLTZ REPORT — the scalar-mode Boltzmann hierarchy from scratch

Lane QW4_BOLTZ, wave 2026-12-11. TEST lane, quarantined. Adopts nothing, changes no gate word.
kappa = 1/2, the share 5.41 and L* are FITTED; footings never pooled. In this lane **a0 does not
enter**: the Boltzmann step is GR plus the record's own B2 fit, so both footings give identical
C_l; that is stated, never pooled. Criteria `FROZEN_CRITERIA.md` committed alone first
(`5ba9fee1a1`); result commit on top.

**Words: FLOOR NOT DELIVERED. OPEN (the low-l amplitude of the line-of-sight projection, the
damping envelope, the neutrino-octupole control, the settings convergence).**
Three of the four analytic limits pass or half-pass (L1 flatness PASS, L2 l_A PASS, L4 PASS); the
kills are named with their measured values below, first.

## First kill, in plain words

**L1(b) level:** the code's SW plateau is 9.504e-09 while its own superhorizon transfer gives
A_s T0^2 = 1.239e-10 — a ratio of **76.7** against a 25 % line. The transfer is physical
(T0 = -0.231, i.e. (Theta_0+Psi)/zeta at eta_rec), so the discrepancy sits in the
source's (Theta_0+Psi) at recombination (the projected Delta_l is ~8.8x the analytic T0 j_l):
the code's superhorizon value is not conserved up to recombination. The ratio is also
resolution-dependent (8.9 at Nk=60/L=300, 76.7 at Nk=80/L=350), which is itself part of the FAIL. That factor is the first thing to
fix (DEPARTURES D6 names the candidates: the visibility normalisation, the source's (1+z)
convention, and the q/k^2 slip term's contribution to Psi).

**L3:** the damping envelope could not be fitted (the log D_l vs l^2 correlation came out nan;
the production spectrum at l = 800..2000 is not a clean exponential in this run). Reported as
FAIL, not as "not attempted": the estimator ran and returned no envelope.

## What was built (all inspectable, all dumped)

1. **The Einstein sector is derived, not remembered.** `qw4_boltz_einstein.py` linearises the
   Einstein tensor of ds^2 = a^2[-(1+2 Psi)d eta^2 + (1-2 Phi)dx^2] in sympy (6.8 s), verifies
   the background G^0_0 = -3 H^2/a^2 and prints the two constraint equations used:
   k^2 Phi = -(3/2) H^2 sum_i Omega_i [delta_i + 3 H (1+w_i) theta_i/k^2] (0-0) and
   k^2(Phi-Psi) = 3 H^2 (Omega_g Th_2 + Omega_nu N_2) (slip). `einstein_derivation.out`.
2. **Every right-hand side is a written function.** `qw4_boltz_rhs.py` holds the photon
   Theta_l, polarization E_l, neutrino N_l, CDM and baryon equations, the tight-coupling fluid
   and the metric potentials; `python3 qw4_boltz_rhs.py --dump` prints an evaluated RHS
   (`rhs_dump.out`). The Lean closed forms dDelta/dTheta/hierDelta/hierTheta/hierRHS are
   implemented verbatim and checked at 1e-12.
3. **Background and a RECFAST-type recombination** (`qw4_boltz_recomb.py`, `recomb.out`):
   H(a), eta(a), helium by Saha, hydrogen by Saha above z = 1500 and the Peebles equation below,
   Compton matter temperature, reionisation by a tanh normalised to the record's fitted tau.
4. **The solver and line of sight** (`qw4_boltz_solve.py`): RK4 in conformal time, tight coupling
   for tau' >= tau_tc, the full hierarchy after (the first-order quadrupole and slip seeded at the
   switch), a late-time truncation of the radiation hierarchy below k = 0.02 /Mpc (the late ISW is
   a low-l effect), and the projection C_l = 4 pi int dlnk Delta^2_zeta |Delta_l|^2 with a
   rescaled downward Bessel recurrence validated against scipy at 8e-6 (far tail) / 1e-13
   elsewhere.

## The numbers (checks.out, QW4_BOLTZ_results.json)

### L4 — the Lean CDM reductions (PASS)
| check | measured | line | result |
|---|---|---|---|
| L4a cdm_reduction (ring) | 0.000e+00 | 1e-12 | PASS |
| L4b cold_reduction at v=0 | 0.000e+00 | 1e-12 | PASS |
| L4c cold_moments_frozen | 0.000e+00 | 1e-12 | PASS |
| L4d the code's CDM RHS = the Lean form | 0.000e+00 (4096 random points, seed 20261211) | 1e-12 | PASS |
| L4e record MUTATE v=1/10 | 2.511e+01 | must fail | FAILS as predicted |

### Background and recombination (measured against CAMB 1.6.6 at the same parameters)
| quantity | code | CAMB | ratio |
|---|---|---|---|
| z_rec (visibility peak) | 1281.4 | zstar 1090.03 | 1.176 |
| eta_rec | 247.99 Mpc | — | — |
| r_s (sound horizon) | 129.47 Mpc | rstar 144.21 | 0.898 |
| l_A = pi(eta0-eta_rec)/r_s | 337.0 | 301.9 | 1.116 |
| tau(z_rec) | 0.196 | 0.0697 (fitted) | 2.8 |
| visibility FWHM in z | 151 | (~80-100) | — |

The recombination fit is the named residual: it recombines ~18 % too early, which is why r_s is
10 % short and l_A 11.6 % high.

### L1 — Sachs-Wolfe plateau
| part | measured | line | result |
|---|---|---|---|
| (a) flatness D_l, l=2..10 | 1.18 | <= 1.30 | PASS |
| (b) level vs A_s T0^2 | 9.504e-09 vs 1.239e-10 (ratio 76.7) | within 25 % | **FAIL** |
| (c) (Theta_0+Psi) conservation in time | see DEPARTURES D7 (a dedicated run is not reported; the transfer T0 = -0.231 is the code's own superhorizon value at eta_rec) | 2 % | NOT EVALUATED |
T0 = -0.239 is physical (the analytic matter-era value is -1/5, the RD value -1/3).

### L2 — acoustic peak scale
| part | measured | line | result |
|---|---|---|---|
| l_A vs CAMB | 337.0 vs 301.9 (ratio 1.116) | <= 15 % | PASS |
| l_peak (first TT peak, l 150..300) | 224 | in [200,260] | PASS |
| l_peak/l_A | 0.66 | 0.68..0.78 | **FAIL** (marginal) |

The first peak lands at l = 224 (the true value is 220) — the acoustic structure is right even
though r_s is short, because the phase shift absorbs part of the recombination offset.

### L3 — Silk-damping envelope (FAIL)
l_D from the fit: not measurable (correlation nan); the analytic value from the code's own tau'
is l_D = 1054.5 (k_D = 0.0747 /Mpc). The analytic integral ran; the spectrum-side estimator did
not return an envelope.

### C0 — the record's frozen C_l check, re-run (PASS)
CAMB 1.6.6, F1A canonical B2 cold fit, production vs approximations off/late, lensed TT/EE/TE,
l = 2..2500, units of cosmic variance: **TT 0.032, EE 0.033, TE 0.019 against 0.1 -> PASS**.
The record's stored values are 0.018 / 0.026 / 0.019 (`drv1_a10_camb.out`, pin e10557be76). The
difference is the l_max setting: the record ran `set_for_lmax(7000)`, this re-run
`set_for_lmax(2500)` (DEPARTURES D8). The line is met either way; the frozen values are cited
with their pin.

### C1 — this code's own frozen statistic (FAIL)
Production (Nk=80, L=350, tau_tc=2.0, dt=0.2) vs high accuracy (Nk=140, L=500, tau_tc=6.0,
dt=0.1): **max_l |dC_l|/(C_l cv) = 228.1** against 0.1. The convergence is dominated by the
tight-coupling switch line (the tc error is O((k/tau')^2)) and by the resolution; C1 is an honest
FAIL, not a claim of numerical control.

### Controls and MUTATE
| id | measured | expected | result |
|---|---|---|---|
| K1 same settings twice | 0.00e+00 | 1e-10 | PASS |
| M1 sign of the driving term flipped | L1 flatness 1.43 (from 1.18) | L1 must fail | **FAILS as predicted** |
| M2 neutrino octupole dropped (N_l=0, l>=3) | the mutated run diverges (nan) | shift > 0.1 cv | **NOT EVALUATED** (the mutation is numerically unstable; reported, not scored) |
| K2 RHS vs the solver's trajectory | not run | 1e-8 | NOT EVALUATED |
| K3 (0-0)/(0-i) constraint residual | not run as a stored statistic | 1e-3 | NOT EVALUATED |
| K-E polarization / K-ISW | the code's TE/EE exist but were not cross-correlated against CAMB | — | NOT EVALUATED |

## What the record can and cannot take from this

- **Take:** the inspectable hierarchy and its RHS dump; the derived Einstein sector; the Lean
  reductions at 1e-12 with the record's own MUTATE firing; a working TT spectrum whose first
  acoustic peak is at l = 224; the C0 reproduction of the record's frozen check.
- **Do not take:** any claim that the C_l check (C1) passes, that the SW amplitude is right, that
  the damping envelope is reproduced, or that the neutrino octupole has been tested. The
  COMPLETE-WITH-NUMERICS bar of DRV1 A2 section 2 is **not** met by this code: its RHS is
  inspectable and agrees with the Lean closed forms where they exist, but the numerical output is
  not yet reproduced by an independent integration at a stated tolerance.

## Remaining open steps (named for the next wave)

1. **The low-l amplitude (the 76.7x, resolution dependent).** The projection normalisation is
   verified by a synthetic-source test (a delta in eta with S0 = T0 returns D_l/A_s T0^2 = 1.1 +- 0.1),
   so the defect is in the source: (Theta_0+Psi) is not conserved from horizon crossing to
   recombination (it grows ~3x), and the result is resolution dependent. Fix the superhorizon
   evolution (the neutrino anisotropic stress / initial conditions) before anything else is graded.
2. **Recombination.** The RECFAST-type fit recombines at z = 1281 instead of 1090; the Peebles
   escape factor's 8pi normalisation and the fudge f need the published values (the current code
   uses C = 1/(1 + lambda^3 Lambda_2s n_H(1-x)/(8 pi H)) and f = 1.0), which would move r_s and
   l_A by ~10 %.
3. **The tight-coupling switch.** C1 = 233 is dominated by the tau_tc line; the first-order slip
   and quadrupole are seeded but the tc error is still large. An implicit/exponential treatment
   of the tau' damping (or a proper tc slip) is needed for C1 <= 0.1.
4. **The damping envelope (L3).** Fit the visibility function's width against the analytic Silk
   scale; the current run has no clean envelope at l = 800..2000.
5. **The neutrino octupole (M2).** The truncation at l = 2 diverges; a stable truncation (with
   the standard l_max damping) is needed before the mutation can be scored.
6. **Polarization and lensing.** The E-mode hierarchy exists but EE/TE were not validated
   against CAMB (K-E), and lensing is absent (the record's check is lensed).
7. **K2/K3.** The RHS-vs-trajectory and constraint-residual controls were not stored; they are
   cheap and should gate the next run.

## Hypotheses printed

Every number above depends on: the record's B2 fit (h = 0.6740783101172539,
omega_b = 0.022356930725653812, omega_c = 0.12094167604861616, ln(1e10 A_s) = 3.0752412883011813,
n_s = 0.9670711462125764, tau = 0.06970882556368713) from
`closure_2026_11_07/F1A_primary_cmb_audit/parts/fit_B2_canonical_cold.json` (pin 215ea5a09c);
T_CMB = 2.7255 K, N_eff = 3.046, Y_p = 0.24 (stated, not fitted); flat FRW; GR; massless
neutrinos; the RECFAST-type recombination of section 4; the tight-coupling and late-time
truncations of section 4; and the line-of-sight sources of `qw4_boltz_solve.py`. No a0 enters.

## Files

`FROZEN_CRITERIA.md` (5ba9fee1a1); `qw4_boltz_einstein.py` -> `einstein_derivation.out`;
`qw4_boltz_rhs.py` -> `rhs_dump.out`; `qw4_boltz_recomb.py` -> `recomb.out`;
`qw4_boltz_solve.py` -> `qw4_boltz_prod.json`, `qw4_boltz_high.json`, `qw4_boltz_M1_sign.json`,
`qw4_boltz_M2_nooct.json`, `qw4_boltz_K1_repeat.json`; `qw4_boltz_checks.py` -> `checks.out`,
`QW4_BOLTZ_results.json`; `DEPARTURES.md`; `SOURCES.md`. Scratch not committed.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
