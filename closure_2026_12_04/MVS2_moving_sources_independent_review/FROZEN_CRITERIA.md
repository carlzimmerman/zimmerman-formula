# MVS2 frozen criteria: an independent, hostile review of MVS1 (moving sources at P9)

2026-12-04. Written and committed alone, before any script or number of this lane. Under review: lane MVS1,
`closure_2026_12_04/MVS1_moving_sources_at_p9/` as on origin/main at 7d05041a8f (local e6e9c4d0ea; the folder is
byte-identical, `git diff 7d05041a8f HEAD -- <folder>` empty). This lane edits no file outside its own folder, changes
no word in any table and adopts nothing. kappa = 1/2 and 5.41 FITTED. Footings never pooled (canonical a0 = 9.36e-11,
alt 1.13e-10 m/s^2). Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field component, never a particle.

While reading the record to set these checks, some order-of-magnitude estimates were made by hand (no script run);
none is a result. Every number in REVIEW.md comes from `mvs2_check.py` (one process), or is quoted with path:line.

## 1. The eight claims, as review questions

- **Q1 (inventory).** Was every deciding number of G1, G2, G3, G6, G12 in TABLE.md computed for a source at rest, and
  none at P9? Checked by following each TABLE.md cell to its source line.
- **Q2 (linear response).** Does the record's quadratic action (KSC1 `ksc1_symbolic.py` L2rec) with a moving point
  source reduce to a self-gravitating barotropic fluid; is the abeam factor 2/(1 + sqrt(1 - Mach^2)) below Mach 1 and
  2/Mach^2 above; is there a cone downstream; is the hypersonic wake's line density 4 pi G M rho T / u^2?
- **Q3 (Mach numbers).** 276 / 257 at mu_K = 0 and 4.7e6 / 4.4e6 at P9 for the Sun at 229.8 km/s?
- **Q4 (G1).** Wake Q_eff 8.5e-33 / 9.8e-33 s^-2 (46 / 62 x static), core <= 5.1e-3 / 5.9e-3 of Park's line; PASSES
  stays.
- **Q5 (G6).** Moving globulars keep no law boost; the row passes on Newton; its L* floor would no longer follow, and
  G1, G2, G3 import that floor.
- **Q6 (G3, G9).** The moving Sun's core at P9 with mu_K in the operator is supply-limited (MS3's cap x 2.9e8), up to
  8.0e21 / 9.2e21 kg; monopole 7.3e3 / 8.4e3 x Mars's line; l >= 2 43 / 49 x; alpha2-equivalent 380 / 440 x; Jupiter's
  own core 3.2 x Mars's line with the Sun at rest.
- **Q7 (G2).** MOTION NOT TESTED; FAILS could move only if gamma_v - 1 rose about 2e4-fold.
- **Q8 (readings).** The record does not decide whether mu_K acts in the khronon's operator inside R_3, nor the
  Sun's frame; under the rule-held reading no row changes.

## 2. Independent checks (own code, `mvs2_check.py`; mvs1.py is not imported or copied), pass lines fixed now

- **C1 (fluid reduction, sympy, exact).** Write the record's L2 (KSC1 `ksc1_symbolic.py` L2rec, lines 112-113) as a
  real-space Lagrangian density in (phi, sigma, P_longitudinal) with source -rho_b phi; take the Euler-Lagrange
  equations myself (not KSC1's Hermitian matrix, not MVS1's LU solve); go to a plane wave. PASS iff the solved dphi
  minus MVS1's fluid form simplifies to 0 and the pole equals rho (k^2/chi - K). Also printed: the relative
  k-dependence of chi (the "barotropic" part of the claim) at mu_K = 0 and at P9 on 1 AU to 1 pc scales.
- **C2 (abeam factor, own quadrature).** In real space, not Fourier: (a) Mach 0.6, the subsonic density on similar
  ellipsoids, integrated in ellipsoidal shells with ring potentials (complete elliptic integrals), field at the abeam
  point by finite difference; expected 2/(1 + 0.8) = 1.1111. (b) Mach 3, the cone density integrated with the same
  ring potentials; expected 2/9 = 0.2222. PASS iff both within 1 %. Mach 1.5 printed (0.8889) as information.
- **C3 (Mach numbers, SI).** From rho0 = 0.0447 / 0.0514 Msun/pc^3 (V3X FROZEN_CRITERIA:79-80), L* = 24 pc (MVS1's
  choice; 25 pc beside, the P9 decision's L*), mu_K = 1e9 per Mpc, u = 229.8 km/s; v^2 = rho0 / chi_inf. PASS iff
  within 1 % of 276 / 257 and 4.7e6 / 4.4e6 (MVS1's rounding). KA: KSC1's 29.8 km/s at 1 AU on the Sun's hedgehog,
  within 2 %.
- **C4 (wake).** (a) Closed form for the l = 2 relative field of a line mass alpha T on [R_c, L_w] (my own multipole
  algebra); Q_eff = max|a_2| / s. PASS iff within 5 % of MVS1's 8.5e-33 / 9.8e-33. (b) A direct quadrature of the same
  line on a fine angular grid, to test whether MVS1's max |a_rel| (7.3e-19 m/s^2 "at 1-10 AU") is set by its 1-degree
  grid next to the downstream axis: DIAGNOSED iff 2 G alpha / (1 deg in rad) reproduces 7.3e-19 within 5 % and the
  max over the planets' real geometry (ecliptic inclined to the wind axis, computed here from the direction of Galactic
  rotation) is lower by more than 3 x. Information beside: the value at that geometry.
- **C5 (core arithmetic, from each ingredient's source).** Re-derive AC15's cap from its Bernoulli bound
  (h = q / chi, grade.py:82), the ratio op / free of the cap from MS3's / AC15's own formula, the Hoyle-Lyttleton
  supply, and MVS1's monopole, l >= 2, alpha2-equivalent and Jupiter numbers. PASS iff within 3 % of MVS1's
  (8.0e21 / 9.2e21 kg; 2.9e8; 7.3e3 / 8.4e3; 43 / 49; 380 / 440; Jupiter 2.0e19 kg, 3.2 x).
- **C6 (core physics, estimate, no pass line).** With h = q / chi_inf at P9: the radius of a hydrostatic core of the
  supplied mass around the Sun; the ram-pressure deformation of its edge; the resulting l >= 2 at Mars; the Sun's
  growth rate dM/M; the same with the box-minimum density (0.0055 / 0.0062, V3X FROZEN_CRITERIA:79) and 230 Myr.
  Output: my own lower and upper estimates for the non-monopole effect at Mars against 1.4e-15 m/s^2, assumptions
  listed.

**Twins (each must make its check fail; else that check reads NO POWER and its claim cannot read STANDS):**
T-C1 the sign of the mu_K^2 term flipped in L2; T-C2 the subsonic density built with (1 - Mach) in place of
(1 - Mach^2) and the cone with c_e = 1/Mach; T-C3 L* in kpc instead of pc; T-C4 alpha with u in km/s; T-C5 the supply
with u^2 in place of u^3.

## 3. Record reading (no computation)

- Every place in the committed record that states the frame in which the khronon is at rest for the Sun, and every
  place that states whether the stiffness acts inside R_3 or whether rule 6 governs dynamics there: quoted with
  path:line. If silent, written as silent. No reading is chosen.
- Claim 5: follow the citations of G1, G2, G3 to their L* and state whether each row's word depends on D10's floor.

## 4. Words per claim (per footing where numbers differ)

- `STANDS`: every check bearing on the claim passes and no reading error is found.
- `STANDS WITH LIMITS`: the checks pass but the claim holds only under stated conditions (listed).
- `DOES NOT STAND`: a check fails or the claim rests on an error (named).
- `NOT CHECKABLE FROM THE RECORD`: what is missing is named.

Findings: MUST FIX (a number, word or reading error that changes what a reader would take from RESULT.md), SHOULD
FIX (a misleading statement or unconverged number that changes no word), NOTE.

## 5. Discipline

One process, `caffeinate -i nice -n 17 python3 -I -B`, under 1.5 GB; `memory_pressure | tail -1` read first, go at
>= 20 % free. No network. DEPARTURES.md append-only. Commits with explicit paths, only inside this folder; never push.
No word "confirms", "supports", "rules out", "closes" or "proves" about a theory.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
