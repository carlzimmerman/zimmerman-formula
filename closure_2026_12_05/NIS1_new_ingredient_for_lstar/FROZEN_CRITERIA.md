# NIS1 frozen criteria: is there a new ingredient that fixes form B's screening length L*?

Frozen 2026-12-05 on the owner's word ("Search new ingredient"). Written and committed alone, before any NIS1 script
exists or runs. kappa = 1/2 and 5.41 FITTED. Footings canonical (a0 = 9.3603e-11 m/s^2) / alt (1.1312e-10 m/s^2),
graded separately, never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. Cold dark energy is a gravitating field
component, not a particle. No line here says the data confirm, support or rule out a theory.

## The question and the rule that decides it

In v3s the stiffness is gamma_L = K L*^2 / 2, POSTULATED (`covariant_push_2026_10_22/THEORY_V3_DRAFT.md`:43). L* is
bounded to a window: lower 21.68 / 22.85 pc (D10, outer globulars Pal 4 and Pal 14), with planets needing >= 9.98 pc
(C6), and a soft upper edge of about 90 pc (LITTLE THINGS dwarfs, X27). The action's own constants give one length,
c^2 / a0 (about 31 / 26 Gpc).

**Rule (fixed now).** A new ingredient always brings its own dimensionful constant. It **derives** L* only if all
three hold:
1. **Measured constant.** Its constant is independently measured or already in the record. It must not be chosen to
   hit the window.
2. **Fixed formula.** Its mechanism has a standard formula for a length, with every order-one factor written below
   now. No exponent or factor is free.
3. **Stiffness-generating mechanism.** The mechanism is one that generates a gradient (stiffness) term in a field or
   medium: quantum pressure, a mediator's range, or a medium's own Jeans or coherence scale. A length that only has
   the right dimensions does not qualify.

An ingredient that needs a new unmeasured constant (for example the mass of a new quantum) **relabels** L* (one
constant traded for one constant). It is reported with the value the constant would need and what it would predict,
never as a derivation.

**Look-elsewhere.** The window spans ln(90 / 21.68) = 1.42 in ln L. With N lengths spread over a span S in ln L, a
chance hit has probability about N x 1.42 / S. This is printed, and any hit is weighed against it.

## Catalogue (every formula fixed now; constants from CODATA / the record)

Inputs: c, G, hbar, k_B, m_p, m_e (CODATA); a0 per footing; rho_DE = a0^2 / (kappa^2 c^2 G) (record U1);
Omega_Lambda 0.685, Omega_m 0.315, Omega_b 0.049 (the record's Planck-2018 round values); H0 from
H0^2 = 8 pi G rho_DE / (3 Omega_Lambda); T_CMB 2.7255 K; m_nu = 0.05 eV (the heaviest neutrino at the minimal
normal-ordering sum, 0.06 eV); r_M(M) = sqrt(G M / a0).

**Class A: no new constant (every constant measured).** "Tied" marks a mechanism that generates a gradient term; the
others only have the right dimensions.

| id | length | formula | tied? |
|---|---|---|---|
| A1 | the action's length | c^2 / a0 | no |
| A2 | Hubble length | c / H0 | no |
| A3 | dark-energy length | (hbar c / (rho_DE c^2))^(1/4) | no |
| A4 | Planck length | sqrt(hbar G / c^3) | no |
| A5 | holographic (UV/IR) mean | sqrt(A4 x A2) | no |
| A6 | MOND radius of the Planck mass | r_M(sqrt(hbar c / G)) | no |
| A7 | MOND radius of the proton | r_M(m_p) | no |
| A8 | MOND radius of the Chandrasekhar mass | r_M((hbar c / G)^(3/2) / m_p^2) | no |
| A9 | MOND radius of the baryonic Jeans mass after recombination | r_M(M_J). M_J = (pi / 6) rho lambda_J^3; lambda_J = c_s sqrt(pi / (G rho)); c_s = sqrt(5 k_B T / (3 mu m_p)), mu 1.22, T = T_CMB x 1101, rho = Omega_m rho_crit x 1101^3 | no |
| A10 | neutrino Compton length | hbar / (m_nu c) | yes (a mediator's range) |
| A11 | neutrino free-streaming length today | 2 pi / k_fs, k_fs = 0.82 (m_nu / 1 eV) h Mpc^-1 | yes (a medium's coherence) |
| A12 | IGM baryon Jeans length today | c_s sqrt(pi / (G rho)), T = 1e4 K, mu 1.22, rho = Omega_b rho_crit | yes (a medium's Jeans) |
| A13 | quantum Jeans length of a dark-energy-scale quantum at rho_DE | (pi^3 hbar^2 / (G rho_DE m^2))^(1/4), m c^2 = (rho_DE c^2 (hbar c)^3)^(1/4) | yes (quantum pressure) |
| A14 | the same with m = hbar a0 / c^3 (the a0 quantum) | as A13 | yes |
| A15 | the same with m = m_nu | as A13 | yes |
| A16 | the same with m = m_e | as A13 | yes |

**Class B: one new constant (relabels; reported, never a derivation).**

- **B1, a quantum of the clock field, with quantum pressure at the blend's switch.** The adopted Pi^6 blend switches
  the stiffness at Sigma = b = rho_DE, so a quantum-pressure length evaluated there is universal:
  L* = (pi^3 hbar^2 / (G rho_DE m^2))^(1/4). The lane prints the mass m that puts L* at 21.68 / 22.85 pc and at
  90 pc, and whether it lies within a factor of 2 of any mass in A13-A16, m_p or the Planck mass. A coincidence there
  would move B1 to a candidate derivation.
- **B2, a de Broglie length keyed on each system's internal velocity.** L* = hbar / (m v). It is tested for
  consistency with one m across systems, with v fixed now:
  - planets: Mars's orbital speed, 24.1 km/s, against the 9.98 pc bound;
  - outer globulars: Pal 4 0.88 and Pal 14 0.71 km/s (CFG332's observed dispersions), against 21.68 / 22.85 pc;
  - LITTLE THINGS dwarfs: 20-60 km/s, against the soft 90 pc upper edge, read as "must not exceed 90 pc".

  The lane prints the allowed m-range (or EMPTY), and the L* this gives Gaia DR4's wide binaries (v 0.3-1 km/s) as its
  prediction.

## Words

- **DERIVED (CANDIDATE)**: a Class A length that is tied (marked yes) lands inside [21.68, 90] pc (canonical) or
  [22.85, 90] pc (alt), or B1's required mass coincides as stated. It stays CANDIDATE until an independent review and
  a frozen consequence test.
- **DIMENSIONAL HIT ONLY**: only untied lengths land in the window (printed with the look-elsewhere probability).
- **NONE IN THE CATALOGUE**: no Class A length lands and B1 has no coincidence. L* stays a fitted constant. B2's
  consistency word is printed either way (CONSISTENT, with the m-range, or EMPTY).

The word is per footing.

## Gates

- K1: rho_DE round-trips to a0 = kappa c sqrt(G rho_DE) to 1e-12.
- K2: the Planck length is 1.616e-35 m to 0.1 %; A3 lies in 0.05-0.2 mm (the dark-energy length is of order 0.1 mm);
  the Chandrasekhar formula gives 1.5-2.0 Msun without its structure factor; the neutrino free-streaming length lies in
  10-1000 Mpc.
- K3: B1 inverted back: the printed m returns L* to 1e-10.
- MUTATE (separate output): kappa = 1 instead of 1/2 in rho_DE. K1 must fail (the round trip is built on kappa = 1/2).

## What this does not do

It does not change the action, adopt an ingredient, lift the no-particle rule, or touch Path A's quarantine. A quantum
of the clock field (B1, B2, A13-A16) would be a particle-like ingredient; any step past this catalogue needs the
owner's word on that rule first. It does not test DR4 data.
