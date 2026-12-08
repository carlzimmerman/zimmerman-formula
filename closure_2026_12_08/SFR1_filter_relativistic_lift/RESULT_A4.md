# SFR1 addendum A4 RESULT: form B's row G4 on galaxies in an external field

**Word: G8 FLAG STANDS, BOUNDED, on both footings.** The word is the same in the uniform field and with the host tide (E1).

Form B's clock charge rho_tau = D.P + rho_d goes negative in the equatorial external-field lobe of a galaxy. Inside the
lobe, q < 0, so the blend is off (Theta = f''(q) = 0). The khronon root is then H2N1's degenerate one,
Omega^2 = rho_tau K (M - 1). It is bounded in k, with growth times of 60-300 Myr. Advection across the band gives
0.1-1.1 e-folds per crossing. A galaxy at rest in the khronon frame gets 30-170 e-folds over 10 Gyr. Nothing in form B
removes the lobe where the field is 1 a0, or 0.1 a0 for a dwarf.

**This corrects A3.** In form B the negative charge is NOT an unbounded gradient instability: c^2 ∝ rho_tau G needs
Theta > 0, and the lobe has q < 0. MUTATE shows the distinction matters: with Theta forced to 1, the word becomes
UNBOUNDED. SFR1's filtered members remain unbounded; that comes from the filter in the kinetic form, not from Theta.

Status:
- Information only. No word of form B changes; this is a pointer for G8.
- Criteria: local d8319e760c, committed alone. Extension (KI2, E1): local 1d073b820a, committed after the uniform-field
  run and before any extension number.
- kappa = 1/2, 5.41, L* and ell FITTED. Footings never pooled.

## Method

The method is the linear external-field lobe with the exact dust; there is no field solve. H2N1's solver (LSB1) is
spherical.

The lobe uses the law's charge, with lambda = y nu'(y) at the external field. KI2 verifies the exact identity
4 pi G rho_ph = lambda g^.H.g^ outside matter to 6e-8 at 12 random points (point mass + host), on both footings.

Dust by rule 6:
- rho_d = 0 inside R_3 = 99.5 kpc (M_b/6e10)^(1/3). This scaling with mass is assumed.
- Outside R_3, at most 200 x the cosmic dust mean: 3.8e-34 s^-2.

Assumptions on form B's side:
- Form B's AQUAL-type charge is taken equal to this one up to O(1).
- M_L = 1/mu^2 with mu = x/(1 + x) at the external field.

## Numbers (`sfr1_a4.out`, `sfr1_a4_ext.out`)

The volume fraction of each lobe shell is 0.577. The mass fraction outside r_L is 1e-3 to 0.25.

**Uniform field:**

| galaxy | g_e | r_L (kpc), can / alt | rho_tau min (s^-2), can / alt | growth time (Myr) | e-folds per crossing / over 10 Gyr |
|---|---|---|---|---|---|
| 1e11 Hernquist | 0.01 a0 | 2453 / 2231 | +3.8e-34 (dust outside R_3 wins) | - | - |
| 1e11 Hernquist | 0.1 a0 | 256 / 233 | +2.4e-34 / +1.9e-34 | - | - |
| 1e11 Hernquist | 1 a0 | 34.5 / 31.4 | -7.3e-33 / -9.7e-33 | 214 / 185 | 0.5 / 47-54 |
| 1e9 dwarf | 0.01 a0 | 245 / 223 | +3.7e-34 | - | - |
| 1e9 dwarf | 0.1 a0 | 25.6 / 23.3 | -1.0e-33 / -1.9e-33 | 90 / 67 | 0.9-1.1 / 111-150 |
| 1e9 dwarf | 1 a0 | 3.5 / 3.1 | -7.3e-32 / -9.7e-32 | 68 / 59 | 0.17 / 148-170 |

**E1, host tide.** The hosts are point masses of 1e14 Msun (for the 1e11 galaxy) and 1e12 Msun (for the dwarf). The
band runs from r_e to R_t = D (M/2M_h)^(1/3). The tide shrinks the lobe but does not remove it at 1 a0, nor at 0.1 a0
for the dwarf:

| galaxy | g_e | rho_tau, can / alt (s^-2) | growth time (Myr) | e-folds per crossing / over 10 Gyr |
|---|---|---|---|---|
| 1e11 | 1 a0 | -3.6e-33 / -4.8e-33 | 304 / 264 | 0.37-0.39 / 33-38 |
| dwarf | 0.1 a0 | -3.2e-34 / -9.3e-34 | 163 / 95 | 0.5-0.8 / 61-105 |
| dwarf | 1 a0 | -3.6e-32 / -4.8e-32 | 96 / 83 | 0.12 / 104-120 |

At 0.01 a0, and at 0.1 a0 for the 1e11 galaxy, the dust bound outside R_3 makes rho_tau positive. That rests on the
200x dust bound, which is an upper bound, not a profile.

## What in form B could remove the lobe

| candidate | removes the lobe? | why |
|---|---|---|
| L* (about 24 pc) | no | the lobe lies at kpc scales. B3noscreen on record shows the lobe exists at the Sun too; L* screens only stars |
| rule 6 | no | it sets rho_d = 0 inside R_3, which is the worst case. Outside R_3 the dust can outweigh a weak lobe (0.01 a0 cases) |
| P9's mu_K | no | it adds only the long-wavelength side, where the root goes to -rho_tau K > 0 (stabilising) |
| the blend | no | it is off in the lobe (q < 0), which is what keeps the rate bounded |

## Controls

| control | result |
|---|---|
| KB5 | PASS: an isolated 5e10 ball has charge >= 0 (min +2.6e-37 / +2.9e-37), matching H2N1 B5 qmin 5.35e-6 / 4.03e-6 > 0 |
| KD (planted negative dust) | flagged |
| KI2 (exact identity) | PASS, 6e-8 |
| MUTATE (Theta = 1 in the lobe) | the word changes to G8 FLAG STANDS: NEGATIVE CHARGE, UNBOUNDED |
| Lean | `SFR1_A4.lean` exit 0; `SFR1_A4_MUTATE.lean` (one Theta flag on) exit 1 |

## Limits

- Linear lobe only; no field solve.
- Form B's AQUAL charge is equated to the QUMOND form up to O(1).
- The R_3 scaling, the 200x dust bound and the M_L identification are assumptions.
- The hosts are point masses. An extended host's tidal component was not computed.
- The growth law is linear. The packet crossing uses v = 300 km/s.
- Whether about 50-150 e-folds over 10 Gyr for galaxies at rest in the khronon frame counts against G8 is a question for
  the package's wording. H2's wording covers gradient instabilities, and S5 classes a bounded rate with the Jeans branch.
  It is Carl's decision whether D2's exclusion extends to a negative-charge lobe.
