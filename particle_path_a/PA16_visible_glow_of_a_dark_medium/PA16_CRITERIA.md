PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA16: can a dark medium that passes through ordinary matter glow brightly enough for the naked eye? (criteria, frozen before any number)

Owner, 2026-12-07, in chat: "yes make it a lane", answering my offer to pin down with sourced bounds the claim that a
collisionless gravitating component can emit visible light only far below what eyes can see. It lives in Path A
because it gives the dark medium a particle with a photon coupling, which the no-particle rule forbids outside this
folder. Kappa = 1/2 and 5.41 FITTED. Footings do not enter (no a0 in this lane). Adopts nothing.

Not blind: in chat I estimated, from memory and by hand, that a galactic column needs a lifetime ~1e23-1e24 s to reach
the eye's threshold and that telescope bounds sit near tau ~1e27 s (a factor 1e3-1e4 short). Those numbers are not
inputs here; every input is fetched and cited after this file is committed.

## The question
A neutral dark medium particle X of mass m decays X -> gamma gamma (photon energy m/2), with coupling
L = -(g/4) X F F~ (axion-like), rate Gamma = g^2 m^3 / (64 pi). Crossing that vertex gives X gamma -> X gamma, not
X e -> X e, so the medium stays collisionless with baryons at tree level. Visible band: photon 1.65-3.26 eV, so
m in [3.30, 6.52] eV. Is there any m in the band where the largest coupling allowed by published data makes a glow
the dark-adapted naked eye can see?

## Inputs (fetched after this commit; each with a citation and the exact figure or table used)
- B: the strongest published upper bound on g (or lower bound on the lifetime) across m in [3.30, 6.52] eV, from
  each of: (B1) spectroscopy of dwarf galaxies or galaxy clusters (e.g. MUSE, JWST); (B2) the cosmic optical or
  extragalactic background light; (B3) any other published bound covering the band (stellar cooling, helioscopes).
  The bound used at each m is the strongest of B1-B3.
- rho: dark density, local value bracketed by one published review (low and high ends), and a column through the
  Milky Way halo from the Sun in two directions (towards the anticentre, and at the Galactic pole), for two profiles
  normalised to the local value: cored isothermal (core 5 kpc) and NFW (r_s 20 kpc), each to 200 kpc. Inside
  Path A the medium's density is the record's 5.41 x baryons; locally that is taken as the published dark density
  (stated: this is the medium's gravitating density, whatever its nature).
- The eye: (E1) the absolute scotopic threshold for a large, dark-adapted field, from one published vision-science
  source; (E2) the practical line: a glow must exceed a contrast threshold against the natural dark sky (22.0 V
  mag/arcsec^2, a published dark-site value), using a published large-field contrast threshold. Conversion: luminance
  [cd/m^2] = 10.8e4 x 10^(-0.4 mag/arcsec^2); photons at 507 nm (scotopic peak), 1 cd/m^2 scotopic = 1/1700 W/m^2/sr
  at 507 nm.

## Computation
Line radiance of the decay, isotropic: I = (2 / (4 pi)) x (column number density) / tau photons s^-1 m^-2 sr^-1,
column number density = (integral of rho along the sightline) / m. Each photon at m/2. Convert to scotopic luminance
weighted by V'(lambda) at lambda = hc / (m/2) (published CIE scotopic curve). R = luminance / threshold, per m on a
grid of 50 points across the band, per profile, per direction, per local-density end, for E1 and E2.
Also: tau_eye(m), the lifetime at which R = 1 (highest-R choice of profile and direction), against (i) the bound and
(ii) the age of the universe 4.35e17 s (a medium that decays faster than that does not survive to today).
Information: the same for a 1 km and a 1 m column (a local population), and for annihilation XX -> gamma gamma at the
unitarity-limited cross-section (stated as a ceiling, no fetched bound).

## Words
- VISIBLE IN THE BAND if R >= 1 at any m for E2 (practical line), with g at the strongest bound.
- VISIBLE ONLY AT THE ABSOLUTE THRESHOLD if R >= 1 for E1 but < 1 for E2.
- NOT VISIBLE, SHORT BY A FACTOR F, F = 1 / max R (E1), otherwise.
Beside it: SURVIVES / DOES NOT SURVIVE, whether tau_eye exceeds the age of the universe.

## Controls (must pass before any word is read)
- K1 lifetime formula: reproduce one published (g, m) -> tau conversion from a fetched source to 1 %.
- K2 sky conversion: 22.0 mag/arcsec^2 -> 1.71e-4 cd/m^2 (the conversion above), to 1 %.
- K3 column: the isothermal and NFW columns from my integrator agree with a closed form (isothermal sightline through
  the core, analytic arctan form) to 0.1 %.
- K4 bound read-back: each bound value as read is printed beside its source figure or table reference.
A failed control -> GRADER FAILED.

## Mutation (separate outputs pa16_MUTATE.*)
Gamma with 8 pi in place of 64 pi: K1 must FAIL.

## By-hand expectation (before any input is fetched)
NOT VISIBLE, short by a factor 1e3 to 1e4 (E1); DOES NOT SURVIVE at R = 1 for any local column; SURVIVES for the halo
column only above the bounds' reach.

## Lean
`decide` on integer instances of the printed max R (scaled) against 1, and tau_eye against the age; MUTATE fails.

## Not covered (stated)
Charged or dipole couplings (they scatter off baryons by crossing, so they are not collisionless; outside the
question); stimulated decay in a dense population; any lensing-only brightening (gravitational focusing gives
magnification, not emission); the record's own form B, cold component and phantom mass (they have no photon coupling
and emit nothing).
