PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA16 RESULT: a dark medium that passes through ordinary matter cannot glow visibly at today's bounds, but the halo's sodium-yellow window is only a factor 5 short

- Criteria `PA16_CRITERIA.md` committed alone first (c7a7e0aafb); inputs `PA16_INPUTS.md`, fetched after it with
  citations. Not blind (my chat estimate is quoted in the criteria). One run; no departures.
- Model: neutral particle X, X -> gamma gamma (axion-like), photons at m/2; m 3.30-6.52 eV (photons 380-751 nm).
  Crossing gives X gamma -> X gamma, not X e -> X e, so the medium stays collisionless with baryons.
  **CORRECTION (2026-12-07, after the result; the criteria's same sentence is left as frozen):** that reason is wrong.
  X -> gamma gamma is a three-point vertex; with one photon on the Coulomb field of a nucleus it gives tree-level
  Primakoff conversion X + Z -> gamma + Z, cross-section ~ alpha Z^2 g^2 (x a log), about 1e-47 cm^2 for water at
  g ~ 1e-10 GeV^-1. X gamma -> X gamma needs two vertices (order g^4). The conclusion stands for a different reason:
  at every allowed coupling the medium's mean free path in ordinary matter is astronomically long, so it is
  collisionless in practice. No PA16 number depends on this sentence. (Caught by an outside review pasted by the owner.)
- kappa = 1/2 and 5.41 FITTED. **Adopts nothing.** The record's form B, cold component and phantom mass have no photon
  coupling and emit nothing.

## Word

**NOT VISIBLE, SHORT BY A FACTOR F = 4.98; SURVIVES.**
- Brightest case: m = 4.22 eV (588 nm, sodium yellow), the isothermal halo column towards the Galactic pole at the
  high local density (0.6 GeV/cm^3): scotopic luminance 5.4e-7 cd/m^2 against the absolute threshold 2.7e-6 (E1,
  already divided by 1.4 in the eye's favour): R = 0.20. Against the practical line (contrast on a 22.0 mag/arcsec^2
  sky, E2 1.02e-5) R = 0.053, short by 19.
- Lifetime needed to reach the threshold on that column: 1.6e23 s, far longer than the age of the universe
  (4.35e17 s): such a medium would survive. It is the bounds, not survival, that keep it dark.

## Why 4.2 eV, and why the margin is small there

MUSE's bounds (Todarello et al. 2023: about 3-6e-13 GeV^-1) have a **notch at 4.12-4.27 eV**: the 589 nm sodium
laser guide star blinds the spectrograph there. Grin et al. 2007's cluster bound starts at 4.5 eV. Inside the notch
the strongest published bound is the globular-cluster one, 4.7e-11 GeV^-1, about 130 times weaker, so the allowed
glow is about 20,000 times brighter. Everywhere MUSE reaches, the halo glow is 1e-4 to 1e-10 of the threshold; above
5.3 eV (Grin's band) about 1e-2 to 2e-5.

| m (eV) | lambda (nm) | g bound (GeV^-1) | tau (s) | R(E1) | R(E2) |
|---|---|---|---|---|---|
| 3.30 | 751 | 6.0e-13 | 1.0e28 | 1.6e-10 | 4.3e-11 |
| 3.76 | 659 | 4.2e-13 | 1.4e28 | 5.1e-8 | 1.4e-8 |
| **4.22** | **588** | **4.7e-11 (notch)** | **8.0e23** | **0.20** | **0.053** |
| 4.68 | 530 | 3.0e-13 | 1.4e28 | 1.2e-4 | 3.3e-5 |
| 5.14 | 482 | 3.0e-13 | 1.1e28 | 1.6e-4 | 4.3e-5 |
| 5.60 | 443 | 3.2e-12 | 7.4e25 | 9.2e-3 | 2.4e-3 |
| 6.06 | 409 | 2.9e-12 | 6.9e25 | 8.5e-4 | 2.3e-4 |
| 6.52 | 380 | 2.7e-12 | 6.6e25 | 2.0e-5 | 5.4e-6 |

(Highest-R column: isothermal, Galactic pole, 0.6 GeV/cm^3. Columns 1.0-2.7e22 GeV/cm^2 across profiles, directions
and densities.)

## Information (not graded)
- **Towards the Galactic centre** (post-freeze, information only; the frozen directions were anticentre and pole):
  isothermal column 5.9-8.8e22 GeV/cm^2, R(E1) 0.43-0.65 in the notch, so about 1.5 short. Against a real sky (E2)
  that is about 6 short, and a uniform 589 nm glow would sit on top of the night sky's own sodium airglow line at the
  same wavelength.
- **A local population** (the "glowing object a mile away" question): a 1 km column at the bound gives R = 4e-19.
  To be seen it would need a lifetime of about 4 days (1 km) or 6 minutes (1 m). It would burn out at once and could
  not be a lasting component.
- Annihilation XX -> gamma gamma at the unitarity ceiling gives no usable limit: a medium at that cross-section
  would annihilate in about 1e-13 s.

## Reading
- A collisionless glowing medium is allowed by physics (two-photon decay). Seeing it with the eye is excluded
  everywhere that MUSE or Grin have looked, by factors of 100 to 1e10.
- The one weak spot is the sodium notch (4.12-4.27 eV, 581-602 nm). There only stellar bounds apply, and the halo's
  glow could reach a fifth of the eye's dark-adapted threshold, or two thirds towards the Galactic centre. Any
  spectrograph or imager free of a sodium laser, looking at a dwarf galaxy at 581-602 nm, would close it.
- Uncertainties: the MUSE values are figure reads (factor ~1.5); the threshold's photopic/scotopic conversion (factor
  1.2-1.4, taken in the eye's favour); the high local density was used. None of these is a factor 5.

## Controls
K1 lifetime formula vs Porras-Bedmar et al. 2024 Eq. 3: 5.0e-4 (line 0.01) PASS. K2 sky conversion 9.9e-4 PASS.
K3 isothermal columns vs closed form 1.4e-9 PASS. K4 bounds printed beside their sources (`pa16.out`). MUTATE (8 pi):
K1 0.875 FAIL as required, exit 1. Lean `PA16.lean` exit 0, `PA16_MUTATE.lean` exit 1.
