PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA17: close the sodium notch (criteria, frozen before any literature check, archive query or data number)

Owner, 2026-12-07, in chat: "make a lane to close the sodium notch". PA16 (result 3d2d5321bb local, pushed 6017a69078)
found the one place a collisionless glowing dark medium comes near the naked eye: m 4.12-4.27 eV (photons 581-602 nm),
where MUSE's adaptive-optics sodium laser blinds the published dwarf-galaxy searches and only the globular-cluster bound
(g < 4.7e-11 GeV^-1) applies; there the halo glow reaches R = 0.20 of the eye's absolute threshold. This lane puts a
spectroscopic bound across the notch. Kappa = 1/2 and 5.41 FITTED. Adopts nothing.

## Stage 0: record check (before any data)
A literature search for any published bound on g_agg (or a decaying-dark-matter line) covering 4.12-4.27 eV, 2023
onwards. If one exists and covers the whole notch: the lane grades PA16's notch with it (words below) and stops.
If not, or partly: Stage 1.

## Stage 1: archive data (downloads only after the owner approves named files and sizes in chat)
Spectra of dwarf spheroidal galaxies taken **without a sodium laser** (e.g. MUSE wide-field mode without AO, or any
other public optical IFU / multi-object spectra), from public archives. Frozen selection:
- systemic velocity |v_sys| >= 150 km/s, so the dark line (rest 581-602 nm) lands >= 3 A away from the night sky's
  own Na D airglow at 5890 / 5896 A for every mass in the notch where it would otherwise coincide;
- a published decay D-factor (integral of rho along the line of sight over the aperture) for the dwarf, from one
  stated compilation, used as given (inside Path A the medium's column is the dwarf's dark column);
- at least 30 min of on-source exposure in the notch's observed wavelength range.

## Method (frozen)
Per dwarf: stars masked from the data's own white-light image (sources > 3 sigma above the median spaxel), the
remaining spaxels inside the D-factor aperture summed; sky from the instrument's own sky frames or off-galaxy spaxels
as the archive pipeline provides. At each trial mass on a 0.002 eV grid across 4.10-4.29 eV, a Gaussian line at
lambda = (hc / (m/2)) (1 + v_sys / c), width from the instrument's line-spread function at that wavelength (measured
on sky lines in the same data), amplitude fitted with a local linear continuum over +-30 A; 95 % one-sided upper limit
from the fitted amplitude's error (Feldman-Cousins not used; Gaussian), converted to g with the D-factor and
Gamma = g^2 m^3 / (64 pi). Dwarfs combined by summing their likelihoods (Gaussian, independent).

## Words (on the combined bound, graded through PA16's own pipeline, unchanged)
- CLOSED: at every mass in 4.12-4.27 eV the new bound makes PA16's R(E1) <= 0.01 (on PA16's highest-R column).
- NARROWED: max R(E1) in the notch falls below 0.20 but not everywhere to 0.01.
- NOT CLOSED: no improvement over 4.7e-11 anywhere in the notch.
Beside it: the new g bound per mass, and PA16's word re-read with it (NOT VISIBLE by the new factor F).

## Controls
- C1 injection: a synthetic line at a known g (10x the expected limit) injected into the real stacked spectrum at
  three masses is recovered within 30 % and at > 5 sigma.
- C2 known answer: the same pipeline on the same data at 4.5 eV and 5.0 eV (outside the notch) gives a bound within a
  factor 3 of Todarello et al. 2023's (PA16 inputs) for any dwarf they share; if none is shared, within a factor 3 of
  the published bound scaled by D-factor and exposure.
- C3 line-spread: the fitted width of three sky lines within 50 A of the notch matches the archive LSF to 15 %.
A failed control -> GRADER FAILED.

## Mutation (separate outputs)
v_sys with the wrong sign: C1's injected line (placed with the true sign) must NOT be recovered at > 5 sigma.

## By-hand expectation (before any number)
Stage 0: a partial or no published closure. Stage 1: an hour of non-AO MUSE on one dwarf gives limits of order
1e-12 GeV^-1, so NARROWED to CLOSED. Low confidence on whether suitable non-AO data exist for high-velocity dwarfs.

## Lean
`decide` on integer instances of the printed bounds and R values against the word lines; a MUTATE file that must fail.

## Not covered (stated)
Masses outside the notch (PA16 stands there); D-factor systematics beyond the compilation's stated errors; a medium
that is not all of the dark column; the record's own theory (no photon coupling).
