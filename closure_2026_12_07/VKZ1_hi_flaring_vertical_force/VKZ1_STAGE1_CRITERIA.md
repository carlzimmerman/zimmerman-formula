# VKZ1 stage 1 frozen criteria: data audit for an HI-flaring K_z test (committed alone, before any audit result)

kappa = 1/2 FITTED. Form B, rule 6 and P9 stay ADOPTED. Adopts nothing. The GR halo in later stages is a
comparison model only (no-particle rule; as LFL1's like-for-like rival), never adopted.

## Question of the lane

Do gas-rich discs' measured HI thickness and flaring prefer the vertical restoring force K_z(R, z) of the record's
exact field (AQUAL, form B's static limit inside R_3, which builds a phantom disc coplanar with the baryons), or that
of a GR dark halo fitted to the same rotation curve? (Neon's proposed separator: same V_rot, different K_z.)

Nearest record line: CFG574 (Milky Way, Kalberla & Dedes 2008 flaring). NOT DIAGNOSTIC: with sigma_HI free every
model reproduces the flaring SHAPE; models differ only in the sigma_HI they need. So this lane requires an
independently measured sigma_HI per galaxy; a flaring curve without its own dispersion does not count.

## Stage 1: what makes a galaxy USABLE (all of U1-U5)

- **U1 measured thickness.** A published HI vertical thickness h_HI(R) (scale height, HWHM, FWHM or exponential /
  sech^2 / Gaussian scale, convention stated) at >= 3 radii, or a fitted flaring law with its radial range, obtained
  from the data by modelling the observed HI cube or maps (edge-on or near edge-on, i >= 80 deg, or a disc-thickness
  method that does not assume a potential).
  - EXCLUDED as circular: scale heights COMPUTED from hydrostatic equilibrium in an assumed potential (for example
    the model curves of Bacchini et al. 2019 or Patra's hydrostatic solutions). They are predictions, not data.
- **U2 measured dispersion.** sigma_HI for the same galaxy from the same or another HI data set (per radius or a
  stated constant with the radial range it applies to). A dispersion that is only ASSUMED or tuned to fit the
  thickness does not count.
- **U3 rotation curve.** An HI (or HI + optical) rotation curve over the flaring radii: the SPARC rotmod file, or a
  published table.
- **U4 baryons.** A stellar surface-density profile (photometry plus a stated M/L convention, or SPARC Vdisk/Vbul)
  and an HI surface-density profile (or SPARC Vgas) over the flaring radii.
- **U5 machine-readable numbers.** U1 and U2 values come from tables, text or VizieR/CDS files. Values only shown in
  figures are listed as "FIGURE ONLY" (would need digitization; an owner decision) and do NOT count toward the
  threshold.

## Threshold and word

- **>= 5 usable galaxies -> stage 2 proceeds** (its criteria frozen and committed alone before any K_z number).
- **< 5 usable -> NOT EVALUABLE** for the lane as posed. The report then lists, per candidate, what is missing and
  what would decide it (data set, measurement, or owner go on figure digitization). No stage 2 or 3 numbers.
- The audit records, per candidate: source (bibcode / arXiv), what is measured, convention, radial range, errors,
  sigma_HI source, inclination, SPARC membership, and the U1-U5 tick boxes.

## Provenance

- Only small public tables are downloaded (size stated first if over ~5 MB), each in its own folder with URL,
  date and sha256 recorded. No home paths, no personal refs.
- Literature look-ups may use a subagent; every counted value is re-checked against the source text or table by
  this lane before it counts.

## Not done at stage 1

No K_z, no hydrostatic solve, no grade. Stage 2 (machinery and controls) and stage 3 (statistic, power check,
words AQUAL PREFERRED / GR HALO PREFERRED / NOT DISTINGUISHED per footing, MUTATE, Lean) get their own frozen
criteria committed alone before their numbers.
