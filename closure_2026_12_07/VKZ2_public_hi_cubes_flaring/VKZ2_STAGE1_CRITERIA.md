# VKZ2 stage 1 frozen criteria: are there >= 5 public edge-on HI cubes good enough to fit h_HI(R) and sigma_HI(R) ourselves? (committed alone, before any archive is queried)

kappa = 1/2 FITTED. Form B, rule 6 and P9 stay ADOPTED. Adopts nothing. A GR halo in any later stage is a
comparison model only (no-particle rule; LFL1-type like-for-like rival), never adopted.

## Why this lane

VKZ1 (criteria c2d636d9cb) stopped at NOT EVALUABLE: 1 galaxy (NGC 5907) of the 5 its gate needs had a published
GEOMETRIC h_HI(R) plus an independently measured sigma_HI in machine-readable form. VKZ1's route 3 is to fit public
edge-on HI cubes ourselves with thickness and dispersion both free. An outside model claims HALOGAS edge-on cubes
(NGC 4244, NGC 5023, NGC 4565, NGC 4013, NGC 891) are publicly archived as FITS. That claim is UNVERIFIED and is
checked here against the archives' own listings. Stage 1 is availability and feasibility only: no fit, no K_z.

## Candidates (fixed before any query)

1. The five claimed: NGC 4244, NGC 5023, NGC 4565, NGC 4013, NGC 891.
2. VKZ1's named candidates: NGC 5907, NGC 4157, NGC 4217, UGC 7321, IC 2233, IC 2531, ESO 274-G001, IC 5249,
   NGC 973, UGC 4277, NGC 5529, FGC 1440, IC 5052.
3. Every SPARC galaxy with catalogued inclination >= 85 deg (SPARC_Lelli2016c.mrt, read after this commit).
4. Any further edge-on (i >= 85 deg) galaxy with a public cube found in the archives searched (HALOGAS / ASTRON
   VO, WHISP, VLA archive image products, THINGS/LITTLE THINGS, MeerKAT/MHONGOOSE, WALLABY/CASDA, and others met on
   the way). Such a galaxy is listed but never needed to be searched for exhaustively; the word is a lower bound on
   availability if the search is incomplete, and the README says so.

## AVAILABLE: all of A1-A6

- **A1 public cube.** An HI spectral-line data cube in FITS, downloadable now (no proprietary period, no "on
  request"; a free archive registration is allowed and stated), confirmed by the ARCHIVE'S OWN LISTING (a web page,
  file index, VO / TAP query, or HTTP HEAD on the file): URL, file name(s) and size recorded. A paper saying "data
  available" does not count. Raw visibilities only (no image cube) do NOT count at stage 1 (they would need
  imaging; listed as "visibilities only").
- **A2 vertical resolution.** The beam FWHM measured ALONG THE GALAXY'S MINOR AXIS,
  b_z = D x theta_z with theta_z = bmaj bmin / sqrt((bmin cos dphi)^2 + (bmaj sin dphi)^2),
  dphi = (galaxy PA + 90 deg) - beam PA (bmaj if either PA is unknown), D the SPARC distance or else a cited
  distance, must satisfy **b_z <= 1.0 kpc**. The 1.0 kpc line is the expected outer-disc HI scale height at the
  flaring radii (NGC 5907 GEOMETRIC 0.5 -> 1.6 kpc from R = 4 to 33 kpc, Allaert+2015; Milky Way ~1 kpc near
  R ~ 20 kpc). If the archive holds several resolutions, the best one with a usable noise counts. 1.0 < b_z <= 2.0
  kpc is recorded as MARGINAL and does NOT count.
- **A3 inclination.** i >= 85 deg from SPARC or a cited kinematic / photometric fit.
- **A4 channel width.** Channel width (after any stated smoothing) <= 10 km/s, so a sigma_HI of 7-13 km/s is
  measurable from the line shape. (Added by this lane beyond the brief: sigma free is the point of the route.)
- **A5 rotation curve and baryons.** SPARC rotmod (Vobs, Vgas, Vdisk, Vbul) or a cited machine-readable table of
  the rotation curve plus stellar and HI surface densities.
- **A6 handleable size.** Single cube file (or the set needed for one galaxy) <= 4 GB. Cubes are never committed:
  any download goes to a cache outside git (scratch), at most ONE small cube, only to confirm a header.

For each candidate the table records: archive, URL, file name(s), size, beam (bmaj, bmin, PA), channel width,
noise (rms per channel, as stated by the archive or survey paper), D, i, galaxy PA, b_z, SPARC membership, and the
A1-A6 ticks. Values taken from a survey paper rather than the archive listing are marked so.

## Gate and word

- **N_AVAILABLE >= 5 -> stage 2 CAN BE PROPOSED** (not opened here): a TiRiFiC- or 3DBarolo-type fit with h_HI(R)
  and sigma_HI(R) free, then the K_z comparison with Neon's guardrails (an effective-sigma nuisance for non-thermal
  pressure; oblate GR halos q = 0.5-0.7 in the power test), its own criteria frozen and committed alone first.
- **N_AVAILABLE < 5 -> NOT EVALUABLE** for this route, with per-candidate what is missing and what would fix it.
- Controls: the claimed five are each checked (a claim that fails is reported as failed, with the archive's own
  evidence). One known-public cube (any archive) is used as a positive control of the method: if the method cannot
  confirm a cube the survey paper says is public, the method is fixed before any count is read.
- Lean: a `decide` on N_AVAILABLE against 5 reproduces the word; a MUTATE twin (the count moved across the line)
  must FAIL to build.

## Tooling check (feasibility, not a criterion)

Report whether 3DBarolo (pip `pyBBarolo`) or TiRiFiC is installable here, by package metadata / dry run only; no
heavy install.

## Not done at stage 1

No fit, no thickness, no sigma, no K_z, no grade. Stage 2 gets its own frozen criteria before any number.
