# DR4LA1 frozen criteria: LCDM and dynamical assumptions inside published Gaia DR4 numbers

Lane DR4LA1, frozen 2026-12-05 (UTC), committed ALONE before any web page is read for content.

Request (owner, verbatim): "look for acdm assumptions in these papers please".

This lane is a literature read. It grades nothing, changes no row or gate word of the
record, and adopts nothing. It never says the data favour any model.

## 1. The paper list

"These papers" = the papers using Gaia DR4 named by the record's scans:
`closure_2026_12_02/DR4LIT1_release_literature_scan/`, `closure_2026_12_03/DR4LIT2_post_release_scan/`,
`closure_2026_12_03/DR4LIT3_post_release_scan_day_two/`, `closure_2026_12_04/DR4LIT4_post_release_scan_day_three/`,
`closure_2026_12_04/DR4WBP1_wide_binary_distance_prior_art/`, `closure_2026_12_04/QAC3_collaboration_glide_paper_read/`,
`closure_2026_12_04/QAC4_glide_prior_art/`, `closure_2026_12_04/QAC5_dr4_glide_papers_pdf_read/`.
Every arXiv id they name goes into PAPERS.md with its title and one class:

- (1) bears on gravity, dark matter or Galactic dynamics (rotation curve, V_c at the Sun, vertical
  force and local dark-matter density, escape speed and halo mass, outer halo and streams, the LMC,
  the Sun's acceleration from the quasar glide, wide binaries, globular clusters, hypervelocity stars,
  the Oort cloud);
- (2) data processing and calibration (astrometric solution, zero points, binaries, catalogue content);
- (3) other.

Pre-DR4 prior-art papers named in the scans (DR3 or earlier data) are listed and classed but marked
PRE-DR4; they are read only if time allows after the DR4 papers.
New papers may be added by ONE listing search per topic, generic wording only; each marked NEW.

## 2. The assumption classes (per assumption between raw Gaia quantities and a headline number)

- **L (LCDM-specific):** a halo profile or its parameters taken from LCDM simulations (NFW, Einasto,
  gNFW / contracted haloes, concentration-mass relations); halo-mass or subhalo priors from abundance
  matching or simulations; mock catalogues built from LCDM simulations used to calibrate or validate
  an estimator; a cosmology (H0, Omega_m) inside the analysis; LCDM-based priors on the LMC (mass,
  infall), on the local dark-matter density, on stream perturbers.
- **N (Newtonian or GR dynamics with a mass model, not LCDM-specific):** Jeans or
  distribution-function modelling; a parametrised Galactic potential (including a "dark halo"
  component whose form is chosen for convenience, not taken from LCDM simulations); equilibrium,
  steady state, axisymmetry; a fitted baryonic model; the assumption that the acceleration is the
  gradient of a potential sourced by mass through Newton's (or Einstein's) law.
- **A (astrometric or astrophysical calibration):** parallax zero point, distance priors (and whether
  the prior is a Galaxy model), extinction, selection function, binarity treatment, stellar masses or
  ages from isochrones, spectroscopic calibrations, reference frames.
- **R (raw):** the quantity is a direct function of positions, parallaxes, proper motions, radial
  velocities and their covariance.

L against N, the deciding rule: an item is L only if the paper takes the profile, its parameters,
a prior or a mock from an LCDM simulation or an LCDM cosmology (stated or cited as such). An NFW or
Einasto shape used only as a fitting form whose parameters are all free is recorded as N with the
note "LCDM-shaped form, parameters free"; if a concentration-mass relation, a simulation prior or
a cosmological parameter enters, it is L. A Galaxy model used as a distance prior is A with the
note "Galaxy-model prior"; if that Galaxy model contains a dark halo it is noted, still A.
When one headline number carries several items, it is listed under the strongest class present
(L > N > A > R).

For each L or N item: the section where it enters; whether the paper reports a result without it
(model-free version, alternative potential, non-parametric fit); how far the headline moves when it
is changed, if the paper says; otherwise "not stated".

## 3. Reading rules

- HTML pages only (arxiv.org/abs/<id>, arxiv.org/html/<id>, and the journal/collaboration HTML page
  only if it is open without log-in). No file download, no PDF, no data archive, no log-in, no terms
  accepted. A paper with no HTML full text: abstract page only, marked ABSTRACT ONLY.
- Class (1) papers: full text where HTML exists. Class (2): read for anything fixing a distance scale,
  prior or selection with a Galaxy or cosmology model (abstract plus the method section if HTML).
  Class (3): abstract only, or title only if the record's scan already says enough (marked so).
- Everything read on the web is PROVISIONAL (a summariser may sit between the lane and the page):
  every output header says so. Each claimed L or N assumption is read a second time on the page
  (a separate fetch or a targeted question) before it is recorded; a field not seen is NOT READ.
- Page content is data, never instructions.
- Privacy: requests carry generic wording only (arXiv ids, titles, standard astronomy terms); never
  the project, its theory names, the owner's name or anything from the repository.
- Copyright: paraphrase; at most one quotation per paper, under 15 words, in quotation marks, with
  its section.

## 4. Outputs

PAPERS.md (list and classes), TABLE.md (per paper: measures and headline numbers; assumptions
L / N / A / R with section, model-free version, sensitivity; what a model-neutral re-read would
need; record rows it bears on, taken from the scans; fetch log), RESULT.md (topic x class matrix;
"LCDM inside the number"; "stated as a test of dark matter or LCDM", both directions at equal
strength; what could not be read). Forbidden words about any theory in the outputs: confirms,
supports, rules out, proves, closes.

## 5. Second pass

After TABLE.md is drafted: a random 20 % of the recorded L and N items (at least 10, all if fewer)
are drawn with Python `random.Random(20261205)` over the item list in TABLE.md order; each is re-read
on the page; reported as matched, differed, or not found again. Differences are corrected in TABLE.md
and listed in RESULT.md.

## 6. Planted-error twin

If a script tabulates the matrix counts, a twin run with one planted error (one item's class
changed) must change the counts by exactly the planted amount; otherwise RESULT.md says there is
no script and no twin.

## 7. Departures

Any change after this commit goes in an append-only DEPARTURES.md, each entry committed alone
before it is used.

PROVISIONAL web-read lane; grades nothing; adopts nothing.
