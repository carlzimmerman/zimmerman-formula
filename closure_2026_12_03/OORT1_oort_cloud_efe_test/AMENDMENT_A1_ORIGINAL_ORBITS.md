# OORT1 Amendment A1 (2026-12-03): a catalogue of original orbits

Committed alone, BEFORE any data file of the new catalogue is downloaded or opened. Authorised by
`closure_2026_12_03/OWNER_DECISION_2026-12-03_OORT1_SECOND_FETCH_ORIGINAL_ORBITS.md` (owner: "Yes, fetch it"). The frozen
statistic V, its ecliptic-latitude conditioning, the predictions (templates `runs/tpl_*.npz`, MANIFEST unchanged), the
words, the thresholds (C_MAX = 0.40, power gate 0.5 at 3 sigma) and the twins do NOT change. kappa = 1/2 and 5.41
FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing. No registered Gaia DR4 word changes.

## Disclosure

The information-only look on the first table (JPL SBDB, 81 comets, barycentric-proxy sample) has been seen:
V = +0.0096 +- 0.0334, 2.7 sigma below Newton's full value, 0.2 sigma from the unscreened law (`RESULT.md`, e666a41279).
The new sample overlaps that one in part (large-q long-period comets), so the two are not independent.

## Locating the catalogue (what was read, no data rows)

- The primary CDS VizieR service and the CDS archive returned "page unavailable" (404) for every search and catalogue page
  tried on 2026-12-03 about 20:20 UTC; the host of the CODE catalogue (Warsaw group's own site) did not answer (timeouts).
- The CfA VizieR mirror (`vizier.cfa.harvard.edu`) answered. Its catalogue listing for the author keyword "Krolikowska"
  (metadata only) gives four catalogues; two carry original orbits:
  - J/A+A/567/A126, "Warsaw Catalogue of cometary orbits (Krolikowska, 2014)": 119 near-parabolic comets of all
    perihelion distances (quality table 135 rows, original barycentric orbits 128 rows, several models per comet).
  - **J/MNRAS/472/4634, "Large perihelion dist. Oort spike comets (Krolikowska+, 2017)"**: 100 near-parabolic comets
    with large perihelion distance; table A1 (designation, osculating q, data arcs, model GR/NG, quality Q*GR, Q*NG and
    the new quality class Qlnew), table C1 ("barycentric orbital elements of original orbits": T, q, e, omega, Omega, i
    (J2000) with uncertainties, and the original 1/a with its uncertainty).
- No catalogue of "several hundred" Oort-spike comets with original orbits was found on the host that answered; none
  is substituted.

**Chosen: J/MNRAS/472/4634** (tables A1 and C1, the one catalogue served as two tables). Why: every comet is a
large-perihelion (q above about 3 AU) Oort-spike comet, so non-gravitational and planetary effects on 1/a are small and
the "dynamically new" cut is the catalogue's own original 1/a; the 2014 catalogue is larger in rows but mixes in small-q
and dynamically old comets, the main confounder. One catalogue only.

## The sample (replaces cuts 2-5 of section 3 for this catalogue)

- One row per comet from table C1 (if a comet has several models the one flagged in A1 as the preferred solution; if
  none is flagged, the first listed).
- **Dynamically new:** original 1/a (table C1, column 1/a, in units of 1e-6 AU^-1 per the catalogue's convention;
  PROVISIONAL, checked on opening by its range) in [-200, +100) x 1e-6 AU^-1, the same window as the frozen proxy.
- **Quality, primary:** Qlnew in classes 1a+, 1a, 1b, 2a (the better half of the catalogue's scale; PROVISIONAL reading
  of the scale). Sensitivity, reported with no word: all classes; classes 1a+/1a only; and the strict spike 1/a in
  [0, +50) x 1e-6.
- Aphelion direction: minus the perihelion direction from the ORIGINAL barycentric (i, Omega, omega), J2000 ecliptic,
  two independent paths. Selection correction unchanged (V conditions on ecliptic latitude).

## Expected N and power

The catalogue lists 100 comets; with the quality cut, expected N about 70-100. From the committed forecast
(`oort1_forecast.out`): at N = 100 the predictions are seen at 3 sigma in 0.10-0.18 of mocks; less at smaller N.
**The frozen gate (at least 0.5) is not met at the expected N. Unless the power gate run at the actual N says otherwise,
the registered word stays NO POWER on both footings and the run is again information only.** The power gate is run as
frozen at the actual N (1,000 unscreened mocks per footing, seed 20261204).

What the original orbits do buy: the contamination caveat can be addressed directly. Every kept comet is dynamically
new by its own original 1/a, so isotropic old-comet contamination is small; the look will report V against the cut's
strictness and the quality class, and re-run the all-isotropic confounder at this N.

## Download (after this commit)

`https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/MNRAS/472/4634/tablea1&-out.all&-out.max=unlimited` and the
same for `tablec1`: anonymous, generic client name, into the new folder `_external_data/oort1_comets_original/` (out of
git), URL, date, size and sha256 logged in `FETCH_LOG.md`. Parsed with `python3 -I`; nothing executed.
