# VKZ2: public edge-on HI cubes for a self-fitted HI flaring test. Stage 3 word: DEPENDS ON THE DISPERSION CORRECTION (both footings); stage 2's AQUAL PREFERRED holds only at the uncorrected line width

## Stage 3 (`RESULT_STAGE3.md`)

- **Set-up.** Criteria `VKZ2_STAGE3_CRITERIA.md` were pushed alone before any stage-3 number.
- **Recovery.** The gate holds at 5 of 5 with inclination-widened mocks. The fits recover the planted inclination from a
  start 2-4 deg off.
- **Errors.** Data-fitted error scales (f_h 4.6-57) replace the noise-only scatter.
- **Sample words.**
  - S_int (each galaxy's 25th-percentile sigma as cap): DEGENERATE (WITH OBLATE HALOS), Dmin_A -0.2 / -3.5.
  - S_ext (cap 8 km/s): DEGENERATE (NON-THERMAL PRESSURE), reading A -23.9 / -31.1 toward halos, reading B -1.3 / -2.8.
  - Caps of 7 and 9 km/s (sensitivity only): HALO PREFERRED.
- **Checks.** C4' is 12 of 12 in every reading and MUTATE passes. Lean: `VKZ2S3.lean` exits 0 and `VKZ2S3_MUTATE.lean`
  exits 1.

## Stage 2 (superseded on the sigma question by stage 3)

- **Set-up.** Criteria `VKZ2_STAGE2_CRITERIA.md` and departures D1-D4 were committed before any fit. The data manifest
  is `VKZ2_STAGE2_DATA_MANIFEST.md`.
- **Gate: 5 of 5 galaxies pass mock recovery.** Resolved rings: NGC 891 9, UGC 4278 9, UGC 8286 10, UGC 8550 9,
  UGC 1281 6 (dirty beam). The strict A6 reading gives 4.
- **Power.** C4 recovers both planted answers in 6 of 6 realizations.
- **Words.**
  - Sample, both footings: AQUAL PREFERRED.
  - Per galaxy, canonical: AQUAL PREFERRED x 4, and UGC 1281 DEGENERATE (NON-THERMAL PRESSURE).
  - Per galaxy, alt: AQUAL PREFERRED x 3, UGC 4278 DEGENERATE (NON-THERMAL PRESSURE), and UGC 1281 DEGENERATE (WITH
    OBLATE HALOS).
  - The best halo is always the flattest, q = 0.5.
- **Flag on every row: NEITHER DESCRIBES THE DATA.** chi2/N is 10-9000, because the mock-recovery errors measure noise,
  not model error. With errors scaled post-result, the sample still reads Dmin 23.6 canonical and 22.9 alt; leaving
  out any one galaxy gives at least 10.2.
- **Checks.** MUTATE passes. Lean: `VKZ2S2.lean` exits 0 and `VKZ2S2_MUTATE.lean` exits 1.
- **Expectation.** The stated guess (NOT EVALUABLE, or HALO PREFERRED) was wrong.

## Stage 1

kappa = 1/2 FITTED. Form B, rule 6 and P9 stay ADOPTED. Adopts nothing. Stage 1 is an availability audit only: no
fit, no thickness, no K_z.

- Criteria: `VKZ2_STAGE1_CRITERIA.md`, committed alone and pushed before any archive query.
- Result, table and stage-2 proposal: `RESULT.md`.

## In short

- **The outside claim, partly true.** HALOGAS DR1 is public on Zenodo (DOI 10.5281/zenodo.3715549) and holds NGC 891,
  4244, 4565 and 5023, but NOT NGC 4013.
- **What counts.** All A1-A6 hold for 4 HALOGAS galaxies: NGC 891, IC 2233 (UGC 4278), NGC 5023 (UGC 8286) and
  NGC 5229 (UGC 8550). Three of these are SPARC galaxies under their UGC names. The beam along the minor axis is
  0.45-0.78 kpc.
- **The fifth.** UGC 1281 comes from the Apertif DR1 archive. It is a public but UNCLEANED cube; its measured
  dirty-beam main lobe is 27.6" x 14.6", so b_z <= 0.71 kpc. The galaxy is detected at S/N 18.
- **What does not count.**
  - NGC 4244 and NGC 4565 are well resolved but are not in SPARC (A5).
  - NGC 5907's public cube has 20.6 km/s channels (A4) and a MARGINAL beam.
- **Count: 5 against the gate of 5.** If the full 8.5 GB Apertif beam cube is counted in UGC 1281's data set, the
  count is 4 and the word is NOT EVALUABLE. The search is a lower bound: CDS and HyperLEDA were refusing queries,
  and WHISP has no live download route.
- **Tools.** 3DBarolo 1.8 has a prebuilt macOS ARM binary. pyBBarolo is source-only and needs FFTW, cfitsio and
  wcslib. TiRiFiC is built from source.
- **Stage 2 estimate.** About 2-4 GB of data and about 10-30 CPU-hours. Mock-injection recovery decides whether the
  dwarfs' thin HI layers are resolved well enough to give the test power.

Lean: `VKZ2.lean` exit 0; `VKZ2_MUTATE.lean` exit 1 (`VKZ2_lean.out`, `VKZ2_MUTATE_lean.out`).
