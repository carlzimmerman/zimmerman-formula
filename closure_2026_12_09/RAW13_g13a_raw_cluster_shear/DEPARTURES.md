# RAW13 departures from FROZEN_CRITERIA.md

**D1, the fit dropped annuli that have no exposure.** Written before any fit number was seen.

- What happened: the first real fit crashed in the central reading, in its first tercile. One cluster,
  1eRASS J120358.5+012624 (z 0.41), sits at a tile edge, so its five inner annuli have zero exposure and zero model
  counts. The Poisson Newton step then computed 0 / 0, a NaN went into the summed likelihood, and the 1-sigma read failed.
- Numbers seen: none. The log holds only the header line (cluster counts, terciles, ARF file name) and the traceback.
  No d, s, sweep, X-COP or control value was computed or printed before the crash, so no first numbers exist to keep.
- The change, in `raw13_fit.py`: annuli with zero summed exposure are dropped for that object before the likelihood. The
  background annulus is always kept. The same applies in the X-COP fit. Objects that already had exposure in every
  annulus are unchanged.
- Separately, as coded and unchanged: one of the 326 clusters is skipped because it has no counts or no
  background-annulus exposure. So 325 of 326 enter the fit. `RESULT.md` names it.

**D2, archive file names.** The criteria named `em01_<tile>_...`. The archive uses `em01` (MPE) or `eb01` (MPE + IKI
ownership) by tile. The fetch reads the directory listing for the actual name. The data products are the same.

**D3, the K1 slope control failed. Written after the fit results were seen, and disclosed as such.**

- In the plant, d is recovered: +0.008 +- 0.010 against a true 0, and +0.108 +- 0.007 against a true +0.100. The
  outer slope is not recovered: s 4.50 and 4.20 against a true 2.777, at or near the grid edge. As frozen, K1 FAILS.
- A post-result diagnostic (`raw13_k1diag.py` and `.out`, not frozen) finds the cause:
  - Expected plant counts laid on the real backgrounds still give s 4.5.
  - A Poisson plant on a flat background gives s 2.925, close to 2.777.
  - The real null stack, counts over a flat background times the vignetted exposure, reads 1.38 / 1.09 / 1.02 / 0.98 /
    0.99 / 0.99 / 1.00 / 0.99 across the fit annuli.
  - So the real background departs from flat-times-vignetted-exposure at the 1 % level beyond R500. Excess counts in the
    smallest annuli add to that; the masks at random positions are thinner (see below). Cluster gas beyond R500 is about
    1 % of the background. **The outer slope is therefore background-systematics limited in this route. The gas
    normalisation d is not.**
- Under the frozen rule, a control failure makes the word NOT EVALUABLE. PRIMARY grades with s_M3, so its word is
  **NOT EVALUABLE**. The rule is kept as frozen.
- V1, our d with the record's slope 2.777, uses only the quantity K1 recovers. It is reported as the informative
  reading and labelled so; that labelling is a post-result choice.
- The random positions' point-source masks come from the union of the target cones (only within 0.7 deg of a target),
  so they are thinner than the targets' masks. This was as coded from the start, and it is disclosed here.

**D4, the K3 shear plant is cited from KLC1, as the criteria allow.** KLC1's plant machinery writes its grade caches
into KLC1's own folder and grades at the record's gas. Running it for this lane's prediction would need edits or writes
in another lane's folder. K3 is therefore KLC1's corrected plant: median |Z| 0.772 / 0.343 on 5 rotated realisations,
PASS. This lane does not change the shear chain. The plant tests that chain's linearity, and the planted amplitude
only scales it.
