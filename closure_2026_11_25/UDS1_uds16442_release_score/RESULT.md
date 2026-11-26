# UDS1 RESULT: UDS16442 (U4-16442), ALMA CO(3-2), public 2026-11-25. DETECTED; kinematics scored; NOT DISTINCTIVE

Scored 2026-11-25 23:0x EST with the AC1 harness (frozen 57d3ac6b64, addenda G1, G2) under `FROZEN_CRITERIA.md`, sealed in
`SEAL.md` (sha256 e84ca837...) before any pixel was read. Owner approval to stream: `OWNER_APPROVAL_2026-11-25_STREAM.md`.
No deposited prediction exists for this galaxy (criteria section 0). kappa = 1/2 FITTED; one disc excludes no model; not
theory closed. Nothing here says the data favour the framework.

## Provenance
spw27 pbcor cube streamed in full: 35,458,591,680 bytes (equal to the listing), source sha256 2625f861...de29, 4320 x 4320 x
475; cutout box [1909, 2411, 1909, 2411] (square, not clipped). Cutout kept outside the repo
(`_external_data/alma_release_2026_11_25/`).

## Words, by the frozen rules
1. **Detection: PASS.** G1-3D S/N 49.2, S 1.455 Jy km/s, line z 2.21664 (Tadaki z_CO 2.217 +- 0.003). The frozen moment-0 G1
   also passes (S/N 60.0, offset 0.075").
2. **MUTATE (+1000 km/s): bites.** G1-3D S/N 0.79, FAIL, exit 1. The detection is diagnostic.
3. **Flux check: FLAG.** Measured / published 2.08 (3D mask 1.455; moment-0 mask 1.384; 1" aperture 1.882 +- 0.252 Jy km/s)
   against Tadaki's Sersic-model 0.70 +- 0.08. Outside 30 %. Not traced: Tadaki's flux is a model flux from programme
   2021.1.01291.S at coarser resolution; continuum handling and line identification were not re-checked here.
4. **Kinematics: scored on both inclination branches** (the first valid fit of this harness on a real cube): all three
   starts agree (spread 0.00), nothing at a bound, chi^2/N 1.035.
   - i 66.5 (moment-0 q 0.439): V_c(3 kpc) **P-B 472 +- 11, P0 224 +- 9** km/s.
   - i 62.1 (Tadaki q4.4 0.50): V_c(3 kpc) **P-B 471 +- 11, P0 226 +- 10** km/s.
   - sigma0 about 150 km/s with the harness's beam-smearing WARNING (beam 0.9 kpc against R_d 0.79 kpc): P-B (the
     pressure-corrected speed) can be inflated; the two pressure branches differ by a factor of two.
5. **Score (alpha_CO required at 3 kpc, log M* 11.22):**
   - P-B, extended stars (S2): CONSISTENT under every law, Newton included: alpha_req 2.16-2.20 (flat, F-DESI), 1.87-1.89
     (R-H, a0 proportional to H(z)), 2.31-2.33 (Newton).
   - P-B, compact stars (S1): FLOOR (stars alone suffice), class CONSISTENT within errors, under every law.
   - P0, both shapes: FLOOR under every law, Newton included (the stars alone exceed 225 km/s at 3 kpc).
   - **Flat vs R-H: not separated** on any branch.
6. **C1 injections:** V_c 300 recovered 303 +- 5, 430 recovered 435 +- 7, both within 15 %.

## What it means
- The galaxy is strongly detected at the right redshift, and the control bites.
- Every law, Newton included, reads the same on every branch, as section 3.6 of the criteria declared in advance: this
  galaxy at 3 kpc is dominated by its stars, so it tests its mass budget, not gravity and not a0(z).
- The answer depends on the pressure correction (472 against 225 km/s), which the beam does not resolve: P-B needs about
  twice the catalogue gas (alpha_CO about 2), P0 needs less mass than the catalogue stars.
- The flux is twice Tadaki's; until that is traced, the gas mass that enters alpha_req is uncertain by the same factor.

## Files
`release/ac1_score_RELEASE.out/.json`, `release/ac1_score_RELEASE_MUTATE.out/.json`, `UDS16442_spw27_cut.provenance.json`,
`uds1_score.py`, `FROZEN_CRITERIA.md`, `SEAL.md`, `OWNER_APPROVAL_2026-11-25_STREAM.md`.
