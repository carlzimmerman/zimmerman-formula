# WBC6 — decoy, epoch and novelty checks on the clean WBC2/WBC3 companion candidates: FROZEN CRITERIA

Frozen 2026-12-17, before any WBC6 result was computed. Committed alone.

**Why.** WBC2 and WBC3 (closure_2026_12_16) reported uncatalogued "clean" co-moving third stars but
ran no frozen criteria, no decoy control and no epoch check. WBC6 applies WBC5's claim rules
(closure_2026_12_17/WBC5_more_companions/FROZEN_CRITERIA.md sections 3-6) to them. Lane id WBC6
(WBC1-WBC5 exist).

## Targets (fixed list, six stars)

| label | wave | pair_id | C (Gaia DR4) |
|---|---|---|---|
| w2_c10_994 | WBC2 | c10 994 | 6798197072173560320 |
| w2_c02_89 | WBC2 | c02 89 | 1363126412484710656 |
| w3_ch03_346 | WBC3 | ch03 346 | 1683531286297878528 |
| w3_ch09_80 | WBC3 | ch09 80 | 5641219336032982144 |
| w3_ch09_567 | WBC3 | ch09 567 | 5929389823190005504 |
| w3_ch09_973 | WBC3 | ch09 973 | 6175059719104616064 |

Not included: w7 c04-644 (C is itself a DR4 two-body orbit), the flagged WBC2 rows, and WBC4 (no
clean uncatalogued row). Inputs: the WBC2/WBC3 cone FITS of chunks c10, c02, ch03, ch09 and their
pair lists / stage-A npz (scratch, set by WBC_WORK), screen definitions of
`closure_2026_12_16/WBC2_wave7A_companion_sweep/wbc2_screen.py` unchanged (cut-13 literal or
orbit-aware vs the nearer component, G < 22, dpar < 3, masses from mass_of_MG, bound = v_rel < v_esc).

## 1. Decoy control (WBC5 section 4)

For every cone in the four chunks, re-run the screen with the nearer-component proper motion shifted
by a tangential 10 and 20 km/s in +RA, -RA, +Dec, -Dec (8 decoys; positions and parallaxes
unchanged), then apply DR4 reliability (in_gaia_source, quality_flag = 0, unreliable_astrometry =
False; ESA TAP all_source_astrometry) and bound. Report per chunk and pooled: reliable+bound decoy
matches per cone, and the same at claim-grade quality Q. Per target: the number of decoy matches in
its own cone (all 8 decoys) and the expected chance count for its wave = rate x number of cones in
that wave (13,413 for WBC2, 10,000 for WBC3).

## 2. Quality Q (WBC5 section 3)

R plus for C: ruwe <= 1.4, ipd_frac_multi_peak <= 5, parallax_over_error >= 5, and no DR4 NSS
resolved pair linking C with a star other than A/B. Values from ESA TAP, fetched fresh.

## 3. Epoch / imaging check (WBC5 section 6)

- Gaia DR3 and DR2 position of C (DR4 dr3_neighbourhood, DR3 dr2_neighbourhood); residual against the
  DR4 position propagated with the DR4 proper motion, and against zero motion. DR3 is noted as not
  independent of DR4.
- Dec > -30 deg: Pan-STARRS DR2 mean object (MAST) within 1" of the DR4 position propagated to the PS1
  mean epoch. Consistent = residual vs DR4 PM < 0.2", and, when |mu| x (2017.5 - epoch) > 0.3",
  smaller than the zero-motion residual.
- Dec < -30 deg (outside PS1): try the Legacy Surveys DR10 tractor catalogue (NOIRLab Data Lab TAP)
  with the same test at its reference epoch; if not reachable, recorded FAILED (not passed).

## 4. Novelty (WBC5 section 5)

Run `closure_2026_12_17/WBC5_more_companions/WBC5_novelty.py` unchanged (WDS, SUPERWIDE, ER21, ER18,
Tian+2020, SIMBAD, DR4 NSS, skydex). A FAILED lookup is never a "no match". Also: C not in any
WBC1/WBC4/WBC5 file of this repository.

## 5. Outcome per target

- **Survives (strong candidate):** R, Q, bound, own-cone decoy matches = 0, epoch/imaging check
  consistent (and not FAILED), every novelty lookup NO_MATCH with none FAILED.
- **Candidate (not claimed):** fails any of the above or any check FAILED.
- **Catalogued:** any novelty MATCH.

No star is called a discovery in this lane: projected separation and 2-D velocity only, no radial
velocity, photometric masses (faint stars clipped at >= ~0.23 Msun, which makes the bound test
lenient). Information only; adopts nothing; changes no gate word.
