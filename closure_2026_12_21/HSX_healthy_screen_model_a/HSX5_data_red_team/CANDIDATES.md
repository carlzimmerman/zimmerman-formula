# HSX5 CANDIDATES: data red team of model A's 30 pc switch and of the field value (written before any HSX5 number)

Lane HSX5 of `../FROZEN_CRITERIA.md` (section 4 fixes the lines and words and binds this lane). Information only: adopts
nothing, moves no gate word. kappa = 1/2, 5.41 and L* FITTED; model A's lengths, switch and smoothing FITTED or CHOSEN as SHO31
counts them. Footings (canonical a0 9.3603e-11, alt 1.1312e-10) never pooled. The SHO lanes are read only; their code is
copied into this folder, never edited.

## Not blind (read before this file)

SHO31 RESULT, LEAD_NOTE_field, `sho31.py`, `sho31.out` (cluster and dwarf rows, Pal 3 1.70 +- 0.34 measured, law 1.96,
model A 0.97; chi2 Pal 3 + Crater + Pyxis law 3.2 / 4.2, model A 8.9 / 8.4; keys X: Crater 0.0040, Pal 4 0.0078, Pal 3
0.0087, Pyxis 0.0516 canonical), `sho31_g2*.out` (G2 at 1.778 / 1.90 / 2.32 against the band held fixed), SHO25 RESULT,
P4R1 RESULT and cells, PAL1's likelihood code, RB2's RESULT, the band solver's source
(`prep_2026/gaia_dr4_prep/aqual_efe_full_solve_2026.py`). No HSX5 number has been computed.

## Plan

**Q3(a) clusters.** Copy SHO31's extended-body code (own filter, `pull`, Plummer, PAL1's `jeans_t` and Milky Way field
`g_of`, exec'd read-only) into `hsx5_clusters.py`. Objects: Pal 3 (1 bin), Crater (1 bin), Pyxis (2 bins); inputs from
Baumgardt's tables on disk (traced to the source papers in SOURCES.md; literature read on the web, no data fetched).
- Statistic 1 (the record's, SHO31): chi2 = sum over the 4 bins of log10(measured/predicted)^2 / w^2,
  w^2 = (err/sigma/ln10)^2 + 0.075^2; p from chi2 with 4 dof. Also each object alone (1 or 2 dof).
- Statistic 2 (the record's Pal 4 likelihood, PAL1/P4R1): Monte Carlo sigma-hat with the per-star error calibrated to the
  published error, unseen binaries (CFG334 generator, f_b 0.3 central, 0.5 justified; DM91 / R10 periods), Ups prior
  integrated; two-sided p per bin; the bins combined by Fisher's method (p of -2 sum ln p_i with 2k dof).
- Readings: central (Ups 1.6, 0.15 dex; E_mid; catalogue distance; isotropic; s = 1; f_b 0.3 in statistic 2).
- Justified corners (each factor alone, then all at their most model-A-friendly level together):
  Ups 1.6 -> 2.2 (top of old metal-poor SPS with remnants) and each cluster's own catalogue dynamical M/L (printed; it is a
  Newtonian fit, so marked circular); distance +-1 sigma (catalogue); field E_lo / E_hi; binaries f_b 0.5 and the R10
  periods (statistic 2 only; statistic 1 has no binary term, so its binary corner is the published sigma reduced by the
  median binary inflation that the CFG334 generator gives for that N and sigma); tracer segregation s = 1.3;
  radial anisotropy beta = +0.3 printed as information (not in PAL1's Jeans; computed by an own anisotropic Jeans step)
  and graded only if the code check passes.
- Stress readings (reported, not justified): membership (drop the star that the source flags as uncertain, where the
  source names one), tides.
- Scan over the Pal 4-passing switch: l_hi 30, 40, 50, 60 pc x X_c in the canonical 0.049-0.280 / alt 0.038-0.216 ranges.
- Separation test: list X, size, sigma, internal acceleration for Pal 4, Pal 3, Crater, Pyxis (and Pal 14 as information).
  If Pal 4's X lies between Crater's and Pal 3's, a key monotone in X (as model A's l^2(X) is) cannot switch Pal 4 on
  and these two off. Lean certificate of that ordering statement (short, exact) if it holds.
- Words per footing, by section 4: EXCLUDES / TENSION / NOT EXCLUDED, on statistic 1 (record's likelihood for these
  objects) with statistic 2 printed beside and also graded.

**Q3(b) dwarfs.** SHO31's 11 Milky Way dwarfs fainter than M_V -8 with r_h < 60 pc (LVD table on disk), plus the dwarfs of
that cut that carry only an upper limit on sigma (as information; the record dropped them). Per object, line = p >= 0.05
(|z| <= 1.96 on the record's log statistic, Ups 2 with 0.15 dex). EXCLUDES where model A fails and the unscreened law
passes; NOT DECISIVE (BOTH FAIL) where both fail, model A's extra shortfall printed (dex and chi2). Ups 4 printed beside.
Red team of the law's own failure only from what the record holds (binaries: multi-epoch status per source paper; tides:
RB2/KSD1; membership).

**Q3(c) field.** Copy the band's solver into `hsx5_band.py`, with the external field set by argument (1.778 as control,
1.90, 2.32e-10; both footings) and the same seeds; the registered pins (A1, A2, E3) become controls that must hold at
1.778 and are printed elsewhere. If one run exceeds about 60 min or 4 GB, NOT RUN, and the band is moved by the stated
fallback: the band edges scaled with the analytic asymptote sqrt(nu(y_extN)) - 1 at the new field. Then model A's G2 with
SHO31's code (copied) on the record's 4- and 16-population settings (S4, EXT) at one field for G1 (Q2 <= 5.2e-27), G2
(band at that field, bins chi2 <= 14.067) and G3 (Saturn <= 1); scan the near length 6.0-9.0 kAU. Words per field and
footing: CONSISTENT PASS (strip of lengths) / NO LENGTH / NOT RUN.

MUTATE=1: (i) switch removed in the cluster step (model A becomes the bare law: its p must rise and the word change);
(ii) G2 graded at 2.32 against the band of 1.778 (the wrong field for the band) must change the word at 2.32. Exit non-zero.

## Expected outcomes (hand estimates, frozen here)

- (a) chi2 4 dof at 8.9 / 8.4 gives p about 0.06 / 0.08: NOT EXCLUDED at the central reading on both footings; Pal 3 alone
  near p 0.03 (TENSION if graded alone). Binaries and a higher M/L push p up. Expect NOT EXCLUDED on the record's statistic,
  and X ordering Crater < Pal 4 < Pal 3 means no monotone key separates Pal 4 from Crater and Pal 3.
- (b) Expect NOT DECISIVE (BOTH FAIL) for most dwarfs; maybe one or two where the law passes and model A fails
  (EXCLUDES there), e.g. Leo V or Tucana V if near the line.
- (c) Expect the band to move down by about 0.02-0.04 at 2.32; model A at 2.32 (about 1.135) may land in or near the moved
  band: a guess of CONSISTENT PASS at 1.90 on both footings, at 2.32 uncertain.
