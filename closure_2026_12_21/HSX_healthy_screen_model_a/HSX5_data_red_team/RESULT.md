# HSX5 RESULT: data red team of model A's 30 pc switch and of the field value

| question | canonical | alt |
|---|---|---|
| (a) Pal 3, Crater, Pyxis, l_hi 30 pc, X_c 0.12 | **NOT EXCLUDED** (p 0.063) | **NOT EXCLUDED** (p 0.079) |
| (a) over the Pal 4-passing switch (l_hi 30-60 pc, X_c range) | NOT EXCLUDED at 30 pc, **TENSION** at 40-60 pc; never EXCLUDES | the same |
| (a) Pal 3 alone (information) | TENSION (p 0.033) | TENSION (p 0.040) |
| (b) 11 smallest dwarfs | **NOT DECISIVE (BOTH FAIL)**, 11 of 11 | **NOT DECISIVE (BOTH FAIL)**, 11 of 11 |
| (c) one field 1.778e-10 | **CONSISTENT PASS**, 6.87-7.53 kAU | **CONSISTENT PASS**, 7.46-7.91 kAU |
| (c) one field 1.90e-10 | **CONSISTENT PASS**, 7.32-7.85 kAU | **CONSISTENT PASS**, 7.85-7.92 kAU (fragile) |
| (c) one field 2.32e-10 | **NO LENGTH** | **NO LENGTH** |

Information only. No gate word moves and nothing is adopted. kappa = 1/2, 5.41 and L* are FITTED. Model A's lengths, switch
and smoothing are FITTED or CHOSEN, as SHO31 counts them. The footings are never pooled. Criteria: `../FROZEN_CRITERIA.md`,
section 4. Plan: `CANDIDATES.md`, committed alone first (d82d412ed7). Not blind: SHO31's numbers were known.

## (a) Pal 3, Crater and Pyxis do not exclude the 30 pc switch

- With the record's own statistic (SHO31's log chi2, 4 bins), model A misses at p 0.063 (canonical) and 0.079 (alt). That is
  above 0.05, so the central reading is NOT EXCLUDED. The bare law reads 0.52 / 0.38 and Newton 0.0004.
- The switch costs model A against the law it switches off: chi2 8.9 against 3.2 (canonical), 8.4 against 4.2 (alt). Pal 3
  carries most of that. Measured 1.70 +- 0.34 km/s; model A gives 0.97 / 0.99 and the law 1.96 / 2.05.
- **Corners of the record, model A, statistic 1 p (canonical / alt):**

| reading | canonical | alt |
|---|---|---|
| central (Ups 1.6, E_mid, catalogue distance, isotropic, s 1) | 0.063 | 0.079 |
| Ups 2.2 (top of old metal-poor SPS) | 0.32 | 0.36 |
| Ups 1.0 | 0.0006 | 0.0008 |
| Milky Way field E_lo / E_hi | 0.099 / 0.034 | 0.125 / 0.040 |
| distance +1 / -1 sigma | 0.095 / 0.040 | 0.119 / 0.051 |
| unseen binaries removed from the measured sigma, f_b 0.3 / f_b 0.5 with Raghavan periods | 0.27 / 0.65 | 0.29 / 0.66 |
| tracer segregation s 1.3 | 0.006 | 0.008 |
| radial anisotropy beta 0.3 (information) | 0.075 | 0.095 |
| catalogue dynamical M/L (Newtonian fit, circular, printed) | 0.052 | 0.065 |
| all at the friendliest justified level | 0.66 | 0.66 |

- **Binary likelihood (PAL1's, the record's Pal 4 likelihood).** Model A reads p 0.84 / 0.84 at the centre and 0.55 to 0.88 in
  the corners: NOT EXCLUDED. But the same likelihood gives Newton 0.91 and the bare law 0.15 / 0.09. Single-epoch samples of
  20 to 33 stars, with unseen binaries in them, let almost any low prediction reach the measured values. This likelihood has
  no power on these three clusters.
- **Over the switch that passes Pal 4** (central reading, statistic 1 p, canonical / alt):

| l_hi | lowest X_c | X_c 0.12 | highest X_c |
|---|---|---|---|
| 30 pc | 0.094 / 0.115 | 0.063 / 0.079 | 0.058 / 0.075 |
| 40 pc | 0.022 / 0.029 | 0.012 / 0.015 | 0.011 / 0.014 |
| 50 pc | 0.007 / 0.010 | 0.004 / 0.004 | 0.003 / 0.004 |
| 60 pc | 0.003 / 0.004 | 0.0018 / 0.0020 | 0.0017 / 0.0019 |

  At 60 pc the central reading falls below 0.0027. But the friendliest justified corner then reads 0.56 / 0.57. So the word is
  TENSION at 40 to 60 pc and NOT EXCLUDED at 30 pc. It is never EXCLUDES.
- **The red team, item by item:**
  - **Mass-to-light.** It is the deciding input. Raising Ups from 1.6 to 2.2 alone takes p to 0.32 / 0.36. The clusters' mass
    functions (slopes -1.14, -1.52, -1.44) are ordinary, unlike Pal 4's (-0.34). So the route to a low Ups that P4R1 used for
    Pal 4 has no analogue here. A low Ups only hurts model A.
  - **Unseen binaries.** They inflate the measured sigma and help model A, as stated. Removing their median inflation lifts p
    to 0.27 (f_b 0.3) and 0.65 (f_b 0.5). That is generous, because the published samples were already velocity-clipped for
    members (Baumgardt & Hilker 2018).
  - **Membership.** Crater's dispersion rests on MUSE stars whose single-star error (2.27 km/s) exceeds the dispersion itself
    (Voggel et al. 2016, who also see a velocity gradient). DEIMOS data are consistent with zero dispersion. Pal 3's members grew
    from 14 (2018) to 22 in later updates that the catalogue does not name. This was not computed: there are no per-star data on
    disk.
  - **Distance.** About 3 per cent; it moves p between 0.04 and 0.12.
  - **Anisotropy** (beta 0.3): 0.075 / 0.095. Small.
  - **Tides.** The tidal radius is 8 to 13 times r_h, and every bin lies inside 3 r_h. Not modelled.
  - **External field.** The strong field (E_hi) lowers p to 0.034 / 0.040. In this key the effect is through the law's own
    boost. The switch length moves by under 0.3 per cent.
  - **Selection.** SHO31 picked Pal 3 + Crater + Pyxis after its table was seen. Pal 14, which it dropped, asks for the switch
    like Pal 4 does: measured 0.71 +- 0.16, model A 0.85, law 1.41 (SHO31's table). With Pal 14 in, the case against the
    switch is weaker.
- **Can model A's key separate Pal 4 from the others? No.** The key X (the Newtonian Milky Way field over a0) orders them
  Crater 0.0040 < Pal 4 0.0078 < Pal 3 0.0087 < Pal 14 0.0175 < Pyxis 0.052 (canonical, E_mid; alt 0.0033 < 0.0065 < 0.0072).
  The same order holds in E_lo and E_hi. So no key that rises or falls with X can be on at Pal 4 and off at both Crater and Pal 3
  (`HSX5.lean`, `canonical_no_key`, `alt_no_key`). Model A's own length differs between Pal 3 and Pal 4 by 0.05 per cent.
  Pal 4 differs from the three in size (r_h 15.9 pc against 17-20 pc) and internal pull (g_N 0.063 a0 against 0.021-0.039 a0).
  Only a key in those variables, which model A is not, could tell them apart. Hence the record's "Pal 4 asks for the switch and
  its nearest likenesses do not" is a statement about the data, not one model A can act on: it applies the same switch to all.

## (b) The smallest dwarfs: NOT DECISIVE (BOTH FAIL)

- All 11 dwarfs under 60 pc fail the per-object line (|z| <= 1.96) under the unscreened law already, at Ups 2, on both footings.
  Model A fails them all too. So there is no dwarf where model A fails and the law passes.
- **Model A's extra shortfall:** median 0.135 / 0.146 dex below the law; sum of z^2 440.0 to 548.4 (+108) canonical, 424.7 to
  540.4 (+116) alt. That reproduces SHO31.
- **Ups 4 (printed beside).** Leo V moves: the law passes it (z 1.68 / 1.58), model A does not (2.31 / 2.21). That is one
  EXCLUDES row. But it rests on the record's symmetrised error. Leo V's lower error (1.04 km/s) faces the prediction. With it the
  law fails too (z 2.12 / 1.99), and the row is BOTH FAIL again.
- **Upper-limit dwarfs of the same cut** (Aquarius III, Draco II, Phoenix II, Segue 2, Triangulum II, Tucana III): both the law
  and model A sit below every limit.
- **The law's own failure, as far as the record allows.** RB2 records the ultra-faint shortfall of the law with the external
  field at +1.57 dex on a statistic with no Ups, anisotropy or membership budget. SE2's joint budget read that cell as
  EXPLAINED. Unseen binaries would lower the intrinsic dispersions and so deepen both shortfalls; they were not modelled for
  the dwarfs. The largest shortfalls (Segue 1 z 10.7, Reticulum II 8.7, Willman 1 7.5) are far beyond any one-sigma input
  change. Carina III and Horologium I rest on 4-5 stars (their source papers). Tides are not modelled here (KSD1, RB2). None of this turns a BOTH FAIL into a law pass on the record's numbers.

## (c) The field: the band moves faster than model A

The band's own solver ran in 81-87 s and 1.5 GB at each field. At 1.778 it returns the registered band to 1e-4 (18 of 18 checks).

| field (1e-10 m/s^2) | band, canonical | band, alt | model A at SHO25's lengths (S4 / EXT) canonical | alt |
|---|---|---|---|---|
| 1.778 | 1.1614-1.1814 | 1.1917-1.2267 | 1.1737 / 1.1780 (in) | 1.2331 / 1.2089 (S4 above) |
| 1.90 | 1.1439-1.1589 | 1.1792-1.2067 | 1.1631 / 1.1666 (above) | 1.2194 / 1.1972 (S4 above) |
| 2.32 | 1.1089-1.1189 | 1.1292-1.1567 | 1.1344 / 1.1347 (above) | 1.1856 / 1.1602 (above) |

From 1.778 to 2.32 the band falls by 0.053-0.063 (canonical) and 0.063-0.070 (alt). Model A at a fixed length falls by
only 0.039 / 0.048 (4 populations).

**One field for G1, G2 (4 and 16 populations, bins chi2 <= 14.067) and G3 (Saturn, Mars):**

| field | canonical | alt |
|---|---|---|
| 1.778 | CONSISTENT PASS, 6.87-7.53 kAU (0.66 kAU, 9 per cent) | CONSISTENT PASS, 7.46-7.91 kAU (0.44 kAU, 6 per cent) |
| 1.90 | CONSISTENT PASS, 7.32-7.85 kAU (0.53 kAU, 7 per cent) | CONSISTENT PASS, 7.85-7.92 kAU by direct runs (0.07 kAU, 1 per cent) |
| 2.32 | NO LENGTH | NO LENGTH |

- **What bites at 2.32.**
  - Canonical: the 16-population set enters the band only at about 8.0 kAU, and there the bins chi2 is 14.8. At 7.60 kAU
    the bins sit just on the line (14.07), but the 16 populations read 1.1239, above the top 1.1189.
  - Alt: the 4-population set enters the band only at about 8.7 kAU. There the 16-population set is already below the floor
    and the bins chi2 is 15.1.
  - G1 and Saturn never bind at 2.32 (Q2 at most 0.53 of its line on the scan; Saturn's floor is 6.1 / 6.6 kAU).
- **SHO31's "fails at 2.32" survives, with the side reversed.** Against the fixed band model A was below it. Against the band
  recomputed at 2.32 it is above it, and no near length on 5.5-9.5 kAU repairs it on either footing. The lead note's open
  question has its answer: the band moves down, but faster than model A.
- **The strip.** It is not wider with each field's own band. At 1.778 it is 0.66 / 0.44 kAU (SHO31: 0.71 / 0.34 at 1.78). At
  1.90 it shrinks to 0.53 / 0.07 kAU (SHO31, with the 1.778 band held: 0.47 / 0.40). At 2.32 it is gone. The alt pass at 1.90
  is 0.07 kAU wide. That is within the estimator's grid step (gamma moves in steps of 0.0025, and one run scatters by about
  0.003), so it is fragile.
- **Which field the gates as written imply: 1.778e-10.** G1's text names it. The registered band was computed at it
  (y_extN 1.28903 / 0.99240). Only the pair estimator's 1.90 differs. At 1.778 for all three gates model A passes on both
  footings. But alt needs 7.46-7.91 kAU, so SHO25's alt length 7.234 kAU fails there (its 4-population G2 is 1.2331, above
  1.2267). Canonical's 6.978 kAU passes. The Sun's measured field (2.32 +- 0.16) is where model A has no length.

## Mutations and checks

- `hsx5_field.py canonical MUTATE` (the 2.32 band used at every field): 1.778 CONSISTENT PASS becomes NO LENGTH; exit 1.
- `hsx5_clusters.py MUTATE` (switch removed): central p 0.063 becomes the law's 0.52 / 0.38. The cluster word stays NOT
  EXCLUDED, so this mutation moves p, not the word. Exit 1 by the p check.
- `hsx5_dwarfs.py MUTATE` (switch removed): model A's extra chi2 goes to 0; exit 1.
- Controls: PAL1's slice checks (K0, K3, K5); SHO31's G2 numbers at 1.90 reproduced (chi2 12.408, S4 1.1631, EXT 1.1672);
  SHO31's dwarf chi2 reproduced (440.0 / 548.4, 424.7 / 540.4); own anisotropic Jeans at beta 0 equals PAL1's.

## Lean

`HSX5.lean`: 7 statements, exit 0, standard axioms only (`compile.txt`). It certifies two things from the printed keys as
premises. (i) No key monotone in X is on at Pal 4 and off at both Crater and Pal 3, on either footing. (ii) Model A's l^2(X) is
antitone in X, so its length at Crater is at least its length at Pal 4, which is at least its length at Pal 3.
`HSX5_MUTATE.lean` (Pal 4's key moved outside, the length claimed to grow with X): 4 of 4 altered statements fail, exit 1
(`compile_MUTATE.txt`). Lean checks that the conclusion follows from the premises; it says nothing about the premises.

## Limits

- Static, spherical, equilibrium Plummer models. SHO31's filter code and the record's M/L route (catalogue luminosity).
- G2 uses SHO31's pair convention (one body of the total mass) and the form-B kernel. The band's solver uses the Route A
  kernel, as on record.
- No membership stress (no per-star data on disk), no tidal model, no fetch.

Files: `CANDIDATES.md`, `hsx5_own.py` (SHO31's solver, copied), `hsx5_band.py` (+ `hsx5_band_{1.778,1.90,2.32}.out`),
`hsx5_clusters.py` (+ `.out`, `.json`, `_MUTATE.out`), `hsx5_dwarfs.py` (+ `.out`, `.json`, `_MUTATE.out`), `hsx5_field.py`
(+ `hsx5_field_{canonical,alt}.out` / `.json`, `_canonical_MUTATE.out`, `_verify_*.out`), `HSX5.lean`, `HSX5_MUTATE.lean`,
`compile.txt`, `compile_MUTATE.txt`, `SOURCES.md`, `DEPARTURES.md`.
