# PSR1 departure 1 (PRE-RESULT): kept set, positions, distances, units, compilations graded

Date: 2026-12-07, about 21:00 UTC. Committed alone. Written with the sealed file
unopened and before any prediction has been evaluated at a pulsar. The
coordinator has read the open file (names, positions, distances, errors,
methods, flags) and, by the slip in blind note 2, the sign of six measured
values. Every rule below is stated without a measured value.

The frozen criteria left five things to be fixed once the compilations were
known. They are fixed here.

## 1. Compilations

Found by the look-up (open report):

| compilation | pulsars | prints | graded |
|---|---|---|---|
| Moran, Mingarelli, Van Tilburg and Good 2024 (PRD 109, 123015; arXiv:2306.13137v4, Table 3) | 29 | acceleration and error, Galactocentric x, y, z | **PRIMARY** (frozen order: per-pulsar table, orbital method, most pulsars) |
| Donlon et al. 2024 (PRD 110, 023026; arXiv:2401.15808v2, Table 1) | 26 | acceleration and error, distance and error | beside, information |
| Chakrabarti et al. 2021 (ApJL 907, L26; arXiv:2010.04018) | 14 | period drifts, l, b, parallax; no acceleration column | **listed, not graded** |

Departure from "graded beside": Chakrabarti et al. 2021 prints no line-of-sight
acceleration. Forming one from its period-drift columns would be the
coordinator's own reduction, not a published value, and all 14 of its pulsars
are in both graded compilations with later timing. Its printed l and b are used
only to check directions.

Not used (outside the 12-07k scope or no table on a public page): Phillips et
al. 2021 (table in a supplement), Donlon et al. 2025 (catalogue on a code host
only), Bovy 2020 (no per-pulsar table).

## 2. Kept set

The frozen exclusion reads "systems the source flags as having orbital-period
variations of their own". The primary compilation keeps two systems that
another listed compilation flags in its text. **Reading fixed here: a system is
excluded if any listed compilation flags it.**

- Excluded: **B1259-63** (Be-star companion, mass transfer) and **J2339-0533**
  (redback), both by Donlon et al. 2024's exclusion text.
- Their printed errors in the primary are 196 and 15.7 (unit 1e-10 m/s^2),
  against Galactic signals of order 1 in that unit, so neither could move the
  gate or a word either way.
- No pulsar is in a globular cluster. All lie inside the field grid (largest
  distance 4.1 kpc).
- PRIMARY kept set: 27 pulsars. Donlon kept set: its 26 (already without the
  two above and without J0348+0432).

Rows are graded as the source prints them. Open-file comparison of the two
compilations' errors shows two primary rows far apart from the other
compilation's (J2043+1711: 194 against 0.25; J1741+1351: 18.8 against 1.27, in
1e-10 m/s^2). They stay in the primary as printed, where they carry almost no
weight; nothing is repaired from memory or from another source.

## 3. Positions and distances

- The primary prints Galactocentric x, y, z and no l, b or distance. Its
  convention was recovered from the open positions alone: Sun at
  (x, y, z) = (8122, 0, 20.8) pc, x from the Galactic centre through the Sun.
  Heliocentric: X (toward the centre) = 8122 - x, Y = y, Z = z - 20.8.
  Check: against directions computed from the 26 J-names (precision of the name)
  the best-fit Sun position on a grid is exactly (8122, 20.8) with rms 0.15
  deg, worst 0.24 deg; against Chakrabarti's printed l, b for 13 pulsars 0.06 to
  0.15 deg. (Chakrabarti's printed direction for J0613-0200 is 5.1 deg from
  both; not used.)
- **Each compilation is graded at its own distances**, because its published
  acceleration already contains its own proper-motion (Shklovskii) term at that
  distance. Primary: d from its x, y, z. Donlon: its printed distance, with the
  direction (l, b) from the primary's positions (Donlon prints none).
- The prediction is evaluated in the census's own frame (R_0 and z_Sun as the
  census files state them, frozen), from (l, b, d).

## 4. Units and sign

- Primary: acceleration and error in 1e-10 m/s^2.
- Donlon: mm/s/yr; 1 mm/s/yr = 1e-3 / 3.15576e7 m/s^2 = 3.16881e-11 m/s^2.
- Sign: a_los = c (Pb_dot_obs - Pb_dot_Shk - Pb_dot_GR) / Pb, positive when the
  pulsar accelerates away from the Sun, equal to [g(x_psr) - g(x_Sun)] . n with
  n from the Sun to the pulsar. Each paper's stated convention is checked in its
  text (not its table) before the grade; a convention that differs is a new
  departure, not a silent flip. The MUTATE control (line of sight reversed) is
  the check that the sign matters.

## 5. Red-team rows (fixed now, reported beside, not graded)

- r1: distances without a measured pulsar parallax dropped (primary:
  J0348+0432, a companion parallax with a prior; Donlon: none).
- r2: Donlon et al. 2025's later exclusion applied (J2043+1711).
- r3: pulsars whose distance differs between the two graded compilations by
  more than a factor 1.2 dropped (from the open file: J0737-3039A/B,
  J1600-3053, J1603-7202, J1741+1351, J1933-6211, J2129-5721).
- r4: the share of each error from the proper-motion term, from the open
  period-drift error columns.
- r5: leave-one-out for every pulsar, with J0437-4715 and J1713+0747 named
  (blind note 2).
- Cells the look-up agent flagged as doubtful on the page are re-read on the
  source page after unsealing; a cell that cannot be confirmed is reported and
  its pulsar dropped in a beside row.

Gate and words are read on the PRIMARY kept set, as frozen. Adopts nothing.
