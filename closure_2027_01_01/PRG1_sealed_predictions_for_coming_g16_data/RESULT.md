# PRG1 result: predictions for G16 data still to come are frozen and hashed on both footings. By the letter the word is NOT SEALED, because one sabotage (S5, on the Sigma column) did not bite. With the generic error forecast, no pulsar set reaches the proposed power line within 10 years. Vertical-force data can reach it at a few Msun/pc^2

2027-01-01. [Page](FROZEN_CRITERIA.md) 092767da36, committed alone before any fetch or program; sha256 of the page
`895e441b4f24e486ca5db7fe7804947d553f9d82cac349609aa1aec55ec56c56`. [Departures](DEPARTURES.md) D0 to D6.
[Sealed files and their sha256](SEALED_PREDICTIONS.md). **This lane grades nothing. Information only: it adopts nothing
and moves no gate word.** kappa = 1/2, 5.41 and L* are FITTED. Footings canonical and alt, never pooled. Cold dark
energy, never a particle. **No measured acceleration, period derivative, K_z or vertical-force value was read. Nothing
was deposited.**

## The words

| | canonical | alt |
|---|---|---|
| Lane word (section 12) | **NOT SEALED** (S5 did not bite; D3) | **NOT SEALED** (same) |
| Known answers KA1 to KA5 | all PASS | all PASS |
| Sabotage S1 to S4 | all bite | all bite |
| Pulsars predicted | 393 (388 also covered by the rivals' grid) | 393 (388) |
| Pass PL1 against RM-v (forecast): now / 5 yr / 10 yr | 0 / 1 / 2 | 0 / 2 / 2 |
| Pass PL1 against the halo (forecast): now / 5 yr / 10 yr | 1 / 4 / 16 | 1 / 1 / 9 |
| PL2 met by the 10-year forecast set | no (RM-v: fewer than 3; halo: power 0.026) | no (RM-v: fewer than 3; halo: 0.069) |

**In plain words.** Every prediction a future G16-P grade needs is now written down and hashed, before any of those data
are read. There are two kinds. Kind (i) is the line-of-sight pull on 393 binary pulsars that this project has not used,
taken from ATNF positions and distances, J1125+7819 included. Kind (ii) is vertical-force grids for Gaia DR4 or other
papers. Both are given for ODF1's fixed flattened shape, the round readings RM-v and RM-phi, the exact field, the
predicted halo at four masses, and Newton beside, on each baryon row and each footing. The predictions are reproducible:
a rerun from scratch gave byte-identical files.

The word by the letter is NOT SEALED, and the fault is in my control, not in the numbers. S5 was meant to prove that
the radial term of Sigma(<z) is computed. It cannot prove that at the Sun, because the term is only 0.3 % there, so
doubling it did not move Sigma by the frozen 1 %. A check written after this was seen (D3, POST_HOC) shows the term is
computed correctly on a Plummer sphere, where it is large. That check cannot turn the word.

For G16-P the pulsars do not look like a route. For most of them the distance alone blurs ODF1's prediction by more
than the gap to the rivals: 332 of 388 against RM-v and 288 against the halo (canonical). With a generic error of today's
best timing, no set of three or more pulsars separates ODF1 from the round reading within 10 years. Vertical-force data
could. K_z/(2 pi G) at (R0, 0.5 kpc) or at (12 kpc, 1.1 kpc) separates ODF1 from both rivals across all baryon rows, if
it is measured to about 3 Msun/pc^2 at 1 sigma (canonical; 4 on alt).

## 1. The data and the blinding

- ATNF psrcat v2.7.0, fetched at 12:36 UTC with the listed columns only ([fetch log](PRG1_FETCH_LOG.md)): 571 binary
  rows. The local resolver failed and a public one was used; the host and its certificate were the same. No spin period,
  period derivative, acceleration or proper motion was requested or shown. No BLIND_NOTE was needed.
- Dropped: 178 rows ([list](PRG1_PULSARS_EXCLUDED.csv)). 131 are in globular clusters. 30 are in PSR1's 69 rows
  (J1741+1351 among them). 16 are named in DPS1's open lookup (J0125-2327 among them). 1 has no distance. The 0.2 deg
  position test caught none.
- Kept: 393 ([list](PRG1_PULSARS_INPUT.csv)). 27 have parallax distances (PX/err >= 3), 20 DIST_A and 346 DM distances.
  102 are FAST GPPS pulsars with provisional names ("_P"). 29 are on the timing-array name list, which is from memory and
  unverified.
- For the forecast only, the error columns of the seen sets' committed open lookups were read. Those pulsars are all
  excluded from the predictions.

## 2. Models and known answers (COMPUTED; `prg1.py`, [output](prg1_all.out))

ODF1's solver is imported unchanged and solved here on its five rows and both footings. The record's RM-v, RM-phi, EF,
halo and N come from a copy of DPS1's `g3`/`dalos`, on the four census rows.

| check | result |
|---|---|
| KA1 DPS1's stored J0125-2327 values at DPS1's distance (72 values) | worst 4.9e-18 m/s^2 (line 1e-15): PASS |
| KA2 ODF1's frozen tables and lines of sight (50,100 numbers) | 0 off by more than print rounding: PASS |
| KA3 a pulsar at d = 1e-6 kpc, every model | 5.0e-17 (line 1e-15): PASS |
| KA4 distance rule on three made-up rows | exact: PASS |
| KA5 slab identity Sigma = K_z/(2 pi G) | 1 to 1e-12: PASS; ODF1 McMillan (R0, 1.1): K_z/2piG 92.69, Sigma 92.97 |
| S1 line of sight reversed | KA1 fails (1.3e-10): bites |
| S2 footings swapped | KA1 fails (3.7e-12): bites |
| S3 a0 doubled in the ODF1 solve | KA2 fails (18,850 numbers off): bites |
| S4 parallax d = PX | KA4 fails: bites |
| S5 Sigma's radial term doubled | 92.97 to 93.25, under 1 %: **does not bite** (D3) |
| Planted truth for PL2 (D5: only 2 pulsars) | p(ODF1) 0.40 canonical / 0.13 alt; errors / 100 exclude RM-v: READY |
| Information: ODF1's own RM-v class against DPS1's RM-v at the pulsars | median 0.22 %, 90th percentile 0.71 % |
| Information: ODF1 (eps 0.003) against the record's EF | median 0.28 %, 90th percentile 0.43 % |

The last two rows are a second program for the rivals and for ODF1. They agree to well under the gaps below. EF and
ODF1 are the same shape (EF has no eps); the gap that matters is ODF1 against RM-v and against the halo.

## 3. Pulsars (data kind i)

Gap = |ODF1 - rival| at d50 on the same census row, the smallest over rows (and over the halo masses). Canonical: the
median gap to RM-v is 5.7e-12 m/s^2, the 90th percentile 1.1e-11 and the largest 2.1e-11 (alt: 5.8e-12, 1.2e-11, 2.2e-11).
Precision needed to count under PL1 = sqrt(gap^2 - half-band^2). Column `sigma_needed_RMv_1sig` in
`PRG1_PULSAR_POWER_*.csv` gives it per pulsar.

**J1125+7819** (DM distance 0.903 kpc, f_d 0.3), a_los at d50 in units of 1e-11 m/s^2:

| | ODF1 (5 rows) | RM-v (4 rows) | halo (4 rows x 4 masses) | Newton |
|---|---|---|---|---|
| canonical | -3.17 to -3.54 | -2.12 to -2.59 | -2.12 to -2.61 | -1.67 to -2.02 |
| alt | -3.37 to -3.74 | -2.17 to -2.64 | -2.12 to -2.61 | -1.67 to -2.02 |

The same-row gap is 8.0e-12 (RM-v) and 7.8e-12 (halo) on canonical, and 9.4e-12 and 9.8e-12 on alt. Across rows ODF1 and
the rivals are 5.6e-12 (canonical) and 7.3e-12 (alt) apart. The half-band from the distance is 1.8e-12. So J1125+7819
counts under PL1 if its error is below about 7.8e-12 m/s^2 (canonical) or 9.2e-12 (alt). GNW1 put its present error at
1.5e-10, about 20 times too large. Alone it cannot give PASSES.

**The pulsars with the most power** (gap to RM-v over the 10-year forecast error, canonical): J1300+1240 (parallax; gap
1.7e-11), J1910+0423_P, J2241-5236 (parallax, PPTA; 1.6e-11), J1952+2837, J2108+4516 (parallax), J1227-6208, J1141-6545,
J1952+2630, J1947+2304_P, J1856+1000_P. Most are far away near the plane, and their DM distances blur ODF1 by about as
much as the gap. The bright, nearby timing-array pulsars mostly have small gaps (1e-13 to 1e-11), because near the Sun
every model pulls alike.

**What would give pulsars power.** Parallax distances for the distant low-latitude pulsars, plus orbital-rate errors
near 1e-11 m/s^2. This is the best of today's timing, on pulsars that are not the best timed.

## 4. Vertical force (data kind ii)

Tables: `PRG1_KZ_PREDICTIONS_{canonical,alt}.csv`. At (R0, 1.1), K_z/(2 pi G) in Msun/pc^2 reproduces ODF1's table (71.1
to 92.7 canonical, 75.3 to 97.3 alt) and SHO24's A1 for the exact field (70.8 to 84.9).
[`prg1_separation.out`](prg1_separation.out), in Msun/pc^2 (cross-row = ODF1's five rows against every rival row; 0
means the ranges overlap):

| quantity | ODF1 | RM-v | halo | cross-row separation from RM-v / halo, canonical | alt |
|---|---|---|---|---|---|
| K_z(R0, 0.5) | 62.2-73.5 | 38.0-52.3 | 39.0-54.0 | 9.9 / 8.2 | 13.0 / 11.9 |
| K_z(R0, 1.1) | 71.1-92.7 | 45.1-67.4 | 47.2-71.0 | 3.7 / **0.07** | 6.5 / 4.3 |
| K_z(R0, 2.0) | 71.1-103.6 | 49.6-79.8 | 53.2-86.0 | 0 / 0 | 0 / 0 |
| Sigma(<1.1) at R0 | 79.6-95.6 | 62.2-76.3 | 59.6-74.6 | 3.3 / 5.0 | 6.2 / 10.0 |
| K_z(12, 1.1) | 34.3-39.3 | 20.1-24.3 | 20.9-26.1 | 10.0 / 8.2 | 11.5 / 10.4 |
| ratio K_z(R0, 2.0)/K_z(R0, 1.1) | 0.979-1.118 | 1.100-1.184 | 1.127-1.211 | 0 / 0.009 | 0 / 0.008 |

(The ODF1, RM-v and halo ranges in the table are canonical.)

- On the same baryon row the gaps are large: 14 to 22 Msun/pc^2 at (R0, 1.1), which is 19 to 41 % (ODF1 section 3).
- With the baryons left open over the rows, the best separators are K_z(R0, 0.5 kpc) and K_z(12, 1.1). Either, measured
  to about 3 Msun/pc^2 (1 sigma, canonical) or 4 (alt), splits ODF1 from both rivals at 3 sigma on every row. The profile
  at 1.1 kpc out to 12 kpc is the Bovy and Rix style measurement that does this.
- The standard K_z(R0, 1.1) alone does not split ODF1 from the halo on canonical. ODF1's lowest row (71.1) and the
  halo's highest (71.0) nearly meet. The shape ratio K_z(2.0)/K_z(1.1) overlaps too.
- The baryon row must then be pinned by the paper's own star counts. Otherwise the 1.1 kpc number alone is degenerate.

## 5. The proposed minimum-power line (a PROPOSAL; only Carl adopts gate rules)

Frozen in criteria section 6, before any data:

- **PL1.** A datum counts toward a G16-P pass against a rival X only if sqrt(sigma_meas^2 + half-band^2) is below its
  same-row gap to X. The gap is the smallest over the census rows and the halo masses.
- **PL2.** The counted set (at least 3 data) must exclude X at p < 0.0027 with a probability of at least 0.5 if ODF1 is
  true. This is the noncentral chi-square, computed before unsealing, and it must hold for the worst pair of (ODF1 row,
  X row, mass).
- **PL3.** PASSES AGAINST THE ROUND READING (or AGAINST THE HALO) needs PL2, X excluded on every row and mass, and ODF1
  at p >= 0.05 on at least one of its five rows.
- The recommendation is that G16 PASSES needs the round reading excluded, with the halo word reported beside. Data that
  do not count still enter PRX1 7's kill-only grade as before.

Why: GNW1's two pulsars had errors twice the widest gap. Without a line of this kind, a set that cannot tell the shapes
apart could still read PASSES by chance or by dilution. What this lane shows: under this line pulsars are out of reach
for about a decade (section 3), and vertical-force papers are the live route (section 4).

## 6. Lean (PROVED)

[`PRG1.lean`](PRG1.lean): 11 theorems, exit 0, axioms propext, Classical.choice and Quot.sound only
([`PRG1_lean.out`](PRG1_lean.out)). They cover the projection being linear and 0 at the Sun, the parallax band, the slab
identity, the 5-year and 10-year forecast factors, the proper-motion term falling with distance, noncentrality growing
with data, the minimum gap, the band that blocks PL1, and the needed precision sufficing. There are 11 mutation twins,
all refused ([`PRG1_MUTATE_lean.out`](PRG1_MUTATE_lean.out)). Lean certifies the algebra only.

## 7. Tags

- PROVED: section 6.
- COMPUTED: every table and count (`prg1.py`, `prg1_separation.py`, `prg1_posthoc_sigma.py`; sha256 in `SHA256SUMS`).
- POSTULATED by the record: the action, and that calm charge is at rest.
- FITTED: kappa = 1/2, 5.41 and L*. The baryon rows come from published models and MWC1's census. The forecast
  anchor's line comes from error sizes only.

## 8. Limits and what is left open

- The forecast is generic (D6): one error-versus-Pb line from 70 seen errors, a median transverse speed of 68 km/s, and a
  timing baseline of 10 years assumed. The PL1 counts "now" are forecasts, not the pulsars' real errors, which were not
  read. A real grade uses the paper's errors.
- MeerKAT's MPTA list was not written (too long to give from memory). The timing-array flags select nothing.
- Coverage: 5 pulsars have no rival prediction at d50 (the record's grid stops at R 1 to 16, |z| 5 kpc). Three of
  them have no ODF1 value either: J0045-7319, in the Small Magellanic Cloud (the criteria drop only globular clusters),
  and J1317-0157 and J1327-0755, 20 kpc above the plane. Three more lack a rival at d16 or d84, so their band is left
  empty.
- ODF1 is for charge at rest (its limit 1). No blind second program exists for ODF1 itself: the agreement with the
  record's EF (0.3 %) uses the record's solver.
- PL1 to PL3 are Carl's to adopt, change or drop. Nothing is deposited, and G16 stays NOT DECIDED on both footings.
