# KSI1 result: NO VERDICT (frozen) / NO POWER (would-be word), both footings

**Frozen word: NO VERDICT on both footings.** Two checks read FAIL as frozen:
- KSY1's staging check K2 fails on its tolerance clause (2.15 % against 2 %; DEPARTURES D1);
- the satellite bite reads 2.7 sigma against the frozen 3.

**The word under the gates had they passed: NO POWER on both footings.** Spectroscopic isolation leaves 4,417 lenses,
below the frozen floor of 5,000. Delta_I's sigma is 0.18 dex, so twice it exceeds the 0.185 dex gap.

**G11a's own frozen word is unchanged: FAILS on both footings.** Nothing below changes it.

**Record.**
- **Criteria:** `FROZEN_CRITERIA.md`, origin 825ec29243, committed alone first. The coordinating session asked for this
  lane, relaying the owner's "i need you to push my theory forward please".
- **Departures:** D1-D8 in `DEPARTURES.md`. The independent Opus review found no material defect.
- **Files:** `ksi1.py` -> `ksi1.out` / `ksi1.json` (log `run_ksi1.txt`, 393 s). Recounts in `ksi1_nb_{M,C,I}.npz`.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field
component, never a particle. No download. Adopts nothing.

## The sets

32,492 of the 181,477 W10 lenses sit within 1 arcsec of a DESI DR1 bgs-groups galaxy. Both matching routes agree lens by
lens.

| set | lenses | what it is |
|---|---|---|
| M | 27,588 | matched, with a spectroscopic z |
| C | 23,709 | M's centrals (IS_SAT false) |
| S_sat | 3,879 | M's satellites |
| I | 4,417 | C with no spectroscopic neighbour >= 0.1 of its mass within 3 Mpc and 1000 km/s |

**19,292 of the 23,709 centrals (81 %) fail B21's own isolation rule once spectroscopic redshifts are used.** They have
a neighbour with at least a tenth of their stellar mass within 3 Mpc and 1000 km/s. Caveats:
- This holds for the DESI-matched lenses: r < 19.5, KiDS-N, mostly at lower z, where faint neighbours are better
  covered.
- The radius is 3 Mpc physical (B21's convention per FN4c, not the record's comoving flag).
- DESI DR1's fibre completeness is partial, so if anything the veto misses neighbours.

## Readings (CENTRAL corner, R6cX, each set's own model; log A = data over model; canonical / alt)

| set | G1M (0.5-1.1 Mpc) | G3M (1.3-2.7 Mpc) | chi^2 / 48 |
|---|---|---|---|
| W10 (ISO1, the G11a reading) | +0.185 (7.5 s) / +0.181 | +0.273 / +0.272 | 199.1 / 195.8 |
| M, matched | **-0.026 (-0.4 s) / -0.029** | -0.013 / -0.013 | 185.3 / 186.1 |
| C, centrals | -0.138 (-1.7 s) / -0.141 | -1.395 (-3.4 s) / -1.374 | 363.8 / 364.8 |
| I, isolated | +0.045 / +0.041 | A = -1.85 (-5.8 s) | 662.3 / 662.5 |
| null twin, random 4,417 of M | +0.167 (+1.2 s) / +0.165 | +0.138 / +0.137 | 62.9 / 63.6 |

**Correction (D9): read only the G1M column.** The G3M and chi^2 columns of C and I are not readings of the sky. The data
form divides by the re-measured W10 profile. That profile is consistent with zero in mass bin 1 at R = 2.6 Mpc, inside
G3M, so the ratio there is unstable (KSY1 found and documented this, its D2). At G1M the W10 profile is at least 4 sigma
positive in every bin, so G1M is well defined.

**Differences from M (patch jackknife, models held fixed):**
- Delta_C at G1M: -0.112 +- 0.054 dex on both footings (2.1 sigma).
- Delta_I at G1M: +0.070 +- 0.178 dex. Too noisy to read.
- Null twin: +0.193 +- 0.132 (PASS, within 3 sigma).

**Bite (data only):** spectroscopic satellites carry 2.54 +- 0.58 times M's 0.5-1.1 Mpc signal (+2.7 sigma; 3,879
satellites).

## What it says (POST HOC information; the frozen word is NO VERDICT)

1. **The 0.5-1.1 Mpc gap is not present in the DESI-matched lenses.**
   - Their own model reads -0.03 +- 0.07 dex at G1M on both footings, against +0.185 +- 0.020 for the whole W10 sample.
   - M is a subset of W10, and this lane did not test the difference between them. The 0.21 dex drop is about three
     times M's own error, so it is an observation, not a result.
   - What separates M from W10 also separates other things: footprint (KiDS-N's DESI overlap only), brightness
     (r < 19.5) and redshift. Each is a possible carrier of the gap. None is tested here.
2. **Within the matched lenses, removing spectroscopic satellites lowers the 0.5-1.1 Mpc signal further,** by 0.11 dex
   (2.1 sigma). The satellites carry 2.5 times the matched sample's signal there (2.7 sigma). This is the direction
   satellite contamination predicts. Neither number reaches its frozen bar.
3. **Spectroscopic isolation with B21's rule leaves too few lenses to decide.** An earlier version of this file read I's
   negative G3M as a hole that the veto carves. That reading is withdrawn: G3M is not well defined in this data form
   (D9).
4. **The photometric isolation ladder (KSY1, origin 8499183abb, a separate lane) points the same way.** The 0.5-1.1 Mpc
   gap shrinks as photometric isolation tightens and closes around host-free lenses on both footings. KSI1's numbers do
   not enter KSY1's word, and KSY1's do not enter this one.

## Checks

| check | result |
|---|---|
| KA-match (cKDTree vs astropy) | PASS (32,492 equal lens by lens) |
| KA-recount (ISO1's code reproduces iso1_nb_iso.npz) | PASS |
| KA-grade | PASS (difference 0) |
| KA-W10 (ISO1 chi^2) | PASS |
| null twin | PASS, both footings |
| bite | FAIL (2.7 sigma; frozen >= 3) |
| KSY1 staging | K1 PASS, K3 PASS; K2 FAIL as KSY1's staging code evaluated it. On the stacked bin the criteria name it passes (0.80 %; KSY1 D1). See this lane's D1 |

## Next step

The decisive follow-up is to localise the gap on the full sample, splitting W10 with data and model rebuilt per split:
- by footprint (inside or outside the DESI overlap; KiDS-N or KiDS-S);
- by brightness (r < 19.5 or 19.5-20);
- by lens redshift.

That needs its own criteria, committed first.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## Corrections, 2026-12-04 (after an independent review of the KIL1 draft note; no word changes)

The lead session relayed these points from `closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/REVIEW_INDEPENDENT.md`
(origin 7cbc8ddd57), findings 4, 8 and 7. Each was checked against this lane's files and holds. The frozen word (NO VERDICT),
the would-be word (NO POWER) and G11a's frozen word (FAILS / FAILS) do not move. See also D10 in `DEPARTURES.md`.

1. **"81 % fail B21's own isolation rule" overstates the veto.**
   - The geometry:
     - This lane's veto is a cylinder, 3 Mpc physical in radius, with |Delta v| <= 1000 km/s.
     - At z = 0.15 (flat Omega_m 0.3, h 0.7) its half-length is 13.3 Mpc physical (15.3 comoving). That gives about
       750 Mpc^3 physical.
     - B21's stated rule is a 3 Mpc sphere: 113 Mpc^3. That is about 6.6 times smaller.
     - The record's W10 window is 3 Mpc comoving and |dchi| < 10 Mpc. The cylinder is about 2.0 times that volume.
   - The masses also differ. This lane's veto uses DESI's LOGMSTAR for both galaxies, where W10 uses LePhare + 0.15 dex.
     Its threshold is >= 0.1, where B21's is > 0.1.
   - **Read instead:** 19,292 of the 23,709 matched centrals (81 %) have a spectroscopic neighbour with at least a tenth of
     their DESI stellar mass inside a 3 Mpc, +-1000 km/s cylinder. That veto is modelled on B21's rule and is several
     times its volume. It is a lead, not a measurement of how often B21's rule fails.
2. **A contrary reading belongs beside item 1 of "What it says".**
   - The matched set M carries no gap: -0.026 / -0.029 dex.
   - Yet most of its centrals have a neighbour inside the cylinder above, and 14.1 % of M (3,879 of 27,588) are
     spectroscopic satellites.
   - Taken alone, that reads against the leakage account as much as for it.
3. **Rounding.** At G1M, Delta_C is -0.1125 on canonical (`ksi1.json`), which rounds to -0.113, and -0.1124 on alt
   (-0.112). The table printed -0.112 for both.
4. **KSY1's host-free rung, cited in item 4 of "What it says", is not a step of a nested ladder.**
   - 24,141 of its 40,667 lenses are not in f30. Host-free is a different rule: no galaxy at least 0.3 dex more massive
     in projection within R_h and |dchi| < 230 Mpc.
   - It selects emptier sight lines: -2.14e11 Msun of excess neighbour baryons per lens (ISO1, section 4).
   - A lower outer signal around such lenses can follow from that selection in any gravity model. KSY1's addendum of
     2026-12-04 records this.
