# A0ZB5 RESULT: does a0 track the dark-energy density? UNPOWERED on both footings, with every sample in hand (2026-12-08)

Criteria `A0ZB5_CRITERIA.md` (bacc04a2c0, committed alone before any script or number). Departure D1 (d6650ad310,
committed alone after run 1). Run 2 is graded: `OMP_NUM_THREADS=1 nice -n 15 python3 -B a0zb5.py`, about 40 s.
`MUTATE=1` runs the twin. No new fetch. Information only: adopts nothing, changes no gate word. kappa = 1/2 and 5.41
FITTED. Footings never pooled.

## Verdict
**UNPOWERED (canonical) / UNPOWERED (alt).** None of the record's high-redshift kinematic samples can separate "a0 flat"
from "a0 tracks rho_DE(z)" at 2 sigma. Most fall short by a factor of 10 or more. So no new slope was read: by the
frozen rule, a sample is read only if it is powered. The registration below says what would decide it.

## Stated against interest, before the numbers (criteria section 0)
- AZT1 proved that in form B's adopted action a0 and Lambda are constant coefficients.
  - Under form B as adopted, rho_DE does not evolve. So "tracks dark energy" and "flat" are the same prediction there.
  - This lane speaks only to the record's DESI-evolving reading: a0(z) = kappa c sqrt(G rho_DE(z)) with CPL rho_DE.
  - No healthy action in the record carries that reading.
- The tracking signal is small and not monotone. In log10 a0 it is +0.025 at z 0.5, +0.004 at z 1, -0.029 at z 1.5,
  -0.065 at z 2 and -0.13 at z 3 (DES5 CPL).
  - Below z ~1.3, where most of the record's samples sit, the two branches differ by less than 0.03 dex.

## Controls (run 2)
- K0 PASS. A0ZB3 was reproduced exactly: b_ii -0.238558 [-0.656532, +0.205685]. The template's polyfit on the 85
  redshifts is -0.047189.
  - a0zb3.py was executed only up to `ctl_ok = all(`, so no A0ZB3 file was written.
- K1 PASS. Planted flat and planted tracking skies are recovered on every sample and both footings: exactly without
  noise, and with the noisy mean within 4 standard errors.
- K2 PASS. The calibration ratio is 0.993-1.015.
- MUTATE twin (`a0zb5_MUTATE.*`): the fitter uses the sign-flipped template. K1 FAILS and the run exits 1, as required.
- Lean: `A0ZB5.lean` gives exit 0, with 8 UNPOWERED theorems. `A0ZB5_MUTATE.lean` claims S1 canonical is POWERED and
  gives exit 1.
- Run 1 (`a0zb5_run1_K2FAIL.*`, kept) read NOT EVALUABLE.
  - Cause: K2's 3 % line was tighter than the check's own sampling error with 400 calibration draws.
  - D1 raised the number of draws to 20,000 and changed nothing else.
  - Before run 2, D1 recorded that run 1's largest |S| / sigma_tot was 0.27 against the 2.84 line. Run 2 gives the same
    ratios.

## Power table (run 2, primary template DES5; 2000 planted skies per truth)
"rej flat | A=1" means the chance of rejecting flat when the sky truly tracks. "rej track | A=0" means the chance of
rejecting tracking when the sky is truly flat. POWERED requires both to reach 0.80.

| sample | N, z | S (signal) | sigma_stat | sigma_sys | \|S\|/sigma_tot | rej flat \| A=1 | rej track \| A=0 | word | stat-only \|S\|/sigma |
|---|---|---|---|---|---|---|---|---|---|
| S1 MUSE-DARK per galaxy (A0ZB3), can / alt | 85, 0.28-1.44 | -0.049 dex/z | 0.220 | 0.255 | 0.145 / 0.145 | 0.06 / 0.05 | 0.06 / 0.04 | UNPOWERED | 0.22 |
| S2 MUSE-DARK bins (MDZ1), can / alt | 4 bins, 0.50-1.27 | -0.113 ln/z | 0.081 | 0.420 / 0.415 | 0.265 / 0.268 | ~0.05 | ~0.05 | UNPOWERED | 1.41 (bars as 95 %: 2.76) |
| S3 RC100 (RCR1), can / alt | 100, 0.61-2.52 | -0.0058 / -0.0063 dex in V | 0.024 | 0.033 | 0.142 / 0.158 | ~0.05 | ~0.05 | UNPOWERED | 0.24 / 0.27 |
| S4 MSA-3D golden (MSA1), can / alt | 24, 0.57-1.69 | -0.139 ln/z | 0.744 / 0.733 | 0.874 / 0.873 | 0.121 / 0.122 | ~0.05 | ~0.05 | UNPOWERED | 0.19 |
| S5 ALPAKA (ALP1) | 18 | the record holds no a0(z) statistic | | | | | | UNPOWERED BY RECORD | |
| S6 single-redshift objects (RNP1 rows 10, 26; L189Z1) | one z each | with the level free, no shape can be measured | | | | | | UNPOWERED BY CONSTRUCTION | |

- The Pan and Uni templates change no word: |S| / sigma_tot stays between 0.10 and 0.30.
- The only row near the line is information only: S2 with its bin bars read as 95 % and with no systematics, at 2.76
  (power 0.79 / 0.78 against 0.80).
  - MDZ1's frozen red-team brackets shift that slope by 0.42 in ln a0 per unit z. That is 3.7 times the signal.
- RC100 is the deepest sample (to z 2.5), but it measures speed, and speed responds weakly to a0.
  - These are high-acceleration discs, so the tracking signal in D_diff is only 0.006 dex in V. The record's own
    baryon systematic is 0.033 dex.

## Registration: what would decide it (criteria section 5; the primary template, DES5)
Ideal sample: z uniform from 0.3 to z_max, level free.

| z_max | N needed, per-object scatter 0.20 dex | N needed, scatter 0.614 dex (A0ZB4's real) | tolerable linear drift in log10 a0, low z to high z |
|---|---|---|---|
| 1.5 | 1,075 | 10,127 | 0.022 dex |
| 2.5 | 205 | 1,932 | 0.049 dex |
| 3.5 | 90 | 843 | 0.074 dex |

- A two-bin design, anchored at z 0.45 (where the template peaks) against z 2.5, needs a mean error of 0.031 dex per
  bin. That takes about 42 objects per bin at 0.20 dex scatter, or 390 at 0.614.
- **Systematics bind, not numbers.** Every registered systematic in the record is well above the tolerable drift:
  - S1: 0.255 dex/z, about 0.30 dex across its range, against 0.022 tolerable;
  - S2: about 0.14 dex across its range;
  - S3: 0.033 dex in V, against a 0.006 dex signal.
  - A deciding sample needs a redshift-dependent baryon-mass bias (gas fraction, IMF, pressure support) held below about
    0.05 dex out to z 2.5. Reach matters more than size: the template is nearly zero below z 1.2.
- Under the Pan template the N values are about 1.5 times larger and the drift ceilings about 0.8 times. Under Uni the N
  values are about 0.7 times and the ceilings about 1.2 times.

## Reading
- The record cannot yet say whether a0 tracks the dark-energy density. Nothing in hand reaches the power line.
- A0ZB3's "flat and rho_DE(z) both NOT EXCLUDED" is what an unpowered sample gives. It is not evidence for either branch.
- This does not yet give cold dark energy a positive property. It names the observation that would:
  - a baryon-mass-controlled a0 measurement from z ~0.45 out to z >= 2.5, with redshift drift below ~0.05 dex;
  - and a rho_DE(z) that evolves, which form B's adopted action does not carry (AZT1).
- If form B keeps a cosmological constant, tracking and flat are the same prediction, and no kinematic survey can
  separate them.

## Hand expectations (frozen), scored
- HE1, every sample UNPOWERED on both footings: **hit**.
- HE2, ratios: **hit**. The ratios are 0.145, 0.27, 0.14-0.16 and 0.12.
- HE3, stat-only also UNPOWERED, with S2 bars-as-95 % closest: **hit**. That row reads 2.76, nearer the line than the
  "near 2" forecast.
- HE4, N in the thousands to tens of thousands: **missed**. With the level free and reach to z 2.5, N is only 205 at
  0.20 dex and 1,932 at 0.614. The systematic ceiling of a few hundredths of a dex was **hit**: it is the real barrier.

## Files
`A0ZB5_CRITERIA.md`, `DEPARTURE_D1.md`, `a0zb5.py`, `a0zb5.out` / `.json` (run 2), `a0zb5_run1_K2FAIL.out` / `.json`,
`a0zb5_MUTATE.out` / `.json`, `A0ZB5.lean` / `A0ZB5_lean.out` (exit 0), `A0ZB5_MUTATE.lean` / `A0ZB5_MUTATE_lean.out`
(exit 1), `README.md`.
