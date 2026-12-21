# SUN1 FROZEN CRITERIA: can the Sun's speed or its distance from the centre close the outer-disc excess?

2026-12-21. Committed before any script or number of this lane. Information only; no gate word moves; adopts nothing. kappa = 1/2, 5.41 and L* FITTED.
Footings canonical / alt never pooled. Rule 6 stays ADOPTED.

## 0. Known before this file (not blind)
- GDL1 (origin 98cb370312): from 12 to 18 kpc Cepheids and giants (measured density scale length) both lie above form B: s = 1 canonical +15.4 / +15.2 km/s, alt +8.8 / +8.6; over the top of the baryon band canonical
  +9.0 / +8.8, alt +2.3 / +2.2. Errors 4.4 (Cepheids) and 5.4 (giants). Inside, at 8-11 kpc, the Cepheids lie -0.8 (canonical) and -6.4 (alt).
- Both use one frame: R0 = 8.122 kpc, Sun (12.9, 245.6, 7.78) km/s. Near the anticentre a star's rotation speed moves almost one for one with the Sun's, so about -15 km/s is needed.
- Published values, read at source before this file:
  - Sgr A* proper motion along the plane 6.411 +- 0.008 mas/yr (Reid & Brunthaler 2020, arXiv:2001.04386). Sun's speed = 4.74047 x 6.411 x R0.
  - R0: 8.275 +- 0.009 +- 0.033 (GRAVITY 2021, arXiv:2101.12098, whose Table 3 also revises the 8.122 used here to 8.231); 8.178 +- 0.013 +- 0.022 (GRAVITY 2019, arXiv:1904.05721);
    7.946 +- 0.050 +- 0.032 (Keck, arXiv:1907.10731).
  - Masers, no Sgr A* (arXiv:1910.03357): R0 8.15 +- 0.15 kpc, Sun 247 +- 4 km/s, angular speed 30.32 +- 0.27 km/s/kpc. VERA (arXiv:2002.03089): R0 7.92 +- 0.16 +- 0.3, 30.17 +- 0.27 +- 0.3.
- Expectation: the Sun cannot close it, and the newest values make it worse.

## 1. Setup
Tracers, cuts, estimators and form B curve exactly as in CEH1 and GDL1, code imported unedited, only the frame changed. Giants' h_nu 1.49 kpc at 12-18 kpc and 3.01 at 8-11. E = mean of V - form B over the bins of a zone
(OUT 12-18, IN 8-11 kpc; giants within 30 degrees of azimuth). Form B read at R x 8.122 / R0, as MWB1 does.

## 2. Tests
- **S1 what is needed.** E recomputed in the frames of section 0 and in (8.122, 230). Needed speed = the Sun's speed at R0 8.122 that brings the inverse-variance mean of the two tracers' E_out to (a) zero at s = 1, (b) the top of the s band; and the
  needed R0 if the Sgr A* motion is kept. Pulls against four sources: GRAVITY 2021, GRAVITY 2019, Keck (each with the Sgr A* motion), masers (direct). VERA printed, too loose to count.
- **S2 our own stars, no Sgr A*.** Free the Sun's velocity together with rotation, radial and vertical motion and scatter in every radial bin (Cepheids 6-18 kpc). Error: jackknife over ten azimuth sectors. Systematic: largest shift among distances x 0.96 and
  1.04, R0 7.946 and 8.275, azimuth within 45 degrees, R 6-11 and 11-18 alone. Giants the same way on cell means (6 to 18 kpc, within 60 degrees, parallax S/N > 10), information.
- **S3 shape.** A wrong solar speed moves all radii nearly alike. D = E_out - E_in per tracer and footing. Error: bootstrap, plus Cepheid zero point (CEH1's pair) or the giants' h_nu, distances and tilt term.
- **S4 best case for form B (information).** Sun's speed, baryon scale s (inside the census band) and a Cepheid distance factor (1 +- 0.07) all free: best chi2 to the binned speeds of both tracers from 8 to 18 kpc, with a 3 km/s
  floor per bin, and the solar speed it asks for.
- **S5 frame spin (information).** The proper-motion error that would mimic the needed shift.

## 3. Words
- **SOURCES:** CANNOT CLOSE if the needed speed is >= 3 sigma from each of the four sources; CAN CLOSE if within 2 sigma of any; else PARTLY. Given per footing for (a) and (b).
- **OWN STARS:** AGAINST if the needed speed is >= 3 sigma (statistics and systematics together) from S2's Cepheid value; ALLOWED if within 2; else WEAK.
- **SHAPE REMAINS** if D >= 5 km/s and >= 3 sigma for the Cepheids; SHAPE GONE if D < 2 sigma for both tracers; else SHAPE UNCLEAR.
- **Lane word** (canonical, target a): THE SUN CANNOT CLOSE IT if SOURCES says CANNOT CLOSE and the shape is not GONE; THE SUN CLOSES IT if SOURCES says CAN CLOSE and OWN STARS is not AGAINST; else PARTLY. Alt gets its own word by the same rule.
- If the newest frame makes the excess larger, the record says so with the numbers.

## 4. Checks
KA1: the base frame returns GDL1's E_out for both tracers to 0.05 km/s. KA2: mock Cepheids at the real positions, with 6 % distance errors and a Sun at 230 and at 255 km/s, return the planted speed within 2 sigma of the mean of 20.
KA3: the shift of E between (8.122, 245.6) and (8.122, 230) equals the linear response within 0.5 km/s. M1: planting +10 km/s in the Cepheids' rotation at all radii must leave D unchanged within 0.5 and S2's solar speed unchanged within 1.
M2: planting +10 only beyond 12 kpc must raise D by 10 within 0.5. Lean: the word rules on the read values; a false twin must fail.
