# MGP1 FROZEN CRITERIA: do lone pairs of equal-size galaxies move as slowly as galaxies that fall with their halos should?

2026-12-22. Committed alone, before any script of this lane and before any velocity difference of these pairs was printed, binned or fitted. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2) graded separately, never pooled. "Cold" always means cold dark energy, never a particle.

## 1. Question
CLF4: form B's equation keeps discs straight if a galaxy falls together with its held halo; the price is a slow fall. LGF1: one pair (Milky Way and Andromeda) cannot tell. Here about 1,600 lone pairs within 500 kpc, in DESI.

## 2. Not blind to
- CFG30: 1,830 pairs of the 2MRS survey have speeds of 238, 196, 170 km/s from near to far; an ordinary halo model was too fast on first-approach orbits and about right on round ones. Orbits decided everything there. Hence the simulated universe here.
- CLF4 and LVM1: small companions of lone galaxies, 7.5 to 7.7 errors against a fully soft clock on the main sample, 2.5 to 2.7 on the weakest. RBS1's hosts have no equal-size neighbour, so these pairs are not in it. CLD05 and WFI2 used the same simulation.
- Literature (abstracts): isolated pairs in other catalogues show a peak near 150 km/s in space (arXiv:2003.05940, arXiv:2112.03637).
- Seen before freezing: counts only. z < 0.13: 3,247 lone pairs; 218, 386, 512, 477 at 50-100-200-350-500 kpc.

## 3. Data
DESI DR1 BGS group catalogue v1.0 (position, redshift, flag, LOGMSTAR, magnitude; its groups are not used). Measured redshifts only. Flat 0.3 / 0.7, H0 70. Simulated universe: UniverseMachine DR1 on Bolshoi-Planck, z 0.19, on disk; its star masses put on DESI's scale by number per volume (WFI2's code, sample "near"/"far"). It stands for a world in which matter moves as light says.
- **Pair:** two galaxies, 0.02 < z < 0.13, log star mass 10.6 to 11.4, at most 0.5 dex apart, projected distance R 50 to 500 kpc, |dv| < 1000 km/s, dv = c dz / (1 + z).
- **Lone:** no third measured galaxy above the lighter one's mass less 0.4 dex within 1 Mpc (projected) and 1500 km/s of either; no unmeasured target as bright as the fainter one within 300 kpc of either.
- The simulation gets the same rules: three lines of sight, one galaxy in five unmeasured, 15 km/s of error in dv.

## 4. Measurement
Four rings: 50, 100, 200, 350, 500 kpc. In each: dv x (10^11.3 / total star mass)^(1/3), a Gaussian of width s plus a flat floor with free share (likelihood). Simulated pairs are weighted to DESI's distribution in total star mass (0.2 dex). **D = s(DESI) / s(simulation)** per ring. Errors: 500 bootstrap draws of the pairs, both sides.

## 5. The slow fall
Two galaxies with ordinary mass b = 1.3 star masses, light's mass M(<d) (halo of the simulation, NFW, concentration 9), held halo m b, distance d, clock stiffness mu_K, h = (1 + mu_K d) exp(-mu_K d):
  d'' = -G/d^2 [M_1 + M_2 - S(t) h (Q_1 q_2 + Q_2 q_1)] + (sideways motion) + Lambda,   Q = M - b,   q = m/(1 + m).
- m = rule 6's halo (LGF1), but no more than the ordinary matter can hold against the other galaxy's clock: d sqrt(a0 / (G Q_other)) (LGF1's blind reader).
- S = 0 before the clock goes soft, 1 after. **Voting history: soft since redshift 0.5** (as LGF1, CTS1), that is 4.2 Gyr before the median pair.
- **Forecast:** all simulated true pairs (each the other's nearest galaxy of its size, d up to 4 Mpc) start with their simulated places and velocities and run 4.2 Gyr forward, once with and once without the push, projected in random directions. **p = s(push) / s(no push)** per ring, by the same fit. No friction, no merging in either run.
- **Reported, no word:** always soft, by speeds scaled with the root of the pull at the present place.
- Grid mu_K = 0, 0.5, 0.76, 0.95, 2, 3.5, 6.3, 10 per Mpc.

## 6. Grade
ln D = ln p + ln A. A = common factor for the weight of light's halos, ln A = 0 +- 0.12 (25 per cent in mass). Each ring's error: bootstrap plus 0.05. **S = root of the least chi-square over A.**
RULED OUT: S >= 5. STRAINED: S >= 3. ALLOWED: below. **The weakest voting row counts.** Without push the main row must be ALLOWED, else NOT EVALUABLE.

Voting rows: main; held halo m = 3 everywhere (about what measured rotation curves need at 30 kpc); clock acts on the stars 0.5 Gyr late; z < 0.10; third galaxy allowed only below 0.6 dex; |dv| < 1500; both redshifts from DESI itself; pairs run backward 4.2 Gyr without push and then forward with it, instead of forward only.
Reported without vote: m = 1 (measured rotation curves forbid it); ln A free to 0.24; red and blue pairs; star mass halves; soft since redshift 0.25.

**Words per footing:** NO ROOM (RULED OUT at every mu_K up to 3.5); FLOOR x (RULED OUT at 0 and up to x); CANNOT TELL. CTS1's window: the line at 0.95 (canonical), 0.76 (alt).

## 7. Checks, before any real speed is read
(a) A round and an e = 0.8 Kepler orbit come back to 1e-3; run forward and back returns the start. (b) At mu_K 1000 the push does nothing. (c) The fit gives planted widths back within 3 per cent, errors cover 0.60 to 0.76. (d) The run without push changes s by less than 15 per cent in each ring, else the backward row becomes the main one. (e) **Power:** made-up DESI samples of the real size with no push read ALLOWED in at least 90 of 100; with the push of CTS1's window the S found is printed; if a world with mu_K 0 reads ALLOWED in more than 20 of 100, the lane is marked WEAK TEST.
After: (f) one member shifted by 6000 km/s: no Gaussian. (g) MUTATE, push of the opposite sign, separate outputs: S at mu_K 0 must change by more than 2. (h) A second program written blind from this file: D within 5 per cent or 1 error, p within 0.07, same words. (i) Lean: the push law's bounds and the closed form of S; false twins fail.

## 8. What may be said
- RULED OUT: many pairs move faster than the slow fall allows at that stiffness. That closes CLF4's way out for soft clocks, not form B as adopted, whose rules carry no slow fall.
- ALLOWED: no evidence for form B. Standard cosmology is the no-push line here.
- Changes are allowed only by an amendment, committed before real speeds are read.

**Expected, written now:** no push ALLOWED 0.8. mu_K 0: RULED OUT 0.45, STRAINED 0.35. CTS1's window: RULED OUT 0.25, STRAINED 0.4, ALLOWED 0.35.

Termination line: MGP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
