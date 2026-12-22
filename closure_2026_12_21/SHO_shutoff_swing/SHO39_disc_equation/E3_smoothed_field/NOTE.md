# E3: the law reads a field smoothed over one length
**Verdict: MISS. No member tried beats the round relation on set A. The best, one length of 0.3 kpc, loses to it by 48 in -2 ln L (clean sample), though it beats the action's field by 13.
That length is about 9000 times what the wide binaries allow and 4 to 5 times what the smallest classical dwarf allows if it is to keep half its extra pull.** Information only; no gate word moves; kappa = 1/2 FITTED.
## The equation and what was already settled
Phi = phi_N + chi, lap chi = K div[(nu(|grad K phi_N|/a0) - 1) grad K phi_N], K = (1 - l^2 lap)^-1. It follows from the action of SFA1 (closure_2026_12_08), which settled: the filter must act on both sides, else there is no action (the response would not be symmetric); no new moving field in the static theory; the local kernel has no length that passes binaries and planets; a Gaussian passes at 6.98 kAU (0.034 pc), at the edge, inside a lane whose own frozen word is NOT EVALUABLE. SFR1: put into the khronon theory, any low-pass filter makes the clock's negative charge grow without bound at short waves. So this class starts without a healthy relativistic form.
## Checks (`e3_check.out`)
l = 0 returns the quasi-linear field to 4e-12. Point mass, l = 1 kpc: 0.88, 0.98, 0.995 of the law's extra pull at 5, 10, 20 l. l = 10 disc lengths: the disc's extra pull is that of a smoothed point mass within 9 per cent at 0.25 Rd and 2 per cent at 8 Rd. Derivatives of the field-dependent lengths agree with finite differences to 1e-5 or better.
## Set A (`e3_real_*.out`; every row is in parts/trials_E3.tsv). Gain over round / over the action's field
| member | constant | clean | inside | beyond | leftover T inside, beyond |
|---|---|---|---|---|---|
| quasi-linear, control | l = 0 | -66 / -5 | -7 / 0 | -56 / -5 | -0.61, -1.96 |
| smoothed both sides | l = 0.1 kpc | -54 / +7 | -1 / +6 | -52 / -2 | -0.69, -1.96 |
| **smoothed both sides** | **l = 0.3 kpc** | **-48 / +13** | **+1 / +8** | **-48 / +3** | **-0.89, -1.90** |
| | l = 1 kpc | -90 / -29 | -18 / -11 | -63 / -12 | -1.40, -2.08 |
| | l = 3 kpc | -181 / -120 | -53 / -45 | -137 / -86 | -1.73, -2.84 |
| kernel four times | l = 0.3 kpc | -50 / +12 | 0 / +7 | -49 / +2 | -0.92, -1.89 |
| only the extra pull smoothed (no action) | l = 0.3 kpc | -56 / +6 | 0 / +8 | -54 / -3 | -0.93, -2.00 |
| only what the law reads (no action) | l = 0.3 kpc | -49 / +13 | -1 / +7 | -45 / +6 | -0.57, -1.86 |
| bounded sharpening, short-wave gain 1.5 | l = 0.3, 1, 3 kpc | -90, -102, -90 / -27, -40, -28 | -19, -25, -18 | -66, -75, -70 | -0.3 to -0.5, -1.9 to -2.0 |
| length only below a0, l^2/(1 + y^2), y = g_N/a0 | l = 0.1, 0.3, 1 kpc | -59, -52, -85 / +3, +11, -23 | -4, -1, -20 | -52, -46, -55 | -0.6 to -1.2, -1.9 to -2.0 |
| l^2 = 2.45 c^2 abs(phi_N)/tide | c = .1, .2, .3, .45 | -84, -153, -235, -337 / -23 to -276 | -24 to -156 | -55 to -123 | -0.4 to +1.0, -1.9 to -1.2 |
| l = c abs(phi_N)/g_N | c = .05 (larger c stopped) | -82 / -20 | -49 / -42 | -23 / +28 | +0.65, -1.33 |

On the sample "all", l = 0.3 kpc reads +2 / +35. "Size if free" for l = 0.3 kpc is +0.17 +- 0.24 (clean): the data want almost none of it. Only on ideal discs (`e3_ideal.out`, `e3_more.out`, `e3_tide.out`): l = c g/tide, l = c times the local MOND radius,
two lengths from tide eigenvalues. They rise outward, or have a sharp dip or a steep step near 2 disc lengths, so they were not scored.
Rows scored before 21:12 used the shared fit as it was then; it changed at 21:11 and moved the action's clean number from -61.1 to -62.4. Repeat for l = 0.3 kpc (`e3_again.out`): clean -49 / +13; with no mass-to-light gradient -59 / +11.
## Why the class fails
- **One length.** For a point mass at low acceleration, smoothing changes ln V by -l^2/R^2 (+(a-1) l^2/R^2 for sharpening with short-wave gain a; leading order). So smoothing always makes the curve rise outward, the same sign as the action's own effect, which the data already refuse. On ideal discs the deficit grows with l at every radius out to 6 disc lengths, for five lengths and three accelerations. Numerical, not a theorem for every kernel.
- **Sharpening** has the sign the outer discs ask for. A fall of 3.5 per cent from 2 to 5 lengths, plus undoing the action's rise of 3, needs l sqrt(a-1) near 0.56 disc lengths (leading order). Disc lengths in set A run from 0.18 to 18.8 kpc, so one l cannot do it, and the scores agree. A true l^2 < 0 is ill posed: K = 1 + k^2 l^2 grows without bound at short waves, and its inverse form has a pole at k = 1/l.
- **Lengths from the potential** have an action (a multiplier imposes psi - l^2 lap psi = phi; varying l adds one more source term, included). With l = c r the point-mass law holds at low acceleration, and exactly at all accelerations if the function nu is re-chosen (`nu1c`; needs c^2 < 1/2). On a perfectly smooth disc c = 0.2 gives the wanted shape: -0.054, -0.044, -0.030, -0.026 at 1, 2, 4, 5 lengths. On real discs it scores -153, worse with larger c. The term from varying l reads second derivatives of the density and makes the curves three times as rough.
  It is dead for a second reason: it needs the absolute potential. With c = 0.3 an outside potential of (100 km/s)^2 multiplies the extra pull of a 1e10 Msun point mass by 1.2 to 1.9. For the Sun the Galaxy's own potential, about (180 km/s)^2, gives 470 a0 at Saturn and 7000 at Mars
  (`e3_sun.out`), against limits of 7e-5 and 1.5e-5.
## The price of one length (`e3_limits.out`, `e3_sun.out`; H = this kernel, G = Gaussian)
| gate | what it wants | against 0.3 kpc |
|---|---|---|
| G2 wide binaries in the band | l about 7 kAU = 0.034 pc (G); no length for H (SFA1) | 9000 times too long; binaries become Newtonian |
| Sun: quadrupole, planets | l at least about 6.5 kAU (G) | passes: extra pull below 1e-10 a0 |
| G6 Pal 4 | l at least 20 to 30 pc (G, SHO25); Pal 3 and Crater ask for no smoothing | passes Pal 4, turns Pal 3 Newtonian |
| dwarfs, Leo T (120 pc) keeps 90 / 50 per cent of its extra pull | l at most 19 / 65 pc (H), 27 / 75 pc (G) | keeps 7 per cent |
| median of 24 dwarfs keeps 90 / 50 per cent | 75 / 260 pc (H), 100 / 300 pc (G) | keeps 43 per cent |
| G10a line, change added linearly / in quadrature (set-A discs taken as round) | 60 / 200 pc (H), 75 / 240 pc (G) | change of 0.046 dex (canonical), 0.049 (alt), over either line |
Discs tolerate up to about 0.1 kpc without noticing and gain nothing that matters. The dwarf rows use masses and sizes only; no dwarf fit was made.
## Predictions of the best member
Light feels the same Phi, by construction of the record's lift: at 30 kpc and beyond the law is kept to 0.1 per cent. Vertical pull of a Milky-Way-like disc at R = 8, z = 1.1 kpc: 98 Msun/pc^2 against 101 without smoothing and 69 for Newton (`e3_vertical.out`); the record's measured 66 stays far off.
## For the lead: where the action's -61 comes from (post hoc, descriptions only)
- Give every galaxy the quasi-linear effect of a perfectly smooth exponential disc with its own R/Rd and GM/(Rd^2 a0) (`e3_ceiling.out`): it ties with the round relation (-0.4 clean, +7 inside, -10 beyond), +61 over the action's own field.
  So the data do not refuse the flattening effect of a smooth disc. They refuse the larger, galaxy-by-galaxy effect of the mass models.
- It is not small ripples: smoothing T over 1, 2 or 4 disc lengths changes nothing (-62, -62, -63; `e3_smoothT.out`).
- It is mostly gas-rich discs (`e3_who.out`). There T/2 is -0.13 to -0.30 at one disc length, against -0.06 to -0.08 for the smooth disc. UGC00731 alone carries 25 of the 61. Without the three largest gains 35 of 61 remain.
  My first guess was that the ring-by-ring gas models are at fault. **Tested below: they are not.** The stellar disc length is simply the wrong ruler for a gas disc that is flat and several times larger.
## Follow-up: is the action rejected because of ring structure in the gas? NO
**With smooth gas the action still loses to the round relation by 62 to 64 in the clean sample and by 46 to 49 beyond two lengths (rings: 62 and 51). The rings follow the real gas; they are not the cause.**
- **Smooth gas** (`e3_gas.py`, `e3_gas_show.out`): Sigma = S0 exp(-(R/h)^n)/(1 + alpha exp(-R/0.4h)), four numbers, n from 1 to 8, 0.3 kpc layer, fitted to signed V_gas^2. Total mass is held near 1.33 M_HI; without that, about 20 of 57 fits ran away to absurd masses outside the data.
  V_gas is met to 2.0 km/s rms (median; 6 per cent of its maximum), worst 10.4 (NGC2841) or 15 per cent; the rings reach 0.15. Sigma smooth over rings at 0.5, 1, 2 Rd: median 0.98, 0.96, 1.00, scatter about 15 per cent.
- **The action's effect hardly moves** (`e3_actscore_look.out`). Median T/2 at 1 and 2 Rd: -0.088, -0.044 (rings), -0.086, -0.041 (smooth). Gas-rich 20: -0.143, -0.085 against -0.143, -0.087. UGC00731 at 1 Rd: -0.295 against -0.300. Per galaxy the rms change in ln V is 0.003 (median), 0.029 at worst (UGC01281).
- **Ring test:** SHO23's ring fit applied to the smooth disc's own V_gas returns the smooth disc's effect to 0.001 (median), 0.020 at worst. My solver run on the rings returns the stored T exactly.

| gain in -2 ln L | clean | clean inside | beyond | all |
|---|---|---|---|---|
| action over round, SHO23's rings | -62.4 | -7.4 | -50.8 | -34.1 |
| action, smooth gas, round part keeps SPARC's V_gas (A) | -63.5 | -9.0 | -48.6 | -36.3 |
| the same, no mass-to-light gradient | -71.1 | -14.4 | -46.3 | -55.6 |
| action, smooth gas, smooth pull in both theories (B) | -62.1 | -8.0 | -45.8 | -37.2 |
| settling rule (tau 0.02) over round, rings / A / B | +31.7 / +34.4 / +34.5 | +13.1 / +14.5 / +16.0 | +11.8 / +11.7 / +9.6 | +64.2 / +67.1 / +67.2 |
| settling rule without its three best galaxies, rings / A / B | +17.0 / +17.1 / +16.8 | +6.1 / +6.5 / +7.0 | +2.9 / +3.2 / +1.5 | |

- Size of the action's effect with smooth gas: -0.24 +- 0.30 clean, -0.88 +- 0.28 beyond, as before.
- **What stays weak.** Three galaxies carry two thirds of the clean loss: UGC00731 -26, UGC02259 -11, NGC3992 -6. Without them -20 (A), and inside two lengths the action then wins by 6. Beyond two lengths -25 remains.
- **The settling rule survives smooth gas**, but its gain in each zone alone falls below 9 without its three best galaxies. That was already so with the rings.
- **Published HI** (`e3_hi.out`): no full radial profile was reached as numbers. For 12 set-A galaxies Swaters et al. (arXiv:astro-ph/0204525) print the mean HI density inside 3.2 disc lengths and the radius of 1 Msun/pc^2, read through a web reader, not checked against the PDF. Rings over published: 1.10 (16 to 84 per cent: 1.00 to 1.42) and 0.99.
  UGC00731 5.2 against 5.5, UGC07524 4.2 against 3.9. High: UGC01281, UGC04278, UGC07232 (1.4 to 1.6). Of the eight galaxies asked for, only UGC00731 and UGC07524 are in it. These are integrals: they do not test a central hole. THINGS tables (Leroy et al. 2008, arXiv:0810.2556) could not be opened.
- **Limit.** This clears the ring fit, not SPARC's V_gas itself. A wrong V_gas (distance, inclination, missing molecular gas) would pass through both versions.
## What would change the verdict
A kernel that is sharp for ripples yet leaves dwarfs alone needs a length that follows the galaxy; the only fields found that supply one need the absolute potential or second derivatives of density. Not tried: smoothing inside AQUAL (within 0.003 of quasi-linear beyond one disc length without smoothing), kernels in time, two lengths.
New gas maps of UGC00731 and UGC02259 would test the clean loss most directly.
## Rerun (from this folder)
`python3 e3_check.py; python3 e3_ideal.py; python3 e3_more.py; python3 e3_tide.py; python3 e3_limits.py; python3 e3_sun.py; python3 e3_vertical.py`; set A: `python3 e3_real.py fixed` (or pot, mix, sharp, sides, low); `python3 e3_again.py; python3 e3_ceiling.py; python3 e3_smoothT.py; python3 e3_who.py; python3 e3_look.py E3_pot_c0.1 E3_pot_c0.2`. Gas: `e3_gas.py fit 0 1`, `e3_gas.py show`, `e3_act.py 0 1`, `e3_hi.py`, `e3_actscore.py look`, `act A`, `act B`, `settle A`, `settle B`, `settle rings`.
Departures: some short ideal-disc jobs ran beside the set-A job; the group "mix" was stopped after one of four values.
