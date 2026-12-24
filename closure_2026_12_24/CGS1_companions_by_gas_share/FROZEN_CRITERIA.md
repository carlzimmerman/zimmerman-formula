# CGS1 frozen criteria: do the small companions of gas-rich discs move slower too?

2026-12-24. Committed alone, before any companion's speed is set beside a host's gas share. TEST lane. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt, never pooled. Cold dark energy, never a particle. No download: every file was on disk.

## 1. Why
At equal ordinary mass (stars and gas) discs with more gas for their stars turn slower at the edge (GSH1, SWI2). SWI3 could not exclude that the edge speeds of gas-rich discs are read too low. All those lanes used the discs' own rotation. Small companions 30 to 300 kpc out feel the same pull and never touch the disc's own gas.
- **If the extra pull goes with the stars,** companions of gas-rich discs move slower as well.
- **If the law on ordinary matter is right and the edges were misread,** companions of equal ordinary mass move equally fast.

## 2. Known before (not blind)
- RBS1 and its repairs: companions of blue lone galaxies move slower than those of red ones at equal star mass (about 136 against 178 km/s, mass 10.9 to 11.3). Gas-rich discs are bluer, so a trend towards slower companions would not be a surprise. That work never had gas masses, and its hosts were mostly not discs seen in hydrogen.
- GSH1 and SWI2: the discs' own speeds. Counts of this lane (`cgs1_look.out`): they use the companions' speeds only as windows (within 400, and 700 to 1000 km/s), also by thirds of gas share.
- **Not looked at:** any width, spread or mean of companion speeds by gas share.
- Before this page: the models' forecasts, made-up skies on the real places, and the Simba simulation (`cgs1_forecast`, `cgs1_power`, `cgs1_simba`, `cgs1_plant`).

## 3. Hosts and companions (`cgs1_lib.sample`, settings BASE)
- **Hosts:** hydrogen sources of FASHI (signal to noise 6.5 up) and ALFALFA (where FASHI has none), star masses from the atlas on GSH1's scale, one entry per galaxy; ordinary mass = stars + 1.33 x hydrogen, log 9.7 to 11.3; 2,100 to 21,000 km/s; no tilt cut. Redshift: optical where there is one, else hydrogen.
- **Lone:** no galaxy with star mass above the host's ORDINARY mass less 0.5 dex within 500 kpc across and 1,000 km/s. Ordinary mass, so that the cut is the same for gas-rich and gas-poor.
- **Companions:** any other galaxy with a measured redshift (DESI DR1, SDSS, atlas, 2MRS, each once), 30 to 300 kpc across, within 1,000 km/s, **more than 3 arcmin away**, outside 1.2 disc radii.
- **Why 3 arcmin:** the radio beam is 2.9 arcmin wide. A companion inside it adds its own hydrogen to the host's, and only if its speed is close. That fakes slower companions round "gas-rich" hosts. Made-up skies: up to -0.009 without the cut, about 0 with it.
- In hand: 27,874 lone hosts, 10,446 companions round 6,893 of them, 8,743 within 400 km/s.
- **x** = log gas over stars less the middle value at that ordinary mass (GSH1's curve).

## 4. The number
Companion speeds are a Gaussian of width s0 x 10^(a + b x), 25 km/s of error added, over a flat floor of strangers. s0 is the law's own speed for that host and distance; a is free in each 0.2 dex of ordinary mass; the floor's share is free in every cell of ring (30 to 80, 80 to 150, 150 to 300), mass (0.4 dex) and gas share (cuts at -0.15 and 0.15). Fitted by greatest likelihood (`cgs1_lib.fit`). **b is the lane's one number**; the slope to compare is b plus the slope of log s0 on x inside the mass steps. Its error is the largest of: hosts drawn again (200), 40 Mpc cubes drawn again (200), x shuffled among hosts of like mass (200).

## 5. Forecasts
From the models at the companions' own places, star masses with 0.12 dex of error allowed for (`cgs1_forecast.out`), then through the reading: **read = 0.91 x true + 0.012** (Simba's sky, eight models planted, left over 0.005; Simba's own halos come back at -0.060 against -0.064 by that line).

| model | true | read |
|---|---|---|
| the law on ordinary matter alone, both footings | +0.004 | **+0.016** |
| ordinary halos set by star mass: lensing / Moster / Behroozi | -0.063 / -0.078 / -0.070 | **-0.045 / -0.059 / -0.052** |
| ordinary halos set by ordinary mass | +0.006 | +0.017 |
| calm-charge form, eta 2, lam 0 / 0.47 (both footings within 0.001) | -0.043 / -0.047 | -0.027 / -0.031 |
| calm-charge form, eta 0 | +0.003 | +0.015 |

Forecast error: the listed shifts of the inputs in quadrature, with 0.006 for half the shift of the line and 0.005 left over (law 0.014, halos 0.014). Expected error of b: 0.011 to 0.013.

## 6. Words, one per footing
A model with miss z (error of b and of the forecast in quadrature) **FITS** at |z| up to 2, is **STRAINED** from 2 to 3, **BREAKS** above 3.
1. **THE PULL GOES WITH THE STARS**: the law alone does not fit, b lying below it, and at least one halo recipe by star mass fits.
2. **THE EDGES WERE MISREAD**: the law alone fits and none of the three halo recipes by star mass does.
3. **CANNOT TELL**: the law and at least one halo recipe by star mass fit.
4. **NEITHER**: anything else.

"Strict" is added if the losing side is above 3 (for word 2: all three recipes). The calm-charge form (eta 2, lam 0 and 0.47) gets its own FITS / STRAINED / BREAKS beside the word. Word 1 does not rule out the calm-charge form, and no word is a win for or a loss of the theory on record.

**FRAGILE** if any counted row changes the word: companions beyond 1.5 or 4 arcmin; lone cut 300 or 700 kpc; lone margin 0.3 or 0.7 dex; signal to noise 5 or 10; window 700 or 1,500 km/s; out to 200 or 400 kpc; FASHI alone; hosts with an optical redshift only; 15 or 40 km/s of error; one weight per host; one floor share per ring; a level and a slope with mass in place of steps; a slope with distance added.
**Shown, not counted** (they cut the sample or the signal): 30 to 150 and 150 to 300 kpc; near and far halves; low and high mass halves; blue discs only (gas share and colour go together); DESI or SDSS companions alone; the middle speeds of the thirds.

## 7. Before the word
1. **Shuffled gas shares** give b = 0 within 0.003 in the mean.
2. **Companions speed up with the host's ordinary mass:** slope between 0.1 and 0.6 and at least 5 errors, x in the fit.
3. **Planted skies** on the real places come back within 0.008 of their truth.
4. **Sabotage:** speeds of the real companions multiplied by 10^(-0.06 x) move b by -0.06 +- 0.015.

If one of the four fails, no word is given.

## 8. Second program
Written blind from this page by another agent, own code for sample, fit and forecasts; the first program's numbers stay out of its reach and out of the commit titles until it is in. If the words differ, the lane says so and takes the weaker.

Termination line: CGS1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
