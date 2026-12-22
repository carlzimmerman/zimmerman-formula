# Reviewer B, part 1, blind (G14, G2, rows)

Written 2026-12-22, 13:41, after reading only FROZEN_CRITERIA.md of this lane, line 52 of ARA3's criteria and CSA1's criteria. No output, departure note, result, card or scratch file of the lane was opened.
Told in my task before I started: the smooth recipe is said to meet the line and the real web is said to miss it. That is all I knew.

## 1. How the law changes the CMB (b_lens1.py, b_lens2.py, b_prim.py)

Weak-field equations, from the action by my own variation (they agree with Z1):
Psi = Phi = U + eta; lap U = 4piG rho(all); lap phi = 4piG rho(ordinary) + m^2 eta; lap eta = div[W(|grad phi|/a0) grad phi].
m^2 = xi K0^2 (K/K0)^n / 2 with K = 3H/c. I read K0 as the trace, 3H0/c. (If K0 meant H0/c, the range term is 9 times weaker and every number below gets worse.)
Linear step: light and ordinary matter feel Newton(all) times 1 + f_b W/(1 + a^2 m^2 W/k^2). Two limits: far inside the range it is 1 + f_b W; **outside the range it is 1 + f_b k^2/(a^2 m^2), and W drops out.**

Smooth recipe, web's pull found together with W at every step (W about 36 today, 37 at z 0.5, 47 at z 1; the ordinary pull that counts is 4e-4 to 7e-4 a0):

| lensing power over standard | L 100 | L 200 | L 400 | L 1000 |
|---|---|---|---|---|
| canonical, smooth | 1.057 | 1.110 | 1.223 | 1.63 |
| canonical, web pull 3 times stronger / weaker | 1.046 / 1.069 | 1.083 / 1.143 | 1.150 / 1.323 | 1.36 / 2.08 |
| canonical, slope lowered inside clumps | 1.046 | 1.079 | 1.133 | 1.26 |
| canonical, n = 10 | 1.046 | 1.085 | 1.164 | 1.44 |
| alt, smooth | 1.065 | 1.126 | 1.257 | 1.73 |
| alt, slope lowered inside clumps | 1.052 | 1.090 | 1.152 | 1.30 |

Nearly all of it is light's extra pull at z below 0.5 (at k 0.05 / 0.1 / 0.2 per Mpc: +3 / 12 / 47 per cent at z 0.5, +13 / 49 / 161 per cent today). Growth is small: total matter at k 0.05 +0.07, at k 0.2 +0.95 (canonical), +1.04 per cent (alt) today; at z 2 zero. At z 1100 the law's share is zero for any use. So C1 and the growth half of C4 hold.

Cost to the primary CMB, rough Planck + ACT noise, not the record's likelihood: lens power known to 1.5 per cent with the six numbers held, so **the line of 0.5 is reached at about +1 per cent and is missed by a factor of 50 or more in every variant** (54 at the least, 1300 for the plain smooth recipe). After moving six numbers the cost drops a lot, because without the low-l polarization the lens power trades against tau and the amplitude: 5 to 40 if small scales are tamed, hundreds if not. The price is tau falling by 4 sigma or more, to near its floor of 0.01.
**A refit that lets tau sink is not a fair rescue unless tau is then compared with the low-l polarization (0.053 +- 0.007).**

At L up to about 300 the web hardly matters (range side of the formula, W drops out). At L above about 600 it matters by factors. So I expect a pass by any recipe only if it takes far less extra pull at small scales than the plain smooth one, or if the range term is stronger than I read it.

## 2. How the gate should be judged (written before seeing numbers)

- By the letter: C1 to C4 with the frozen recipe and its frozen brackets (3 times weaker, 3 times stronger, n = 10). Those brackets are part of the letter; a pass at the centre with a miss at a bracket is a miss.
- As physics: the theory is the action, not the recipe. The gate asks what the theory does to the record's CMB rows. If a better solution of the same equations (a clumpy web) exists, it outranks the recipe.
- PASS on the card only if the letter passes AND the clumpy web stays inside the same lines.
- FAILS if the letter fails, or if the clumpy web misses the refit line of 4 by more than all its doubts together (two resolutions or box sizes, and a second route to the lensing, agreeing in the word).
- NOT DECIDED if the letter passes and the clumpy web misses, but the size of the miss depends on box, resolution, gas physics or an untested step that could bring it back; or if only a calculation made after the freeze says FAILS and nobody has repeated it.
- A pass by the letter alone must not be printed as PASS if the lane itself holds a calculation that misses.

## 3. Wide pairs near the Sun (b_g2.py)

The law's slope is taken at grad phi, and lap phi has only ordinary matter on its right side (the range term is nothing at this size). So the outside field is the Galaxy's pull from ORDINARY matter only. The cold part and the law's own extra pull do not enter. A total pull of 1.90e-10 may be used only after turning it back through the law, and only if the law makes all of it: that gives 1.27e-10 (canonical), 1.19e-10 (alt). Here part of the total is cold matter, so the ordinary mass of the disc must be used directly.

Boost of the pull at 10 kAU, 1.5 solar masses, filter 6.978 / 7.234 kAU used twice (by hand and solved agree to 0.001):

| outside pull | canonical, filtered | canonical, no filter (speed) | alt, filtered | alt, no filter (speed) |
|---|---|---|---|---|
| 1.26e-10 | 1.076 | 1.367 (1.169) | 1.081 | 1.425 (1.194) |
| 1.40e-10 | 1.070 | 1.338 (1.157) | 1.075 | 1.393 (1.180) |
| 1.54e-10 | 1.065 | 1.314 (1.146) | 1.069 | 1.365 (1.168) |
| 1.90e-10 put straight in | 1.055 | 1.265 (1.125) | 1.059 | 1.310 (1.144) |

At 20 kAU the filtered boosts are 1.28 / 1.26 / 1.24 / 1.20 and 1.31 / 1.29 / 1.27 / 1.22. Against the bands (1.1614 to 1.1814; 1.1917 to 1.2267) only the low end of the ordinary pull has a chance; 1.54 falls under the band on both footings even with no filter. Expected word: NOT DECIDED if the disc models straddle the band, FAILS if none is inside.

## 4. Rows with the law's pull ADDED to a normal cold halo (b_rows_hand.py)

- SPARC (G10a): too much pull by 0.17 to 0.33 dex in the outer discs. FAILS, both footings.
- X-COP: +0.11 / +0.16 dex at half and one R500 (canonical), +0.12 / +0.17 (alt). FAILS a line of 0.05. It would need about half the cold matter.
- Milky Way: 241 to 248 km/s at 20 kpc where about 190 to 200 is needed. FAILS.
- Galaxy lensing: the law alone already gives the seen signal, so the sum is too high by 0.2 to 0.3 dex. FAILS.
Only a cold share cut by half or more, in galaxies nearly to zero, would save these rows.
