**Verdict: the bound stands and the frozen word is computed correctly, but the sentence "no cold component of any kind saves it on the web" is too strong, and "not fragile" is wrong once the cold component is steered by the shear data. Two conditions must be written into it: the clumping of the universe is held at the value of the oldest light, and ordinary matter sits where Newton's web puts it.**

2026-12-22, by the checker. Own programs; the lane's files were read, not changed. Unless marked "read", every number is the checker's. Canonical footing only. "First box" and "second box" are the two sets of random numbers. Information only; kappa = 1/2, 5.41 and L* are FITTED.

## 1. The formula: right

Derived again from TTG1's equations. Newton: lap Psi = 1.5 Om delta / a. Extra pull: lap u, written as a contrast of all matter, is 1.5 Om p / a. So p = -k^2 u a / (1.5 Om), and light sees fb b + p + C. Sign, factor and redshift dependence agree with `ttg1_box.py` (its `pphi`). Light feels the extra pull with weight 1, as the criteria of TTG1 say (matter and light on the same metric, Psi = Phi).

## 2. The extra pull itself: right

Solved again from b with own code (own linear web for the range term and for the pull from outside the box), 50 Mpc, first box.

| | power of p, checker over lane, 13 bands from k 0.13 to 2.9 |
|---|---|
| z 0.5 | 1.000 to 1.017 |
| z 0.25 | 1.003 to 1.041 (largest at k 0.4) |
| z 0.5, other scheme (differences on cell faces, stopped earlier) | 0.973 to 1.009 |

The maps agree wave by wave (correlation 1.00). The lane's solver stops slightly early; this makes p too weak by at most 2 per cent in size, which is kind.

## 3. The minimum: not beaten

Own method (accelerated projected gradient, exact projection, own certificate), same map, flat weights.

| 50 Mpc, z 0.5 | J found | bound |
|---|---|---|
| lane, 128^3, first box (read) | 0.8985 | 0.8755 |
| checker, 64^3 | 0.8935 | |
| checker, 128^3 | **0.8893** | 0.88 |
| lane, second box (read) | 1.8936 | 1.8295 |
| checker, 64^3, second box | 1.856 | |

R agrees band by band to about 0.04. The certificate is not beaten.
One reason given is the wrong way round (DEPARTURES 1). A 128^3 grid is not kinder than a finer one. Every layout on a coarse grid is also allowed on a finer one, so the coarse grid is harsher, and the certificate takes its lowest slope over grid points only. The checker took the lowest slope anywhere in space: the bound is 0.86, or 0.88 with the blur of the boxes themselves. So this costs at most 3 per cent. The numbers stand; the sentence should change.

## 4. The mean amount of cold: a small effect

| cold in the box | J, first box | J, second box | steered fit of section 5, first box |
|---|---|---|---|
| fair share | 0.894 | 1.856 | +30 |
| 1.3 times | 0.850 | 1.774 | +23 |
| 2 times | 0.760 | | +11, still falling |
| 5 times | 0.489 | | |

A 50 Mpc piece of sky differs from the mean by about 0.2 (rough estimate), so 1.3 is already generous: 5 per cent in J.
Much steeper is the strength of the extra pull: J 0.60, 0.22, 0.00 at 0.9, 0.75, 0.6 of it (first box).

## 5. The reading by shear: here is the hole

**Graded choices.** Own fit of the same data with own small fitter (Newton's web 416.50, record 416.5). It returns the lane's numbers: best of the fixed weights +180 (lane +174.7, read), first box alone +103, second +272, smeared over 1 Mpc +113.

**Bands below Newton's power do help.** Fixed weights do not find the trade the data like. The checker let the shear fit choose the cold: at fixed nuisance numbers the misfit is a simple bowl in the band powers, so this is again a problem with one minimum. The nuisance numbers follow along, and powers below Newton's are used where the cold can reach them. "No noise" means that the data are replaced by the best fit of Newton's web, so nothing can be won by fitting noise.

| cold steered by the data | clumping held | clumping free |
|---|---|---|
| first box, real data | **+30.2** | **-33.8** |
| first box, no noise | **+55.7** | **+0.6** |
| both boxes as one sky, real data | **+65.5** | |
| first box, also free beyond z 1.5 | +28.6 | |
| first box, all ordinary matter smeared over 1 Mpc, real data | **-20.1** | |
| the same, no noise | **+10.1**, still falling slowly | |
| gas smeared over 1 Mpc, 8 per cent (stars, cold gas) left in place, no noise | **+11.2** | |
| gas smeared over 0.5 Mpc, 8 per cent left in place, no noise | **+36.1** | |

What follows:
- **Clumping held at the oldest light's value: excluded**, with a margin about 3 times smaller than the graded one (+30 against +103 in the first box, +65 against +180 in both).
- **Clumping free: not excluded.** The cold holds light at roughly twice Newton's power or more, and the amplitude drops to 0.54. Shear alone cannot tell this from Newton's web. The criteria ask that every variant, "free" included, reach 9. For a steered cold it does not. On the lane's own lines that is TENSION, not EXCLUDED. The lane's own trial agrees (-1.9, read).
- **Ordinary matter smeared over about 1 Mpc: at the line, or below it.** Smearing of 0.5 Mpc is not enough. 1 Mpc for all gas is strong, and the fit adds gas feedback on top (log T at its end stop, 8.3), so the gas is partly counted twice. Still, "not fragile" holds only for the three fixed weights.
- *Band by band* (DEPARTURES 9, dropped in 12): it could not close the hole. Its bounds are 1 in nearly every band. Right to drop it.
- *A floor of 1*: the steered cold does use bands far below Newton's power (z 0.5 and 1, k below 0.6). How much of the gain comes from that alone was not run separately.
- *Nothing extra from z 1.5 on* is not kind in every case, since a cold could be smoother there, but it is worth only 1.6 in chi^2.
- *Newton's power on short waves* is kind: with a smooth cold light keeps 2.2 to 5.6 times Newton's from k 2.9 to 7. The table ends at the middle of the last band, **k 2.9, not 3.6**. So "k 3: 1.00" in the output is a grant, not a result.
- *Clumping and feedback left free in the fit*: kind.
- `acw1_match.py` is the right repair. For two boxes it stops about 9 in chi^2 above the checker's solution (490.6, read, against 482.0), so its d is a little too large.

## 6. The two boxes

The factor of two has a simple cause. The second box has too little clumping: Newton's power there is 0.62 of HMcode's at z 0.5 (k 0.5 to 3), against 1.05 in the first. The extra pull grows more slowly than the mass, so its share is larger in a poor box. **The first box is close to a typical piece of sky; the second is not**, and averaging ln R gives it the same weight. Joining by power gives +170 in place of +180: harsh, but little. The word should be read on the first box, or on the sum of powers. The size of the misfit is not known to better than a factor of two. Two boxes cannot give an error bar.

## 7. A limit that is not written plainly enough

A cold component also decides where ordinary matter goes. "Any cold component" was tested on two given webs only. With the less grown web of z 1 put at z 0.5 (law solved again), J falls from 0.89 to 0.58. A cold that slowed the clumping of ordinary matter would do better than the bound says. Galaxies, groups and hot gas limit this, but the lane does not read them.
So "the result rests on the sign and on nothing else" is not right. It rests on the sign, on the place of ordinary matter, on the held clumping and on the full strength of the pull.

The Lean file is sound for what it says: finitely many cells and one total. It does not cover cold placed between the cells (section 3).

## What to run

1. `acw1_match.py` with `free` on alt (canonical exists); print both beside the word.
2. The same with the smeared maps (`bs`, `us_`), both footings, clumping held; and with gas smeared by 0.5 and 1 Mpc with 8 per cent left in place.
3. Each of these on noise-free data (best fit of Newton's web in place of the data). It removes the question of fitting noise and needs no change of the search.
4. The first box alone, and the two joined by power. A third 50 Mpc box, chosen only by its Newton power lying near HMcode's, would be worth more than any other addition.

## Wording the checker can support

"With the clumping of the universe held at the value of the oldest light, and ordinary matter lying where Newton's web puts it, no layout of a cold component within the fair share hides this law from cosmic shear. With the clumping left free, or with ordinary matter smeared over about 1 Mpc, a cold laid out at will can hide it. Such layouts are not like anything known."

## Limits of this review

Steered fits on a 64^3 grid (J there is 0.5 per cent above 128^3), Newton's web only, canonical only, and mostly the first box. The steered cold has free band powers in six maps, more freedom than any real cold component. The smearing is a plain Gaussian blur, not a gas model. Not checked: the boxes' own motion, the reviewed shear program itself, Word B's cut for settled matter, the "held" reading.
