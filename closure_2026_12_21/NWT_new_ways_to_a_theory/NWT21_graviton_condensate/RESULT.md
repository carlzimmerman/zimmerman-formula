# NWT21 result: the vacuum as a graviton condensate

## Word: FAILS AT (lensing) (canonical) / FAILS AT (lensing) (alt)

This is about the one published equation (a pressure fluid in Einstein gravity, spheres only). The wider picture has no equation off
spheres and leaves lensing open: **NOT EVALUABLE** on both footings. UNREVIEWED. Information only; adopts nothing.

**In plain words.** The idea is that empty space is a sea of very soft gravitons, and that ordinary matter pushes some aside. The reaction
is said to be the extra pull seen in galaxies. Two papers give the size of that pull by counting gravitons, and one writes it into
Einstein's equations as a pressure. That is a real equation, but only for a perfectly round galaxy. It makes a clear prediction: pressure
of this kind pulls on stars but bends light only half as much as an equal pull from mass would. Measurements of light bent by galaxies
show the full amount. One can escape by saying the reaction is mass rather than pressure, but the counting argument does not say which,
and it gives no rule for flat galaxies, pairs of galaxies or anything that moves.

## Was it already answered?

Partly. The pull on a sphere, g_B + sqrt(a0 g_B), is Verlinde's and Hossenfelder's, graded in CFG117, CFG231, HZN1 and HZN2. The
pressure form of arXiv:1707.09945 was only listed (`campaign_fresh_gravity/CFG231_FROZEN_CRITERIA.md:86,89,297`). Half lensing was already
excluded for another theory (LRAR1, section 5). New here: the source equations read, the lensing ratio for this fluid, a fit that lets
stellar masses move, and the proof of what the premises leave open.

## Steps

| step | canonical | alt |
|---|---|---|
| 1. Equation | exists for static spheres; **not determined** beyond them | same |
| 2. Shape, spheres | at most 0.097 dex above the law, at g_N = 2.25 a0 | same |
| 2. Shape, discs | two rules equal on spheres differ: 1.63 / 1.08 / 0.93 in the plane at 0.5 / 1 / 2 disc scales; vertical pull 0.11 at (1, 0.1) | same |
| 3. Two bodies | forces differ by 54 % for 7e10 and 1.5e10 Msun; the fluid must carry it, no equation says how: NOT EVALUABLE | same |
| 4. Saturn | as written 1.05e7 x the bound; zero with the hand switch inside 4256 AU | 1.16e7 x; same |
| 5. Lensing, Delta chi^2 (breaker 9) | **+23.4** | **+19.2** |
| 6. Cold share | none supplied | same |

**1.** The equation is E1 in CANDIDATES.md. The authors say no solutions with rotational symmetry are known, that numerical factors are
estimates, and that directions are not given. Even for spheres the count fixes the pull only: any share s may sit in pressure and the
rest in energy density. The sphere rule also cannot be summed over the parts of a body (Lean `not_additive`).

**5.** Dark lensing / dark dynamics = 1 - s/2, so 1/2 for the published form (Lean; an integral check agrees). Against Mistele et al. 2024
(15 bins, all in the authors' stated range), relative to the same pull with full lensing:

| treatment of a common shift in baryon mass | canonical | alt |
|---|---|---|
| none | +390.7 | +321.4 |
| prior 0.1 dex | +46.1 | +38.4 |
| **prior 0.2 dex (frozen)** | **+23.4**, needs +0.58 dex | **+19.2**, needs +0.52 dex |
| prior 0.3 dex | +18.9 | +15.4 |
| free | +15.2, at 3.9 x the baryon mass | +12.3, at 3.4 x |

So the shape alone disfavours it, and the shift it wants is 2.9 / 2.6 times the prior. Cross-check with Brouwer et al. 2021: +114.8 /
+99.0, but neither model fits that table well (chi^2 76 / 69 for 15 points at best).

**Rescue tried once.** Put the reaction in energy density (s = 0). Lensing is then full. For a point mass this is CFG231's B1 / B2, whose
record is: shape misses that lane's target, 1e7 at Saturn without a mask. It is not the published equation, and it needs a halo's worth of
real energy density, so NWT1's bound then applies to it.

**6.** The ratio 5.77 comes from putting "baryons = 0.05 of the dark energy" into a formula whose inputs dropped factors of order one. With
0.0493 / 0.685 the same formula gives 4.70. It describes today, not redshift 1100, where dark energy is 1.2e-9 of the total. The authors
limit the model to the present, and the pressure form adds no energy density that could act as cold dark energy.

**7. Response.** Against NWT1's premises:
- The published form **escapes P1**: the pull comes from pressure, not from the medium's mass density. No density bound follows.
- The price: at 10 / 30 / 100 kpc of 1e11 Msun the pressure is 7.6e4 / 8.4e3 / 7.6e2 (canonical) and 8.3e4 / 9.2e3 / 8.3e2 (alt) times the
  dark-energy density. A pressure above the energy density breaks the dominant energy condition.
- Nothing is said about how the fluid moves, so P3 to P6 cannot be checked. If it answers in its own time 1/H = 14.5 Gyr, that is 99
  times longer than a galaxy at 200 km/s takes to cross 30 kpc, and it cannot follow. If the freed gravitons answer in r/c, it can. The
  papers use both energies and do not choose.

## Free pieces

a0 (scale argued, the 1/6 matched), the crossover function, the switch radius, the pressure share s, a rule off spheres, the fluid's
equation of motion.

## Missing for the wider picture

A covariant action or an equation of motion for the condensate that gives its full stress for any baryon distribution.

## Limits

- Only the two papers named in CANDIDATES.md were opened. Later papers of the programme were not; a later action would need a new lane.
- Weak field, areal radius. Lensing data were reduced by their authors assuming ordinary light bending, which the prediction allows for.
- The lensing step was not blind (DEPARTURES.md). The bend of light was not tested on discs, for want of an equation.

## Files

`nwt21.py` (exit 0, 6/6 controls), `nwt21.out/.json`, `nwt21_FIRSTRUN.out` (5/6), `nwt21_MUTATE.out/.json` (light given the full pull: word
becomes NOT EVALUABLE, exit 1), `NWT21.lean` (7 theorems, exit 0, no sorry, standard axioms), `NWT21_MUTATE.lean` (all 7 altered statements
fail), `compile.sh`, `compile.txt`, `compile_MUTATE.txt`, `DEPARTURES.md`. Lean certifies the algebra, not the papers' premises.

Termination line: NWT21; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
