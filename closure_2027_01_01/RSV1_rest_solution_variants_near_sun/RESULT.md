# RSV1 result: no sound reading of the action on record brings the potential at 400 pc down to the measurement. SHAPE ROBUST on both footings. The only layouts that come close need a local surface density below the published range, and they lose the rotation curve beyond the Sun

2027-01-01. [Frozen page](FROZEN_CRITERIA.md) 013539dfb3, committed alone before any program; sha256
`b3bc1b2e0bad5e6e00de37f30c9bd8fc2156bf40c60c65cbc2fa790a04d44a73`. Addenda, each committed alone before its program ran:
[1](ADDENDUM_1_FROZEN.md) 13c32c6c67, [2](ADDENDUM_2_FROZEN.md) c72ae5af04, [3](ADDENDUM_3_FROZEN.md) 276bc12254.
[Departures](DEPARTURES.md) D1 to D5. **Information only: adopts nothing, moves no gate word.** The measurement
(Widmark et al. 2021: W-A 301.8 +- 6.0, W-B 312.9 +- 11.2 km^2/s^2) was seen before. kappa = 1/2, 5.41 and L* FITTED.
Footings canonical / alt, never pooled. Cold dark energy, never a particle.

## The words

| | canonical | alt |
|---|---|---|
| **Frozen page: variants of ODF1's solve** | **SHAPE ROBUST** (lowest sound Phi400 374.0) | **SHAPE ROBUST** (394.9) |
| Addendum 1: disc layouts in published ranges, v_c(R0) held | NONE INSIDE THE RANGES (best 347.5) | NONE INSIDE THE RANGES (348.2) |
| Addendum 2: a heavier bulge and bar carries v_c(R0) | NONE INSIDE THE RANGES (best 343.5) | NONE INSIDE THE RANGES (359.4) |
| Addendum 3: sharper mu, by hand, v_c(R0) held | NOT EVEN BY HAND | NOT EVEN BY HAND |
| Known answers; sabotages | all PASS; S1 to S4, S-A1, S-B1 bite (S-C1 void, D4) | same |

**In plain words.** ODF1's number is not an artefact of how it was solved. Under the action on record the law raises the
pull near the plane by about 1.4 to 1.6 times its Newtonian value at the Sun, whatever the layers look like, because there
the field is mostly the radial pull, which the rotation speed fixes. AQUAL against QUMOND, eps, the grid, the box and
its edge, and the Galaxy's outside field each move Phi400 by 2 km^2/s^2 or less. The only real knob is the ordinary matter.
Thicker layers lower Phi400 by about 65. Shorter discs and a heavier bar, with the rotation speed at the Sun held, lower it
further, to about 325 / 340. To reach 302 the stars and gas within 1.1 kpc of the plane at the Sun must weigh 36 Msun/pc^2,
against McKee et al.'s 47.1 +- 3.4. Even then the rotation speed at 12 and 16 kpc is 11 km/s too low. A sharper
interpolating function, which would change the action, does not help once the rotation speed is held: it lowers the speed
as much as the pull.

## 1. The frozen pass (class A = the action's own reading, D = data in published ranges, H = by hand; COMPUTED, `rsv1.py`)

Phi400 in km^2/s^2 on McMillan's row (mcm) and on MPD2's smallest count (high row at McKee's midplane, hmk); Delta = variant
minus base.

| variant | class | canonical mcm / hmk | Delta | alt mcm / hmk | Delta |
|---|---|---|---|---|---|
| base (ODF1 as solved) | A | 460.0 / 376.1 | 0 | 482.9 / 397.7 | 0 |
| N1 grid twice as fine | A | 460.6 / 376.7 | +0.6 | 483.5 / 398.3 | +0.6 |
| N2 latitude step 8 pc | A | 460.4 / 376.5 | +0.4 | 483.4 / 398.0 | +0.4 |
| N3 outer radius 8000 kpc; N4 edge at 150 kpc; N5 3201 points | A | unchanged to 0.1 | 0.0 | same | 0.0 |
| A2 the action's exact eps form, no taper | A | 460.0 / 376.1 | 0.0 | same | 0.0 |
| B1 all layers thinner | D | 512.6 | +52.6 | 538.0 | +55.1 |
| B2 all layers thicker (0.35, 1.08, HI 0.15, H2 0.08) | D | 397.0 | **-63.0** | 416.9 | **-66.0** |
| B4 thin disc 0.35 alone | D | 435.8 | -24.2 | 457.6 | -25.4 |
| E1, E2 outside field, actual 1.19e-12 m/s^2 | D (estimate) | 459.3 to 460.0 | -0.9 at most | 482.2 to 482.9 | -0.9 at most |
| E2 outside field 0.03 a0, along (overestimate) | D (estimate) | 458.3 / 374.0 | -2.1 | 480.8 / 395.0 | -2.7 |
| C1, C2 combined (B2 + edge + field), f = 1 and 2 | A+D | 395.5 / 374.0 | -64.5 | 415.0 / 394.9 | -67.9 |
| H1 QUMOND, same mu | H | 459.3 / 375.7 | -0.7 | 482.1 / 397.2 | -0.9 |
| H2 eps = 0 | H | 458.5 / 374.8 | -1.5 | 481.3 / 396.2 | -1.7 |
| mu n = 1.5, 2, 3, 5 | H | 392.8 ... 319.7 / 320.4 ... 256.6 | to -140 | 411.5 ... 330.5 / 339.2 ... 274.1 | to -152 |
| McGaugh's RAR function (QUMOND) | H | 445.3 / 366.5 | -14.7 | 468.7 / 388.4 | -14.2 |

No class-A or class-D variant gets within 2 sigma of W-A (313.8) or W-B (335.3) on either row: **SHAPE ROBUST on both
footings.** The form of the rest limit is AQUAL's by the action's terms (page section 2: the flux is a function of a
gradient and need not be curl-free), and QUMOND would move it by under 1 km^2/s^2 anyway. Only the sharper mu functions
(class H) reach the line, and only at the baryons' own masses, which addendum 3 shows is not a fair test.

Known answers: K1 ODF1/MPD2 reproduced to 1e-4 (460.01, 376.15, 482.95, 397.65); K2 Newton 308.03; K3 QUMOND Plummer 4.5e-4,
Kuzmin 3.3e-4; K4 harnesses to 2e-16 and 0. Sabotages: S1 (mu = 1) K1 off by 33 to 43 %; S2 (nu = 1) K3 off by 93 %;
S3 (40 pc) K1, K2 off by 98 %; S4 (layer doubled) K4 off by 1.7.

## 2. Addenda 1 and 2: can a layout of stars and gas do it with the rotation speed kept? (COMPUTED)

Windows, frozen: Phi400 <= 313.8 (W-A) or 335.3 (W-B); v_c(R0) 222 to 240 km/s; baryon surface density within 1.1 kpc
40.3 to 53.9 Msun/pc^2 (McKee et al. 2015, 2 sigma). Under the action McMillan's own baryons give v_c(R0) = 215.7 / 220.9
only, so the discs need more mass or more concentration, and that raises Phi400.

| layout (B2 layers throughout) | Sigma1.1 | canonical Phi400 / v_c(R0) / v_c 12, 16 | alt | verdict |
|---|---|---|---|---|
| Rd1 2.15, Rd2 2.0, bulge x2 (1.78e10), s 1.0 (best inside all windows) | 43.5 | 343.5 / 232.8 / 218, 208 | 359.4 / 238.1 / 225, 215 | W-A +7.0 / +9.6 sigma |
| Rd1 2.0, Rd2 2.0, bulge x1, s 1.0 | 40.1 (just out) | 325.7 / 222.0 / 209, 199 | 341.6 / 227.3 | W-B +1.2 / +2.6 sigma |
| Rd1 2.0, Rd2 2.0, bulge x2, s 1.0 | 40.1 (just out) | 324.3 / 233.7 / 218, 208 | 339.3 / 239.0 | W-B +1.0 / +2.4 sigma |
| **Rd1 2.0, Rd2 2.0, bulge x2, s 0.85** | **35.9 (out)** | **301.8 / 223.8 / 210, 201** | **316.4 / 229.2 / 216, 208** | **meets Phi400 on canonical (alt W-A +2.4, W-B +0.3)** |

Eilers et al. 2019 give about 221 and 212 km/s at 12 and 16 kpc.

**The working combination, and what it costs.** The one layout that reaches the measurement (canonical 301.8; alt 316.4,
inside W-B's 2 sigma) puts every knob at the end of its range at once:
- thin- and thick-disc scale lengths 2.0 kpc (Bland-Hawthorn and Gerhard: 2.6 +- 0.5 and 2.0 +- 0.2; Bovy and Rix 2.15 +- 0.14);
- the thickest layers of the page (0.35 and 1.08 kpc; gas 0.15 and 0.08);
- bulge and bar at 1.78e10 Msun, the top of published masses;
- stellar discs 15 % lighter than McMillan's.

The costs:
- The baryon surface density within 1.1 kpc at the Sun is 35.9 Msun/pc^2. McKee et al. give 47.1 +- 3.4, so this is 3.3
  sigma low. It would be within 1.4 sigma of Holmberg and Flynn 2004's 48 +- 9, but the window frozen here is McKee's.
- The rotation curve beyond the Sun falls 11 km/s below Eilers at 12 and 16 kpc (210 and 201 against about 221 and 212).
  That is the Milky Way failure on record (MWF1) coming back in another place.

By the frozen rules it does not count (D5). So no layout inside the published ranges keeps the rotation speed and reaches
either line on alt. On canonical only W-B is reached, and only with the surface density 0.2 below the window's edge.

Across all 90 layouts Phi400 stays at 1.40 to 1.55 (canonical) and 1.46 to 1.63 (alt) times the baryons' own Newtonian value.

## 3. Addendum 3: a sharper function does not help once the speed is held (class H, COMPUTED)

With mu = x/(1+x^n)^(1/n), n = 2 and 5, no disc mass up to 1.3 times McMillan's reaches v_c(R0) = 229. The highest
speeds are 209.3 and 208.4 km/s (n = 2, McMillan and B2 layers) and 198.7 and 197.8 (n = 5) on canonical, and 213.0, 212.2,
200.2 and 199.3 on alt. Phi400 there is already 419, 364, 376 and 326 on canonical. Extending the scan
to 229 adds about 45 km^2/s^2 more. For the record's n = 1, at 229 km/s Phi400 is 506.5 (McMillan layers) and 442.4 (B2
layers) on canonical, and 511.3 and 445.6 on alt. **NOT EVEN BY HAND** on both footings. The reason: at a fixed rotation
speed Phi400 depends almost only on how the baryons' vertical pull near the plane compares with their radial pull at R0.
In a flattened law both are boosted alike. A round cold halo would add radial pull with little vertical pull, which is why
the round reading passes (MPD5).

## 4. What it means (no vote; Carl decides)

- ODF1's flattened shape near the Sun is forced by the action on record at rest. It is not an artefact of the form, of
  eps, of the grid or box, or of the outside field.
- Within the action the only thing left to move is the ordinary matter. Inside published ranges it cannot bring Phi400 to
  301.8 while the rotation speed is kept. The nearest layout needs local stars and gas about 3 sigma below McKee and
  breaks the outer rotation curve.
- Changing the action's one function does not help either (addendum 3).
- What the data ask for is vertical pull near the plane about equal to the baryons' own, with the extra radial pull coming
  from something that is not flattened. Under this action, that is calm charge that is not at rest in the disc's shape,
  which is the open question of JLY1 (the shape memory) and of CLO1 (motion).

## 5. Tags and limits

- COMPUTED: every number (`rsv1.py`, `rsv1_addendum1.py` to `rsv1_addendum3.py`; sha256 in `SHA256SUMS`). By hand: the AQUAL
  reading of the action's push terms (page section 2, from THE_WHOLE_THEORY section 3 and LCC8 V5, V7, V8, V9). Not re-proved.
  ESTIMATE: the outside-field brackets (no full three-dimensional solve). POSTULATED: every class-H variant. FITTED: kappa,
  5.41, L*.
- One solver (ODF1's, checked against the record's PSR1 solver in ODF1 K5) plus my QUMOND program (K3). The f = 2 solves
  stop at 1e-5 (D2), and they moved Phi400 by 0.6 km^2/s^2.
- Only McMillan-shaped layouts were searched, with the bulge shape kept, and gas surface densities fixed. A layout outside
  this family (for example a local dip in surface density with a ring further out) was not tried.
- No Lean file: no theorem is claimed. Nothing is deposited or pushed.

## Files

[`FROZEN_CRITERIA.md`](FROZEN_CRITERIA.md), `ADDENDUM_{1,2,3}_FROZEN.md`, [`DEPARTURES.md`](DEPARTURES.md), [`rsv1.py`](rsv1.py),
[`rsv1.out`](rsv1.out), `rsv1_results.json`, `rsv1_checks_SABOTAGE_{none,S1,S2,S3,S4}.out`, `rsv1_addendum{1,2,3}.py/.out/.json`,
`rsv1_addendum1_check_SABOTAGE_SA1.out`, `rsv1_addendum2_check_SABOTAGE_SB1.out`, `run_a2_after_a1.sh`, `SHA256SUMS`.
