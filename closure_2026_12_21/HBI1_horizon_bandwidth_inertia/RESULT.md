# Not a derivation of 1/2. Four postulates about inertia, and several choices about the noise, give the size and the shape of the law with no number fitted: kappa between 0.482 and 0.587 whatever conformal field makes the noise, but not exactly 1/2 without tuning. The formula passes the four frozen data tests. The mechanism fails three tests the criteria did not make: the universe is too young for it, the Sun's own motion breaks it (35 to 66 times over the limit, canonical), and so does lensing.

**kappa = 1/2 stays FITTED.** Theory word **CONDITIONAL**, class **MENU** (other memories give 0.18 to 1.59, so none of these values is a hit). Data word on the canonical footing, the only one the premises cover: **PASSES**, as frozen. That word grades the formula on galaxies and on the planets' own pulls. It does not rescue the mechanism (section 4, items 1 to 3).
Information only; adopts nothing; no gate word moves. Not blind: target, measured values and about 40 hand trials were known before the criteria (194c675fe2). Independent audit in two passes: CONFIRMED WITH CORRECTIONS (AUDIT.md and its addendum). The wording the addendum asked for was put in afterwards and was not audited again.

## 1. The statement

In a universe of dark energy alone the vacuum is slightly warm, so it jostles every body. A body averages this noise over a finite memory, which is shorter the harder it is pulled. **Newton's pull is the pull times the share of the noise that survives the averaging.**

| | premise | status |
|---|---|---|
| B1 | g_N = mu g, mu = share of the horizon's noise that survives averaging over the body's memory | **postulate** |
| B1a | the share is of power, not of rms size, and it is a mean over imagined universes: one body sees one frozen draw | **postulate** |
| B1b | g is the outside pull on the body as a whole, measured against the cosmic rest frame | **postulate** |
| B2 | the memory fades by the Doppler factor: weight (g/c) exp(-g t/c) | **postulate**. Given that fading multiplies over successive times and starts at rate g/c, the form is forced (Lean) |
| B3 | the noise is what a resting clock in its ground state absorbs in de Sitter space from a free, massless, conformally coupled field, read through the field itself (scalar, spinor), the field strength (light) or the tidal field (gravitational waves) | spectrum: textbook. **Which field**, **counting only the absorbed half**, and **a resting clock instead of the accelerated body**, are choices |
| B4 | H^2 = 8 pi G rho/3, vacuum energy alone | general relativity |

The size of the noise cancels, so no coupling is needed. Counting only what a ground-state clock absorbs is a choice: for the scalar it equals NXI1's flat subtraction, and for the other fields there is no law without it.

## 2. What follows

With y = g/(c H) and S(t) the noise spectrum: mu = [int S y^2/(t^2 + y^2) dt]/[int S dt]. For the scalar field mu = 12 y^2 (ln y - psi(y)) - 6 y, psi the digamma function.

- Weak pull: g_N = g^2/a0, flat rotation curves, v^4 = G M a0.
- Strong pull: 1 - mu falls as (a0/g)^2, at most 3.6 to 4.2 times that.

| field | a0 | kappa | rate of fading that would give exactly 1/2 |
|---|---|---|---|
| scalar | c H/6 | 0.4824 = sqrt(2 pi/27) | 0.965 g/c |
| spinor | 0.17748 c H | 0.5137 | 1.027 g/c |
| light | (11/60) c H | 0.5306 | 1.061 g/c |
| gravitational waves | (191/1008) c H | 0.5484 | 1.097 g/c |
| any conformal field with D >= 1 (unitarity), and any mixture | between c H/6 and (2/pi^2) c H | 0.482 to 0.587 | |
| any mixture of light and gravitational waves | between (11/60) c H and (191/1008) c H | 0.531 to 0.548 | |

**With this memory, the choice of field moves kappa by at most 22 per cent** (Lean: `every_field`, `kappa_every_field`, `mixture`). Light and gravity are the two fields thought to be exactly massless; with only those and this memory, 1/2 is excluded (Lean: `light_and_waves`). The lightest neutrino could be massless too, which would lower the bottom end to 0.514.

**Exactly 1/2 takes one tuned number.** No single field here gives it, and no whole-number mixture of scalar, light and gravitational waves does (Lean: `rational_never_half`, `whole_numbers_never_half`; the record's pi-parity rule says the same). What does: 36.5 per cent light with 63.5 per cent scalar (shares of the noise at zero frequency; Lean, `tuned_mixture`, proves that some mixture works), a memory 3 to 10 per cent off the Doppler rate, or a field of dimension 1.24. Nothing in the premises picks such a number.

## 3. Data (hbi1_sparc.out)

a0 is fixed by the field and by Planck's H0 and dark-energy share.

| canonical | scalar | spinor | light | grav. waves | for comparison |
|---|---|---|---|---|---|
| D1 weighted rms, dex (line 0.110) | 0.0997 at 0.63 | 0.0990 at 0.61 | 0.0988 at 0.60 | 0.0986 at 0.59 | adopted 0.1009, usual relation 0.0999 (at kappa = 1/2) |
| D2 against the adopted law, sigma, centres 0.5 / 0.6 (minus favours this law) | -0.9 / -2.2 | -0.9 / -1.7 | -0.7 / -1.5 | -0.6 / -1.2 | word for all: NOT DISTINGUISHED |
| D3 fitted kappa (+- 9 %) against predicted | 0.515 / 0.482 | 0.512 / 0.514 | 0.510 / 0.531 | 0.508 / 0.548 | all within 0.5 sigma (16.4 % error), 0.9 with the lane's own |
| D4 planets' own pulls only, no screen, worst case | 0.04 of the limit | 0.05 | 0.06 | 0.06 | the Sun fails: section 4, item 2 |

- **Free as for every law.** D1: one common mass-to-light value. D2 and D3: a noise floor, and for each galaxy the disc and bulge mass-to-light, distance and inclination within their errors. The D1 rms is weighted by the precision of the speeds; unweighted it is about 0.195 dex for every law.
- **It fits as well as the usual empirical relation, not better.** The two differ by at most 0.012 dex in the pull. So a pass was expected and is weak evidence for the idea.
- Mocks (20 each, two fields, uncertain by about 0.3 sigma): the data lie 0.3 to 1.6 sigma from where they would be if the scalar law were true, and 2.3 to 3.6 from where they would be if the adopted law were true (gravitational waves 0.1 to 0.4, and 2.5 to 3.1).
- Against the measurement CFG493 (0.417 +- 0.095, canonical) the four values lie 0.7, 1.0, 1.2 and 1.4 sigma high; against SHO15 (0.533 +- 0.087), within 0.6.
- Alt, for information (premises do not cover it): D1 0.0988 to 0.0997 dex; D2 NOT DISTINGUISHED for all four; D3 fits 1.4, 2.2, 2.6 and 3.0 sigma below the prediction with the lane's error, 0.8 to 1.6 with the 16.4 % one.

## 4. Why this is not a derivation, and what rules the mechanism out

Items 1 to 3 were worked out after the frozen runs (hbi1_after.out; the Sun was found by the audit).

1. **It has had no time to act.** At g = a0 the memory is 93 to 105 Gyr long; the universe is 13.8 Gyr old. Cut the memory at that age and mu is 0.992 to 0.995 at every pull from a0/1000 to 10 a0: plain Newton. Even if the noise had been that of dark energy alone since the beginning, it is as slow as the universe is old: after 13.8 Gyr it is still 0.955 to 0.970 correlated with itself. So no average over a body's past can remove it. (With matter, the scalar's flat-subtracted noise is not even positive before z = 0.028: NXI1.)
   Lean: an average over the past (weights never negative, adding up to one) that reaches back no further than 1/H keeps more than 93 per cent of the noise, for every conformal field with D >= 1 (`age_floor`, `too_young`). The age of the universe is 0.79/H with the dark energy alone and 0.95/H with today's rate, so our universe is inside the theorem; that last step is arithmetic, not Lean. At a0/10 the law would need a universe of dark energy 200 to 230 times older than ours to come within 10 per cent. If the missing past is counted as silence instead, mu at g = a0 is below 0.02, against about 0.5 observed.
2. **The Sun's own motion.** The extra pull falls as 1/g, so it is largest for the body that is pulled least. That is the Sun, which Jupiter pulls at 2.1e-7 m/s^2. After refitting orbits and masses the Earth-Mars distance is still wrong by 52 to 100 m (canonical, two separate codes); the limit is 1.5 m. The frozen D4 looked only at the planets' own pulls. The record already had this test (STANDING.md; ARA4, gate S2) and the criteria missed it.
3. **Light and the Galaxy's tide.** Read as a change of inertia only, light sees the ordinary matter alone. The record excludes that at about 21 sigma in galaxy clusters and counts the whole modified-inertia family as dead for it (ARA4, gate L1).
   Put into the standard quasi-linear equation for modified gravity instead, the same curve raises a tide at Saturn of 3.1 to 3.5e-26 per s^2: 16 to 18 sigma above the 2026 Cassini value (arXiv:2602.17884), 9 to 11 above the 2014 one. So both readings need a screen near the Sun, which would be one more premise.
4. **B1 and B2 are postulates.** Nothing known says that inertia is the share of noise a body can follow. The record's own calculation for a detector in this noise finds the opposite sign: the noise adds inertia (`real_research/reviews/toe_law/agentB_door1_mechanism_notes.md`).
5. **The number moves with the memory.** For any memory whose length scales as c/g the weak-pull law is the same, and its size depends on one number of the memory (Lean: `any_memory`). Tried: 0.18 to 1.59. With the noise taken on the body's own accelerated path, mu levels off at 0.90 to 0.93 instead of 1, and the four fields give kappa 0.447 to 0.494.
6. **Stars move on circles.** The Doppler factor between two points of the Sun's orbit round the Galaxy never drops below 0.9985. The lane uses the size of g as if the pull were along a straight line. Taken literally, B2 has no fading on a circular orbit and gives no law.
7. **No action, no field equation.** A body and its partner get different extra pulls, so momentum is not conserved (ARA4, gate E). Clusters beyond lensing and the CMB are not addressed.
8. Matter changes the noise, and with the real expansion rate a0 would follow H(z). Campaign rule S8 does not admit such a route, so S8 is not passed; the data on record do not decide it. Only four dimensions are worked, so S3 is not passed either. The second prediction that rule S4 asks for passes SPARC and fails the Solar System.

## 5. Lean (HBI1.lean)

40 main theorems, standard axioms only. Certified: the memory's form, rate and power gain; for any admissible spectrum, 0 < mu < 1, mu rising, the weak-pull law with its scale, the strong-pull bound, exactly one pull for each Newtonian pull, flat rotation curves; the integrals 1/24, 1/240, 1/504;
the scales 1/6, 11/60, 191/1008; the three kappa values from the premises; the window 0.482 to 0.5866 for every field with D >= 1 and for mixtures; 0.5305 to 0.5485 for light with gravitational waves; that no rational multiple of c H and no whole-number mixture of scalar, light and gravitational waves gives exactly 1/2, and that some mixture of scalar and light, or a fading rate of 2 kappa, does; a memory no longer than X leaves at least 1 - <t^2> X^2/4 of the noise.
**Not certified:** the premises; that these spectra are the right ones for each field; that the surviving power is the spectrum times the squared transform of the weight (that is the definition `kept`); the spinor's own value (only the window); the digamma form (checked numerically to 1e-27); the factors 3.6 to 4.2; the field of dimension 1.24; the shares 36.5 and 63.5; that the universe is younger than 1/H; anything about data. `premises_exist` holds by construction, because g_N is defined by the law.
All 40 wrong copies fail; each is also proved false, and Lean checks that every refutation refutes exactly its copy.

## 6. Earlier work

- **a0 = c H/6 is not a new number.** Verlinde (2016) prints it with today's H; his section 8.2 points to the dark energy (HZN1, H1a and H1b). Brodie (2026) has it with today's H.
- The record's toe_law note (item 4 above) already found a thermal 1/6 in this set-up and warned that it lies 3.5 per cent from the target by accident. K194 pairs the same noise with the same Doppler exponent, to first order, and diverges.
- McCulloch's quantised inertia (2007) is the nearest published idea: inertia from the share of Unruh waves that fit inside the Hubble scale. It gives a0 = c H0, 7.0 times too large on canonical and 5.8 on alt (HZN1).
- Milgrom (1999): inertia as the excess of a body's vacuum temperature over the empty one, a0 = 2 c H.
- **The timing objection is on record.** For this same noise: TCV1 (correlation time 72.9 Gyr, so averaging over time adds nothing, and averaging over the whole horizon almost nothing) and NXI1 (97 per cent of the noise is left after 13.8 Gyr). For settling at a vacuum rate: CFG245, whose gate T fails a fluid that relaxes at the rate a0/c (101.5 Gyr, canonical), H or sqrt(G rho); and, after the fact, CFG666, for clocks that dilute a larger scale at the rate H. New here is a proof that covers every averaging memory.
- Not found in the record, nor in three web searches (not logged): a finite memory c/g acting on the horizon's noise, the digamma law, 11/60 and 191/1008. That does not show they are new.

## 7. What it is worth

- **For the number.** With a memory that fades as exp(-g t/c), the horizon's noise gives 0.48 to 0.59 for every conformal field. Another memory gives another number. So a value near 1/2 does not single out 1/2. With this memory the four fields worked out here give 0.482, 0.514, 0.531 and 0.548, and 1/2 itself takes a tuned number; with other memories the range is 0.18 to 1.59. The canonical data cannot yet tell the four apart.
- **For the search.** The noise of dark energy alone, from any conformal field, cannot be averaged away in less than the horizon time 1/H (certified, for weights that are never negative). This counts against every route in which a body averages the horizon's noise. A route in which a body reads its own pull through the time c/g meets the same difficulty, about 100 Gyr at g = a0; that is a comparison of times, not part of the proof.
- **What a repair would need:** a reason for B1 and B2, a way round the age of the universe, a field equation that bends light, and a screen for the Sun.
