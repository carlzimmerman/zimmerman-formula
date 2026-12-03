# OORT1 result: the Oort-cloud external-field test on new-comet aphelia

> **NO POWER, on both footings (canonical and alt).** The frozen cuts on the one fetched table keep 81 comets; at N = 81
> the unscreened law's predicted pattern would be seen at 3 sigma in only 9 % (canonical) / 10 % (alt) of mock
> catalogues, below the frozen gate of 50 %. What follows the word is an information-only look.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED; form B stays the adopted form. No registered
Gaia DR4 word changes. Nothing is adopted. Not a blind test (the comet-aphelia literature was known from memory).
Nothing here says the data confirm, support, rule out or close anything.

Criteria `FROZEN_CRITERIA.md` (committed alone, 91d02eee0e); code and pre-fetch outputs 0291ddca24; fetch after both
(`FETCH_LOG.md`); departures `DEPARTURES.md` (D-OORT1-01, the table's rounding of e). Numbers: `oort1_data.out`,
`oort1_data_result.json`, `oort1_forecast.out`.

## In plain words

The deposited note expected the law to nudge the Galactic tide's comet pattern by 7-17 %. Worked through properly, the
unscreened law does much more: in the Sun's outer cloud the external field makes the Sun's own pull lopsided by about
20 %, and that lopsided pull twists comet orbits about thirty times harder than the Galaxy's tide does. It would fill the
inner-planet "loss cone" from every direction, so the well-known Newtonian fingerprint (new comets' aphelia avoiding
the Galactic equator and the Galactic poles) would vanish. The slight wide-binary boost, scaled as this lane reads the
note, does the same. Form B is screened at these distances and predicts plain Newton. So one number, V (how strongly
aphelia avoid the Galactic equator and poles, corrected for how comets are discovered), separates the cases: about 0.10
for Newton and form B, about 0.005 for the unscreened law. With 300 well-chosen new comets that separation would
usually be decisive; the free JPL table, without original orbits, gives only 81 usable comets, too few. The measured V
is 0.010 +- 0.033: 2.7 sigma below Newton's full value, 1.5 sigma below the floor allowed for contamination by old
comets, 0.2 sigma from the unscreened law. That is a look, not a reading.

## Predictions (step A, before any orbit was read)

| form | footing | V (unselected sky) | V for this sample | pattern on the sky (Galactic) |
|---|---|---|---|---|
| Newton (Galactic tide) | both | +0.103 | +0.100 | aphelia avoid b = 0 and the poles (\|sin b\| profile 0.40, 0.77, 1.12, 1.33, 1.42, 0.96 of isotropic) |
| form B (screened, L* 24 pc) | both | +0.100 | = Newton | identical to Newton (Q2 6e-9 of the unscreened value) |
| unscreened law | canonical | +0.006 | +0.004 | latitude signature erased; deficit (0.78) only near the great circle perpendicular to the Galactic-centre axis |
| unscreened law | alt | +0.005 | +0.004 | same |
| slight boost (OORT1's reading, gamma 1.08) | canonical / alt | +0.009 / +0.012 | +0.008 / +0.012 | erased |

## Power forecast (step C)

Seen at 3 sigma (V at least 3 sigma below the Newton band floor) in: N = 100: 0.10-0.18; N = 300: 0.58-0.77; N = 1,000:
1.00 of mocks, for every prediction (unscreened both footings and variants, slight boost both footings). Newton plus
selection false alarm: 0.00 at every N (contamination up to 0.40, tide density 0.08-0.12 Msun/pc^3). The gate crosses
near N = 230.

## The test (step F)

Catalogue: JPL Small-Body Database query API, all comets, 497,901 bytes, sha256 9f13ce76...7680, 4,092 rows. Cuts:
prefix C, not a fragment 3,164; e >= 0.98 2,907; q >= 3 AU 413; arc >= 60 d 395; condition code <= 6 395; barycentric
1/a in [-2e-4, 1e-4): **81**. Directions by two paths agree to 1.1e-16.

| footing | N | power (seen 3 sigma) | word | V | sigma | d from unscreened | d from Newton floor (0.6 V_N) | d from Newton = form B | d from slight boost |
|---|---|---|---|---|---|---|---|---|---|
| canonical | 81 | 0.091 | **NO POWER** | +0.0096 | 0.0334 | +0.16 | -1.51 | -2.71 | +0.06 |
| alt | 81 | 0.102 | **NO POWER** | +0.0096 | 0.0334 | +0.17 | -1.51 | -2.71 | -0.08 |

Information only:
- Second path: eta = 0.16 +- 0.32 (Newton band 0.6-1.0; unscreened mocks at this N about 0.11).
- Centre-axis index G = +0.045 +- 0.028 (Newton +0.048, unscreened +0.024 / +0.029, slight +0.049 / +0.057): no
  separation, as frozen (not used).
- \|sin b\| counts in six bins: 13, 13, 19, 17, 15, 4 (isotropic 13.5 each; Newton shape 5.4, 10.4, 15.1, 18.0, 19.2,
  13.0; not corrected for selection).
- Barycentric 1/a quantiles (5, 25, 50, 75, 95 %): -13.8, -5.8, -0.1, +6.8, +9.2 x 1e-5 AU^-1; 51 % below zero. The
  heliocentric-to-barycentric shift has median 5.2e-4, and a barycentric value at the osculating epoch is not an
  original 1/a, so this proxy cannot read the unscreened law's energy signature (most new comets arriving on
  Newtonian-hyperbolic original orbits); no reading is made.

## Twins

T1 (planted unscreened pattern recovered) 0.954 / 0.956 PASS; T1b (planted Newtonian pattern recovered) 1.000 PASS; T2
(Newton with strong selection: no AP word 1.000, within 2 sigma of V_N 0.96) PASS; T3 (great circle unrelated to the
centre not read as AP) 1.000 PASS; T4 (mutated orbit: one digit changed in a copy, sha256 no longer matches, run refused)
PASS (`oort1_twin_mutate.out`). Confounder stated before the data: an all-isotropic sample reads AP 0.78-0.92, so the AP
word could never tell the law from a sample of dynamically old comets.

## Caveats (all PROVISIONAL where marked in the criteria)

- The sample is a proxy for dynamically new comets: no original 1/a, a barycentric estimate at the osculating epoch
  with giant planets on circular mean orbits, e rounded to 4 decimals (D-OORT1-01). Contamination by old comets dilutes
  V toward the unscreened value; this is the main reason a look at N = 81 cannot be read.
- The predictions rest on a model: Galactic tide constants from memory, reservoir N(a) ~ a^-1.5 over 3,000-100,000 AU,
  no passing stars, no creepers, the transition zone joined at r_c ~ 7,500 AU (three variants agree on the erasure).
- Second route (forward integration of a 60,000-comet cloud, 25 orbits; `oort1_fwd_summary.out`), V on an unselected
  sky: Newton +0.101 +- 0.020; unscreened +0.012 +- 0.014 (canonical) / -0.006 +- 0.018 (alt); slight +0.007 +- 0.016 /
  -0.004 +- 0.020. Same erasure as the primary templates. In this route 46 % / 59 % (unscreened) and 9 % / 11 % (slight)
  of new comets with catalogue 1/a < 1e-4 arrive on Newtonian-hyperbolic original orbits; Newton 0 %. (The criteria
  quoted 79 % from a 20,000-comet test run with no 1/a window.)
- A decisive run needs a catalogue of original orbits with quality classes (about 230 or more dynamically new comets
  after cuts); that would be a second table and needs the owner's word. Not fetched.
