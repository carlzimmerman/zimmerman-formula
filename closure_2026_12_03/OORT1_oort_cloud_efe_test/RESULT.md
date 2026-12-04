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

---

## Addendum 2026-12-03 (Amendment A1): the original-orbit catalogue

> **NO POWER, on both footings, again.** Catalogue J/MNRAS/472/4634 (Krolikowska+ 2017, large-perihelion Oort-spike
> comets with original barycentric orbits and quality classes), fetched from the CfA VizieR mirror (two tables, 20,191 +
> 23,431 bytes; sha256 in `FETCH_LOG.md`). The primary cut keeps **87 comets**; at N = 87 the unscreened law would be seen
> at 3 sigma in 12 % of mocks (canonical 0.121, alt 0.120), below the frozen 0.5 gate, as the amendment said in advance.
> What follows is information only. The first result above stands unchanged.

Amendment `AMENDMENT_A1_ORIGINAL_ORBITS.md` (committed alone, 68b5729387, before the download; it disclosed the first
look). Numbers: `oort1_data_orig.out`, `oort1_data_orig_result.json`, `oort1_twin_mutate_orig.out`. Catalogue as opened:
101 rows per table, 100 distinct comets; original 1/a from -29 to +199 x 1e-6 AU^-1 (median +42); quality classes
1a+ 31, 1a 46, 1b 18, 2a 4, 2b 2.

### In plain words

With real original orbits the sample is clean: every comet is dynamically new by its own catalogue values. Their aphelia
avoid the Galactic equator and poles almost as strongly as the Newtonian tide predicts (V = 0.078 against Newton's
0.107), and 2.7 sigma more strongly than the unscreened law allows (0.005). With only 87 comets the frozen rule says the
test cannot decide, and it does not: this is a look, not a reading.

### Primary sample (original 1/a in [-200, +100) x 1e-6, classes 1a+, 1a, 1b, 2a): N = 87

| footing | power (seen 3 sigma) | word | V | sigma | Newton = form B (V_N) | d from Newton = form B | d from Newton floor (0.6 V_N) | unscreened V_U | d from unscreened | slight V_S | d from slight |
|---|---|---|---|---|---|---|---|---|---|---|---|
| canonical | 0.121 | **NO POWER** | +0.0784 | 0.0277 | +0.1065 | -1.02 | +0.52 | +0.0048 | +2.66 | +0.0079 | +2.54 |
| alt | 0.120 | **NO POWER** | +0.0784 | 0.0277 | +0.1065 | -1.02 | +0.52 | +0.0038 | +2.69 | +0.0116 | +2.41 |

Second path: eta = 0.96 +- 0.25 (Newton band 0.6-1.0; unscreened mocks about 0.1).

### How it moves with the cut (sensitivity, no word)

| cut | N | V | d Newton | d unscreened (can / alt) |
|---|---|---|---|---|
| primary | 87 | +0.078 +- 0.028 | -1.02 | +2.66 / +2.69 |
| all quality classes | 88 | +0.080 +- 0.027 | -0.95 | +2.75 / +2.79 |
| classes 1a+, 1a only | 68 | +0.088 +- 0.030 | -0.60 | +2.72 / +2.74 |
| strict spike, 1/a in [0, 50) | 61 | +0.067 +- 0.033 | -1.19 | +1.91 / +1.93 |
| 1/a in [0, 100), good classes | 85 | +0.077 +- 0.028 | -1.04 | +2.57 / +2.60 |

The look does not depend on the quality class; the strictest energy cut loses a third of the comets and with them about
0.7 sigma of separation.

### The contamination caveat, addressed

In the first look (proxy sample, no original orbits) V sat near the unscreened value, and dilution by dynamically old
comets could explain it. With original orbits, every kept comet is in the Oort spike by its catalogue 1/a, and V
returns to within 1 sigma of Newton. At N = 87, mocks show that a Newtonian sample with 10 % or 40 % old comets falls
3 sigma below the Newton floor in 0.000 of mocks, and an all-old (isotropic) sample does so in only 0.16 (2 sigma in
0.53). So at this N heavy contamination could fake the unscreened reading only rarely at 3 sigma, and the data lie
the other way. The low first-look V is consistent with dilution of the proxy sample. That is a post hoc
explanation, not a finding.

### Twins at N = 87

T1 (unscreened recovered) 0.956 PASS; T1b (Newton recovered) 0.99 PASS; T2 (strong selection, no AP word 1.000,
within 2 sigma 0.954) PASS; T3 (great circle not read as AP) 1.000 PASS; T4 (one digit of one original eccentricity
mutated: sha256 mismatch, run refused) PASS. Directions by two paths agree to 1e-16.

### Information only

- Centre-axis index G = +0.121 +- 0.020. It was frozen as not used, because its size depends on the unmodelled
  transition zone. It is high against every template value seen so far (Newton about +0.05, unscreened +0.02 to +0.07
  across variants, slight about +0.05). G predictions were not recomputed for this sample. No reading is made. This is
  the longitude-structure territory of the published claims (Section 6 of the criteria), and the author knew those
  claims. Not blind.
- |sin b| counts in six bins: 8, 16, 19, 22, 18, 4 (Newton shape: deficit at the equator and pole bins).

### Caveats

The two samples overlap and are not independent. The catalogue's own selection is large-perihelion comets discovered
to 2015. The quality-scale reading (classes kept) is PROVISIONAL. Every modelling caveat of the first result still
applies. A decisive run needs about 230 or more Oort-spike comets with original orbits. Nothing was found on the host
that answered, and nothing else was fetched.

---

## Addendum 2026-12-04 (Amendments A2 and A3): the CODE catalogue

> **UNDECIDED on both footings (primary reading, 261 comets; power 0.620 canonical / 0.618 alt, above the 0.5 gate).**
> **Second reading (180 comets not among the 87 of the A1 look): NO POWER on both footings (power 0.380 / 0.361).**
> V = +0.0615 +- 0.0160: 2.6 sigma below Newton = form B (+0.1036), at the Newton floor (-0.04 sigma), 3.5 / 3.6 sigma
> above the unscreened law (+0.0048 / +0.0039). But the control of dynamically old comets from the same catalogue reads
> V_ctrl = +0.073 +- 0.034, so the one-sided selection bound is B = 0.141 and the selection-free value can lie anywhere
> in [V - B, V] = [-0.079, +0.062]: that interval reaches past the unscreened prediction, so A2's rule gives UNDECIDED.
> Information only. Earlier results above stand unchanged.

Amendments `AMENDMENT_A2_CODE_CATALOGUE.md` (589a90f4fa) and `AMENDMENT_A3_TEXT_EXPORT_ONLY.md` (da1e07eb1c), each
committed alone before any statistic; owner decisions `OWNER_DECISION_2026-12-03_OORT1_THIRD_FETCH_CODE_CATALOGUE.md` and
`OWNER_DECISION_2026-12-03_OORT1_RUN_ON_TEXT_EXPORT.md`; fetch and cap stop in `FETCH_LOG.md`; departure D-OORT1-02.
Frame check `oort1_code_frame_check.py` / `.out` (4f086dce2d); run code `oort1_data_code.py`, `oort1_a2_lib.py`
(40ad8621c7); numbers `oort1_data_code.out`, `oort1_data_code_result.json`, `oort1_twin_mutate_code.out`. Not blind (A2
section 0, A3, D-OORT1-02). kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Nothing is
adopted; no registered label changes. Nothing here says the data confirm, support, rule out or close anything.

### In plain words

CODE gives enough new comets (261) for the frozen test to have power for the first time. Their aphelia avoid the
Galactic equator and poles: V is about 60 % of Newton's value, right at the floor the criteria allow for contamination,
and well above the near-zero value of the unscreened law. Taken alone, by the frozen words, that would read NO
ANISOTROPY BEYOND THE NEWTONIAN TIDE. A2, written before the data, added one more check: comets discovered over a
century may be missed near the Milky Way's plane, and that alone would raise V. The check uses the catalogue's own
dynamically old comets, which the tide should barely shape. They show V = +0.073 +- 0.034, almost as high as the new
comets. Two readings follow at equal strength. (a) A discovery deficit near the Galactic plane inflates V for every comet
in the catalogue; then the new comets' own excess is not measured, and the unscreened law's near-zero value is not
excluded. (b) The old comets still carry a Galactic-tide signature of their own (A2 section 3 named this possibility:
it makes B too large); then the new comets' V reads as the Newtonian pattern diluted toward the floor. The data here cannot
tell (a) from (b), so the word is UNDECIDED.

### The sample (A2 section 1 with A3)

Text export only: 369 preferred original-stage orbits (sha256 96ab1ecd...ff94), all parsed; no fragment pairs. Frame
gate (A3): all 100 comets of J/MNRAS/472/4634 found; angle between the two catalogues' perihelion directions median
0.000 deg, maximum 0.005 deg, 100 % within 1 deg: PASS. Original 1/a in [-200, +100) x 1e-6 au^-1: 292; and drecip(a)
<= 20 (Q-D): **261** (81 of the 87 among them). Kept 1/a from -48.8 to +93.0 (median +36.6); q from 0.01 to 14.1 au
(median 3.59). Control (1/a >= +100, drecip(a) <= 20): **51**.

### Readings (per footing; distances in sigma; V - B uses B = 0.1406)

| reading | footing | N | power | word | V | sigma | d Newton = form B | d Newton floor | d unscreened | d slight | at V - B: d Newton / floor / unscreened / slight |
|---|---|---|---|---|---|---|---|---|---|---|---|
| primary | canonical | 261 | 0.620 | **UNDECIDED** | +0.0615 | 0.0160 | -2.63 | -0.04 | +3.53 | +3.31 | -11.39 / -8.81 / -5.24 / -5.45 |
| primary | alt | 261 | 0.618 | **UNDECIDED** | +0.0615 | 0.0160 | -2.63 | -0.04 | +3.59 | +3.08 | -11.39 / -8.81 / -5.18 / -5.68 |
| not among the 87 | canonical | 180 | 0.380 | **NO POWER** | +0.0525 | 0.0196 | -2.57 | -0.47 | +2.43 | +2.24 | -9.74 / -7.64 / -4.74 / -4.93 |
| not among the 87 | alt | 180 | 0.361 | **NO POWER** | +0.0525 | 0.0196 | -2.57 | -0.47 | +2.48 | +2.06 | -9.74 / -7.64 / -4.70 / -5.12 |

Predictions for the primary sample: Newton = form B +0.1036 (floor +0.0622), unscreened +0.0048 / +0.0039, slight
+0.0083 / +0.0120. V - B = -0.079 (primary), -0.088 (second). For information only: the frozen words on V alone, without
A2's bound, would read NO ANISOTROPY BEYOND THE NEWTONIAN TIDE on the primary sample; A2 replaced that rule before the
data, so it is not the word.

Second path: eta = 0.74 +- 0.16 (primary), 0.60 +- 0.20 (second); Newton band 0.6-1.0, unscreened mocks about 0.1.

### Sensitivity (no word; V, then d from Newton = form B / floor / unscreened canonical, alt)

- q >= 3.35 au: N = 139, V = +0.062 +- 0.022; -1.84 / +0.01 / +2.59, +2.63.
- strict spike 1/a in [0, 50): N = 189, V = +0.058 +- 0.019; -2.47 / -0.23 / +2.88, +2.94.
- no uncertainty cut: N = 292, V = +0.059 +- 0.015; -2.92 / -0.23 / +3.49, +3.56.
- in neither earlier look (not among the 87 nor the 81): N = 154, V = +0.057 +- 0.020; -2.28 / -0.24 / +2.58, +2.63.

### Twins at N = 261, control 51

T1 (unscreened recovered) 0.956 PASS; T1b (Newton recovered) 1.000 PASS; T2 (strong selection: no AP word 1.000, within 2
sigma of V_N 0.948) PASS; T3 (great circle not AP) 1.000 PASS; T4 (one digit of the export mutated: refused) PASS; T5a 8 of 8
cells PASS; T5b 8 of 8 cells PASS under the A2 rule (unscreened truth NN + SD at most 0.002; the frozen words alone read an
unscreened truth as NN in 0.17-0.20 at a 30 % plane deficit and 0.94 at 60 %).

### Information only

- The control's V (+0.073 +- 0.034, 2.1 sigma above zero) is the number that decides the word. Whether it measures
  discovery selection or a tidal signature of old comets is not known. A2's forecast assumed a control of about 74. With
  51 comets sigma_ctrl is 0.034, so B is at least about 0.07 even for a control with V_ctrl = 0.
- Centre-axis index G = +0.077 +- 0.015 (frozen as not used); |sin b| counts in six bins: 25, 46, 65, 54, 55, 16.
- V is lower here (+0.062) than in the A1 look's 87 large-q comets (+0.078); the q >= 3.35 au half gives +0.062.

### Caveats

Not blind (both earlier looks; the over-cap page opened, D-OORT1-02). The control rule, the T5 selection model and the
Q-D threshold are A2's PROVISIONAL choices. Every modelling caveat of the first result still applies. CODE is close to
complete by discovery from 1900 to 2021, so its selection is a century of discovery; the old-comet control is the only
in-catalogue measure of it. To make UNDECIDED decidable, the bias of V under discovery selection would have to be pinned
down independently. That needs a larger or better-understood control, or discovery positions. Neither is here.
