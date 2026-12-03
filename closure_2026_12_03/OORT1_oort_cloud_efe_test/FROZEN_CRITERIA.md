# OORT1 frozen criteria: the Oort-cloud external-field test (comet aphelia)

Frozen 2026-12-03, before any comet orbit was fetched or read. Committed alone. Later changes go only in an append-only
`DEPARTURES.md`. Authorised by `closure_2026_12_03/OWNER_DECISION_2026-12-03_OORT1_TEST_AND_COMET_CATALOGUE_FETCH.md`
(one small download of one public comet-orbit catalogue). kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays
ADOPTED; form B stays the adopted form. No registered Gaia DR4 word changes. Nothing is adopted here.

**Not a blind test.** The literature on the Galactic-latitude structure of new-comet aphelia (and on claimed longitude
structure and great circles) is known to the author of these criteria from memory. The statistic below was chosen after
the predictions were computed and before any orbit was read, but the author knew in general terms what catalogues show.

## 1. What the deposited note owed, and what this lane derived (step A)

The note (`opus_48_extended_research/papers/OORT_CLOUD_EFE_INSTRUMENT.md`) treated the response tensor (B_par 1.4732,
B_perp 1.2598) as a directional G_eff that modulates the Galactic tide's injection efficiency by 7 % (spike) and 17 %
(rate), with tide-scaling exponents 2/7, 3/7 stated, not derived. Derived here instead:

- **The anisotropic part of the Sun's own potential is a torque, and it is not small.** In the external-field-dominated
  zone the record's linear-response point solution is phi = -K / (r sqrt(1 - delta cos^2 theta)), theta measured from the
  external-field axis (toward the Galactic centre; the actual solar-neighbourhood field 1.778e-10 m/s^2 the record uses;
  the response is axial, so centre and anticentre are equivalent). From the record's kernel and closure inversion
  (`oort1_common.py`, reproducing the note's tensor): canonical B_par 1.47322, B_perp 1.25984, delta 0.2687; alt
  B_par 1.58535, B_perp 1.33433, delta 0.2916. Its torque on a comet is K delta cos(theta) sin(theta) / (r (1 - delta
  cos^2 theta)^(3/2)): at r = 20,000-60,000 AU the tangential force at theta = 45 deg is about 0.20-0.21 of the Sun's
  Newtonian pull, orbit-averaged about 30 times the Galactic vertical tide's torque at a = 30,000 AU. One orbit changes a comet's angular
  momentum by order of itself (Delta J / J_circ about 2 pi delta |sin 2 theta| / 2).
- **Consequence for injection.** The loss cone (perihelia inside the planets) is refilled every orbit from every
  direction except near the great circle perpendicular to the Galactic-centre axis, where the torque vanishes. The
  Newtonian tide's signature in the aphelia of dynamically new comets (aphelia avoid the Galactic equator and the
  Galactic poles, roughly |sin b cos b|, because the vertical tide's torque goes as sin 2b) is erased, not modulated by
  7-17 %. A uniform boost does not cancel either: the deeper outer potential shifts the catalogue-frame ("original")
  1/a of arriving comets by -9.6e-5 AU^-1 (canonical), so comets from a cloud at 10,000-100,000 AU would mostly arrive
  on Newtonian-hyperbolic original orbits (a forward test run of 20,000 comets: 79 % of new comets with original 1/a < 0). That energy
  signature needs original 1/a of high quality and is reported for information only (section 4); it is not this lane's
  registered statistic.
- **How the patterns were computed** (`oort1_templates.py`, primary; `oort1_forward.py`, second route). Primary:
  Liouville sampling of loss-cone arrivals at perihelion (q 0.5-10 AU, catalogue-frame 1/a in [-1e-4, 1e-4], isotropic
  directions), integrated backward one orbit (kick-drift-kick with an exact universal-variable Kepler drift) through
  the Galactic tide (Oort A 15.3, B -11.9 km/s/kpc, midplane density 0.10 Msun/pc^3; PROVISIONAL) plus the model's solar
  potential; a dynamically new comet is one whose previous perihelion exceeded 15 AU (a jumper). Reservoir N(a) ~ a^-1.5
  for true a in 3,000-100,000 AU (PROVISIONAL). Second route: forward integration of a 60,000-comet cloud (a 10,000-
  100,000 AU, thermal) for 25 orbits, recording jumpers after 5. Solar potential: Kepler inside, the record's point
  solution outside, joined at r_c (about 7,500 AU on both footings, where the record's unscreened Sun quadrupole Q2,
  3.189e-26 / 3.585e-26 s^-2, equals the far-field anisotropy); variants 'flip' (inner quadrupole reversed) and 'outer'
  (no inner quadrupole) bracket the transition. Not modelled (PROVISIONAL): passing stars, planetary perturbations
  beyond the 15 AU barrier criterion (creepers), the Coriolis term, the Sun's vertical oscillation.

## 2. Predictions, per form and footing (no comet orbit read)

Pattern on the sky: aphelion directions of dynamically new comets in Galactic coordinates. Index values are for an
unselected sky; the selection-matched predictions are recomputed from each sample's own ecliptic latitudes.

| form | footing | <\|sin 2b\|> (isotropic 0.667) | V, no selection | <\|sin 2 theta_GC\|> | pattern |
|---|---|---|---|---|---|
| Newton (Galactic tide) | both | 0.777 | +0.103 | 0.712 | aphelia avoid the Galactic equator and poles; weaker centre-axis term from the radial tide |
| form B | both | 0.772 | +0.100 | 0.697 | identical to Newton: the screen (L* 24 pc) leaves Q2 at 1.9e-34 s^-2, 6e-9 of the unscreened value; gamma_v - 1 = 8.1e-6 at 20 kAU |
| unscreened law (Arm A kernel, note's tensor) | canonical | 0.671 | +0.006 | 0.697 | latitude signature erased; the one deficit (0.78 of isotropic) lies within about 10 deg of the great circle perpendicular to the Galactic-centre axis (through the poles and l = 90, 270 deg), where the torque vanishes |
| unscreened law | alt | 0.671 | +0.005 | 0.695 | same |
| unscreened, inner 'flip' / 'outer' | canonical | 0.673 / 0.667 | +0.009 / +0.002 | 0.753 / 0.694 | same erasure; the perpendicular-circle deficit deepens with 'flip' (0.36) |
| slight boost (reading below) | canonical | 0.673 | +0.009 | 0.723 | erased |
| slight boost | alt | 0.675 | +0.012 | 0.734 | erased |

**Slight boost: OORT1's reading of the note's correlated-pair argument.** Every departure from Newton in the solar
potential (B_perp - 1, delta, Q2) is scaled by (gamma_WB - 1) / (gamma_mid - 1), with gamma_WB = 1.08 (range 1.07-1.09)
and gamma_mid the midpoint of Arm A's registered band (1.1714 canonical, 1.2092 alt): factor 0.467 canonical, 0.382 alt.
This is a reading, not the note's computation; at these factors the torque still exceeds the tide by about 10x, so the
slight boost erases the latitude signature too.

**The discriminating feature.** Neither the Newtonian tide nor any selection that depends on ecliptic latitude can
erase the Galactic-latitude signature while keeping the sample dynamically new; the unscreened law erases it. The
centre-axis (longitude) feature is NOT used: its sign and size depend on the unmodelled transition-zone shape (variants
above) and on the reservoir. What can mimic the erasure: contamination of the sample by dynamically old comets
(isotropic aphelia). The words carry that through a frozen contamination ceiling (section 4).

## 3. The sample (step E/F)

One catalogue: the JPL Small-Body Database query API (JSON), all comets, fields full_name, pdes, prefix, epoch, e, q, i,
om, w, tp, data_arc, n_obs_used, condition_code. Chosen over a published near-parabolic catalogue with original 1/a and
quality classes because no bulk-download endpoint of such a catalogue is known to the author with confidence, and only
one fetch is allowed; the JPL query interface is documented and anonymous. Cost: no original 1/a; it is replaced by a
barycentric 1/a proxy.

Cuts, in order (`oort1_data.py`):
1. prefix C (long-period / non-periodic), not a fragment (designation not ending in -A, -B, ...), elements present;
2. heliocentric osculating e >= 0.98;
3. q >= 3.0 AU (smaller planetary and non-gravitational perturbation of 1/a);
4. data arc >= 60 days; condition code <= 6 where given;
5. **dynamically new proxy**: barycentric 1/a at the osculating epoch in [-2e-4, +1e-4) AU^-1 (giant planets on circular
   mean orbits, PROVISIONAL; the lower bound keeps comets the unscreened law sends on Newtonian-hyperbolic orbits and
   drops interstellar objects).
Aphelion direction = minus the perihelion direction from (i, Omega, omega), ecliptic J2000 to Galactic; computed by two
independent paths (closed form and rotation matrices), which must agree to 1e-12.

## 4. Statistic, words, thresholds

**Headline statistic (frozen):** V = mean over comets of [ |sin 2 b_i| - E_iso(|sin 2b| given beta_i) ], b_i the
Galactic latitude and beta_i the ecliptic latitude of the aphelion direction; E_iso from an isotropic sky at that
ecliptic latitude. Any discovery selection that depends on ecliptic latitude (or north/south) leaves E[V] = 0 for an
isotropic population. sigma = empirical standard deviation of the per-comet terms / sqrt(N).

**Predictions for the sample:** V_N (Newton = form B), V_U (unscreened law, per footing), V_S (slight boost, per footing),
each the template's conditional excess averaged over the sample's own ecliptic latitudes (`oort1_stats.V_pred`;
templates `runs/tpl_*.npz`, not committed for size, regenerated bit for bit by `run_templates.sh` with fixed seeds;
sha256 of their arrays in `runs/MANIFEST.txt`). **Newton band** [(1 - C_MAX) V_N, V_N], C_MAX = 0.40, the frozen ceiling on the
fraction of dynamically old comets in the proxy sample (PROVISIONAL).

**Power gate (NO POWER):** at the sample's N, 1,000 mocks of the unscreened template per footing (seed 20261204, frozen
selection shape); if fewer than half give V at least 3 sigma below the Newton band floor, that footing's word is
**NO POWER** and the data look that follows is information only.

**Words, per footing, in this order** (dU = (V - V_U)/sigma; dNlo = (V - (1 - C_MAX) V_N)/sigma; dNhi = (V - V_N)/sigma):
1. NO POWER: power gate fails.
2. **ANISOTROPY AS PREDICTED BY THE UNSCREENED LAW**: |dU| <= 2 and dNlo <= -3.
3. **NO ANISOTROPY BEYOND THE NEWTONIAN TIDE**: |dU| >= 3 and dNlo >= -2 and dNhi <= 2.
4. **UNSCREENED-LAW SIZE DISFAVOURED**: |dU| >= 3 (and not word 3).
5. **UNDECIDED**: otherwise.
The slight boost and form B get printed distances, no word of their own (form B's distance is dNhi; the words above
already say where Newton stands). The word ANISOTROPY AS PREDICTED BY THE UNSCREENED LAW would mean "no Galactic-latitude
signature beyond what dynamically old comets explain"; it cannot tell the law from heavy contamination (section 5).

**Second path (independent estimator, same sample):** maximum-likelihood mixture weight eta of the Newtonian template
against isotropy, conditional on ecliptic latitude (36 longitude x 24 sin(beta) bins): Newton band eta in [0.6, 1.0],
unscreened mocks eta about 0.07. Reported beside V; if it points to a different word, both are printed and V governs.

**Information only (no word):** the centre-axis index G (|sin 2 theta_GC| analogue of V) against each template; the
|sin b| histogram; the barycentric 1/a quantiles and the fraction below zero.

## 5. Forecast (step C) and twins

`oort1_forecast.py 1000` (output `oort1_forecast.out`, `oort1_forecast.json`). Mocks: draws from each template, a
frozen discovery selection on the perihelion direction ((1 + 0.6 cos^2 beta)(1 + 0.35 sin delta), PROVISIONAL shape),
isotropic contamination fraction c; 1,000 mocks at N = 100 and 300, 500 at N = 1,000. "Seen at k sigma" = V at least
k sigma below the Newton band floor 0.6 V_N.

| truth | N = 100: seen 2 / 3 sigma | N = 300: seen 2 / 3 sigma | N = 1,000: seen 2 / 3 sigma |
|---|---|---|---|
| unscreened, canonical | 0.52 / 0.14 | 0.95 / 0.70 | 1.00 / 1.00 |
| unscreened, alt | 0.50 / 0.15 | 0.95 / 0.69 | 1.00 / 1.00 |
| unscreened canonical, variants flip / outer | 0.48 / 0.13, 0.55 / 0.18 | 0.91 / 0.63, 0.96 / 0.77 | 1.00 / 1.00 |
| slight boost, canonical / alt | 0.48 / 0.13, 0.42 / 0.10 | 0.91 / 0.64, 0.90 / 0.58 | 1.00 / 1.00 |
| **false alarm**, Newton c = 0 / 0.3 / 0.4 | 0.00 / 0.00, 0.01 / 0.00, 0.03 / 0.00 | 0.00 / 0.00, 0.01 / 0.00, 0.02 / 0.00 | 0.00 / 0.00, 0.00 / 0.00, 0.02 / 0.00 |
| false alarm, Newton tide density 0.08 / 0.12 Msun/pc^3 (c = 0.2) | 0.01 / 0.00, 0.00 / 0.00 | 0.00 / 0.00 | 0.00 / 0.00 |

Word rates (AP = ANISOTROPY AS PREDICTED BY THE UNSCREENED LAW, NN = NO ANISOTROPY BEYOND THE NEWTONIAN TIDE):
unscreened truth reads AP in 0.12-0.16 (N = 100), 0.62-0.73 (N = 300), 0.94-0.97 (N = 1,000); Newton truth with
c = 0 / 0.3 / 0.4 reads NN in 0.81 / 0.40 / 0.24 (N = 100), 0.97 / 0.92 / 0.76 (N = 300), 0.98 / 1.00 / 0.98
(N = 1,000) and AP in 0.00 at every N. Form B truth = Newton (NN 0.80 / 0.99 / 0.99).

**Power verdict of the forecast:** at N = 100 no prediction is seen at 3 sigma in half the mocks (NO POWER); at N = 300
every prediction is (0.58-0.77); at N = 1,000 all are (1.00). The crossing is near N = 230 (interpolated). Realistic N
for the frozen cuts on the JPL table, from memory, PROVISIONAL: a few hundred (long-period comets with e >= 0.98 and
q >= 3 AU number several hundred after the large surveys; the barycentric 1/a cut keeps perhaps half). The power gate
at the sample's actual N (section 4) decides.

**Twins (must bite):**
- T1, planted unscreened modulation recovered (|dU| <= 2): 0.954 (N = 300), 0.956 (N = 1,000). PASS (>= 0.90).
- T1b, planted Newtonian modulation recovered (inside the Newton band within 2 sigma, c = 0.2): 1.000 / 1.000. PASS.
- T2, Newton with selection 2.5x the nominal shape reads no AP: 1.000 / 1.000; within 2 sigma of V_N: 0.960 / 0.958.
  PASS (>= 0.95 and >= 0.90).
- T3, great circle unrelated to the centre (30 % of comets, pole l 135, b 30) not read as AP: 1.000 / 1.000. PASS.
- T4, mutated orbit caught: the run refuses any input whose sha256 differs from `FETCH_LOG.md`; the twin mutates one
  digit of one orbit in a copy and must be refused (run on the real file in step F). Directions by two independent
  paths must agree to 1e-12.
- Confounders, reported: Galactic-plane discovery avoidance (perihelia |b| < 10 deg halved) reads AP in 0.000;
  **an all-isotropic sample (every comet dynamically old) reads AP in 0.78 (N = 300) / 0.92 (N = 1,000)**: the word AP
  cannot tell the unscreened law from a sample with no dynamically new comets.
- Second path: eta on mocks, Newton c = 0.2: 0.90 +- 0.13; unscreened canonical / alt: 0.08 +- 0.15 / 0.08 +- 0.15;
  correlation with V 0.87-0.88.

## 6. Known confounders (step B, from memory, all PROVISIONAL)

- **Discovery bias by hemisphere, season, ecliptic latitude.** Historically more discoveries in the north and near the
  ecliptic and opposition. Ecliptic-latitude and north/south selection cannot mimic the feature: V is conditioned on
  ecliptic latitude (twin T2 with selection 2.5x the nominal shape reads within 2 sigma of V_N). Seasonal bias averages
  over perihelion dates in ecliptic longitude. A Galactic-plane discovery deficit (crowded fields) removes aphelia near
  b = 0, which raises V (toward Newton), so it cannot fake the erasure (confounder run: AP rate 0.000).
- **Published longitude structure and great circles.** Claims (Matese, Whitmire and co-workers; Murray) of an excess of
  aphelia along a great circle, attributed by some to a distant companion; and of Galactic-longitude clustering. A
  planted great circle (30 % of comets, pole l = 135 deg, b = 30 deg) is not read as the unscreened signal (twin T3).
  Such a pattern adds to or dilutes V like any non-tidal population.
- **Passing-star showers.** A recent close stellar encounter would inject comets along the star's path, independent of
  Galactic latitude; it acts as contamination (dilutes V toward 0) and could mimic the erasure if it dominated the
  sample. No such shower is established for the current sample period (PROVISIONAL).
- **Non-gravitational forces** bias original 1/a toward small or negative values (and so move comets across the 1e-4
  cut) but barely change the orientation elements; large q (>= 3 AU) limits them. Effect on V: through contamination
  only.
- **Dynamically old comets in the proxy sample** (no true original 1/a): isotropic aphelia; the main confounder. With
  contamination c, Newton predicts (1 - c) V_N; at c = 1 the data would read AP. C_MAX = 0.40 is a frozen guess,
  not a measurement.

## 7. Order and scope

Criteria (this file) committed alone; then code and outputs (templates, forecast); then the one download (JPL SBDB
query API, `https://ssd-api.jpl.nasa.gov/sbdb_query.api` with `sb-kind=c` and the fields above), saved in
`_external_data/oort1_comets/` (new, empty, out of git), with URL, date, size and sha256 in `FETCH_LOG.md`; then
`oort1_data.py` once; then `RESULT.md`. If the test needs a second table the lane stops. Never written: that data
confirm, support, rule out or close anything.
