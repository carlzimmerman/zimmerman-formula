# OORT3D result: a handle on disk for discovery selection versus tidal memory?

> **Frozen word: NO WORD, on both footings (canonical and alt).** Check C1 fails: handle H4a (V of a larger
> old-comet control) reads "(a)" in 0.998 / 1.000 of null mocks with an erased pattern and no plane deficit (N0e). The
> frozen rule says a failed check gives NO WORD.
> **Would-be word, for information only: A HANDLE HAS POWER (H2, position at first observation), power 0.998 on both
> footings, false alarm 0.002 / 0.001.**
> Separately, and larger than either word: in mocks with the real catalogue's geometry, a Galactic-plane deficit at
> the discovery position raises V only a little. No tested deficit, including total loss of every comet within 30 deg of
> the plane, carries an erased truth to the measured V = +0.0615 (largest class-N mean +0.024) or gives the old comets
> V = +0.073 (largest class-O mean +0.054).

Information only. Design and forecast; no V, no split of V and no handle statistic was computed on any real comet. Adopts
nothing; changes no word of OORT1 and no registered label. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and
P9 stay ADOPTED. Nothing here says that anything confirms, supports, rules out or closes a theory.

Criteria `FROZEN_CRITERIA.md` (committed alone, 9204b9bb0c). Code `oort3d_lib.py`, `oort3d_counts.py`,
`oort3d_forecast.py`; outputs `oort3d_counts.out`, `oort3d_forecast.out`, `oort3d_forecast.json`. Departures
`DEPARTURES.md` (D-OORT3D-00 to -04). Draft `DRAFT_RUN4_CRITERIA.md` (DRAFT, not in force).

## In plain words

OORT1 could not tell two stories apart. In (a), comets near the Milky Way's band are harder to discover, and that makes
every comet's V look tidal. In (b), old comets really keep a tidal pattern. This lane built mock catalogues on the real
catalogue's skeleton: the same perihelion distances, perihelion dates and first-observation dates. Only the orientations
are made up. It then asked which on-disk measurements could tell (a) from (b).

The first lesson is geometric. Most comets are first seen roughly a quarter-turn round their orbit from both the aphelion
and the perihelion directions (median first observation 252 days before perihelion), and they are seen from an Earth that
is itself 1 au off-centre. So losing comets that happen to sit near the Galactic plane when found barely changes the
Galactic latitude of their aphelia. OORT1's A2 twin applied the loss to the perihelion direction itself, its stated worst
case, and that overstates the bias several-fold.

The second lesson is that the same loss is very visible in where comets were first seen. Each comet's own orbit tells
where it would have stood at other plausible discovery times. If plane fields hide comets, too few are first seen near the
plane compared with their own tracks. That comparison (H2) uses only data on disk. In the mocks it detects a deficit of
about half the comets near the plane at 3 sigma in about half of catalogues. A deficit that size moves V by about +0.005.

## What was read from the real files (complete list)

- CODE export (sha256 checked): designation (year, fragment rule), first-observation date, perihelion date, q, e, recip(a),
  drecip(a). The angular elements (omega, Omega, i) were not parsed by any script of this lane. HTML page not read.
- JPL table (sha256 checked), for the H4 count only, through OORT1's parser and barycentric proxy (which uses each orbit's
  angles internally to form a state vector; no direction statistic formed).
- OORT1 templates (sha256 = `runs/MANIFEST.txt`: check C4 PASS).
Counts (`oort3d_counts.out`): 369 comets (no fragment pairs); N 261, O 51, X 57; by era E1 / E2 (designation year < / >=
1998): N 66 / 195, O 3 / 48, X 36 / 21; first-observation offset from perihelion: median -252 d (10-90 %: -965 to +58 d);
H4 union control 561 (CODE O 51 + JPL 510 old comets, proxy 1/a in [1e-3, 2.9e-2), q >= 0.1 au, not in CODE; 615 with the
proxy from 3e-4).

## The transfer (information; section A of the output, 60 mocks per point)

Mean V of class N (erased truth) and class O (isotropic) when comets at |b| < w at the discovery position are lost with
probability p (centre side; half that on the anticentre side unless r_ac = 1):

| cell | class N: p = 0 / 0.5 / 1 (canonical; alt) | class O: p = 0 / 0.5 / 1 (canonical; alt) |
|---|---|---|
| w 15, M1 (headline shape) | +0.005 / +0.004 / +0.015; +0.009 / +0.007 / +0.009 | +0.011 / +0.017 / +0.016; +0.005 / +0.003 / +0.033 |
| w 30, M1 | +0.008 / +0.010 / +0.018; +0.009 / +0.013 / +0.015 | +0.008 / +0.010 / +0.033; -0.002 / +0.017 / +0.024 |
| w 30, M1, r_ac 1 (both sides) | +0.008 / +0.013 / +0.024; +0.001 / +0.014 / +0.024 | -0.003 / +0.017 / +0.052; +0.005 / +0.008 / +0.054 |
| w 15, M2 (delay) | +0.009 / +0.009 / +0.011; +0.007 / +0.008 / +0.010 | +0.007 / +0.003 / +0.011; +0.001 / +0.012 / +0.000 |
| w 15, M1-pre (precovery) | +0.004 / +0.012 / +0.015; +0.003 / +0.010 / +0.014 | -0.003 / +0.014 / +0.017; -0.002 / +0.011 / +0.015 |

The calibration target (class N mean +0.0615) is reached in no cell of the grid (w 10-30 deg, M1 / M2 / M1-pre, r_ac 0.5
and 1, era-uniform and one-era-only), on either footing. By the frozen rule, (a)_ref is w = 30 deg, p = 1, r_ac 0.5, and
the shortfall is the finding: under this mock model, reading (a) as a discovery-position deficit cannot carry an erased
truth to the measured V. For comparison, OORT1 A2's worst case (loss applied to the perihelion direction) gave +0.033 at
30 % loss and +0.072 at 60 %. The model's limits are listed below. Readings (a) and (b) are still given at equal strength:
the lane does not test any form of (a) other than selection on the sky position at discovery (see "What could fake it").

## Handles (headline, 1,000 mocks per truth; nulls 500)

E_a = mean under (a)_ref (w 30, p 1); E_b = mean under (b)_ref (no deficit; Newton in new, c 0.41; Newton in old,
f_mem 0.70). Power = min[P(reads A | a), P(reads B | b)] at 3 sigma. False alarm = the largest of P(A | b), P(B | a),
P(A | N0e), P(A | N1), P(A | N2). Canonical / alt.

| handle | statistic | prediction (a) | prediction (b) | power | false alarm | needs |
|---|---|---|---|---|---|---|
| H1 era | V(new, >= 1998) - V(new, < 1998) | -0.002 / +0.000 | -0.001 | 0.001 / 0.001 | 0.002 / 0.004 | on disk |
| **H2 first-observation position** | (O - E) / E, comets first seen at \|b\| < 15 deg against their own tracks | **-0.47 / -0.48** (sigma 0.082) | **-0.004** | **0.998 / 0.998** | **0.002 / 0.001** | on disk (CODE angles + dates) |
| H2m (dec / ecliptic matched) | as H2, reference within 20 deg in dec and ecliptic latitude | -0.30 / -0.31 | -0.011 | 0.675 / 0.664 | 0.004 / 0.006 | on disk |
| H3d longitude, discovery positions | delta(centre) - delta(anticentre) | -0.86 / -0.86 | +0.009 | 0.989 / 0.988 | 0.022 / 0.022 | on disk |
| H3a longitude, aphelia | (n_C - n_A) / (n_C + n_A), aphelion \|b\| < 15 deg | +0.088 / +0.069 | -0.010 | 0.019 / 0.012 | 0.010 / 0.010 | on disk |
| H4a larger control | V of 561 old comets | +0.005 / +0.006 | +0.073 | 0.997 / 0.996 | **0.998 / 1.000 (fails C1)** | on disk (JPL first-observation dates not on disk; drawn) |
| H4b control split by a | V(large a) - V(small a) | +0.010 | +0.002 | 0.003 / 0.002 | 0.003 / 0.004 | on disk |

Checks: C1 FAIL (H4a under N0e; every other handle passes C1); C2 PASS and C3 PASS for H2; C4 PASS. Forced slots
(D-OORT3D-02): 185 of 34 million.

**Why H4a fails C1, and what it means.** Under (a) at full strength the old comets' V is still near zero (transfer
above), so "(a)" and "old comets with no tidal memory and no selection" predict the same H4a. A larger control tightens
the bound B (sigma 0.0115 against 0.034), but it cannot say why a control V is high: under (b) it is high because of
memory, and under (a), in this model, it cannot be high at all. H4b separates nothing at the headline (b) (flat memory).
In the information cell with memory 1 above and 0.4 below the median a, H4b reads +0.064 +- 0.021, beyond 3 sigma in
0.47 of mocks.

**Information cells** (400 mocks; H2 power against (b)_ref, canonical / alt): w 10: 0.94 / 0.95; w 20: 1.00 / 1.00;
w 30: 1.00 / 0.99; M2 delay: 1.00 / 1.00; M1-pre: 1.00 / 1.00; no longitude dependence: 1.00 / 1.00; deficit in E2
only: 0.99 / 0.99; **deficit in E1 only (105 comets before 1998): 0.15 / 0.16.** H3d loses its power without a
centre-anticentre difference (0.00) and with precovery dilution (0.41-0.46). H1 and H3a have none in any cell.
**H2 against small deficits** (w 15, M1): P(reads A) 0.04 / 0.12 / 0.24-0.34 / 0.56 at p = 0.2 / 0.3 / 0.4 / 0.5, where
the class-N V shift is at most about +0.006 (against p = 0).

## What could fake each handle

- H2: anything that makes discovery timing depend on the sky position given q and era, in a way that correlates with the
  Galactic plane. Tested: declination, southern and ecliptic hazards at nominal and double strength (false alarm at most
  0.001). Not tested: lunar phase, Galactic-plane follow-up and astrometry difficulties (these act like (a) itself), and
  precoveries pushing the arc start earlier. M1-pre dilutes the signal and does not fake it.
- H2m: as H2, more robust to declination and ecliptic hazards, with less power.
- H3d: a southern or declination hazard (the Galactic centre lies at dec -29 deg). Its false alarm rises to 0.022 at
  double strength.
- H3a: an intrinsic longitude structure in the aphelia, for example the great-circle claims or the centre-axis index G
  that OORT1 recorded as high. That structure is exactly what H3a would measure.
- H1: q-dependence of the tidal pattern combined with the era-q correlation (modern surveys find large-q comets).
- H4a / H4b: any old-comet memory model; JPL first-observation dates are not on disk, so their offsets were drawn.

## Limits of the forecast

Parabolic positions from the original-stage q (planetary perturbations between 250 au and perihelion are ignored for
positions); direction of motion drawn uniformly (the templates store none); templates conditional on q in four bins over
0.5-10 au; selection modelled as a step in |b| at a single attempt, a four-attempt delay, or a precovery shift; the
first-observation date is the arc start, which can be a precovery. Selection that acts on something tied to the
apsidal line rather than to the sky position at discovery is not modelled. No physical mechanism for such selection is
named here; if one exists, the transfer above does not bound it.

## What is not on disk and would help

MPC discovery records (discovery date and survey, as distinct from the arc start); survey pointing histories; first
observation dates for the JPL comets (H2 on about 3,000 comets, and a real H4); the logged-in part of CODE.

## Best handle and a fourth run

H2 (on disk; reads the CODE angular elements and dates; no fetch). `DRAFT_RUN4_CRITERIA.md` gives the frozen-in-advance
rules for a run of H2 on the 369 comets, its words, and an information-only transfer bound.
