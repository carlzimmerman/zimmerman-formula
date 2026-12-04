# OORT4 result: comet positions at first observation (handle H2)

> **DEFICIT AT THE DISCOVERY POSITION, AS LARGE AS THE MAXIMAL CELL, on both footings (canonical and alt).**
> Of 369 CODE comets, 65 were first observed within 15 deg of the Galactic plane. Their own orbits, evaluated at the
> first-observation offsets of comparable comets, lead one to expect 106.1. T2 = (O - E) / E = -0.388 +- 0.072: 5.33 sigma
> below the no-deficit prediction E_b = -0.0043, and 1.17 / 1.22 sigma above the maximal cell E_a = -0.4715 / -0.4752
> (every comet lost within 30 deg of the plane on the centre side, half on the anticentre side).
> Gate PASS; twins T-a, T-b, T-c PASS. No V computed. Changes no word of OORT1.

Information only; adopts nothing; changes no registered label. kappa = 1/2 and 5.41 FITTED. Footings never pooled.
Rule 6 and P9 stay ADOPTED; form B stays the adopted form. Not blind (OORT1's three runs and OORT3D's forecasts are
known). Nothing here says that anything confirms, supports, rules out or closes a theory.

Criteria `FROZEN_CRITERIA.md` (in force, committed alone 729f42e6cf) under the owner decision
`closure_2026_12_03/OWNER_DECISION_2026-12-03_OORT4_FOURTH_COMET_RUN.md` (5010a0b072; "Yes, run it"). Code `oort4_run.py`
(committed before the gate, af8fb66441). Outputs `oort4_gate.out/.json`, `oort4_result.out/.json`,
`oort4_twins.out/.json`. Data: the CODE plain-text export only (sha256 matches OORT1 `FETCH_LOG.md`, tag sha256-code-txt;
369 rows, no fragment pairs); the HTML page was not read by any script. Nothing was fetched.

## In plain words

Comets of this catalogue were first seen near the Milky Way's band far less often than their orbits would allow: about
four in ten that "should" have been first seen there were not. That fits reading (a)'s mechanism, a discovery deficit near
the Galactic plane. The deficit is large, near the largest case the design lane modelled. The same design lane found,
with the catalogue's real geometry, that even a deficit this large shifts the aphelion pattern statistic V only a little,
at most about +0.026 in its mocks, because comets are usually first seen far round their orbits from the aphelion
direction. Taken at that model's word, the selection-free V would lie in [+0.035, +0.062] rather than OORT1's
[-0.079, +0.062]. The lower end is still within 2 sigma of the unscreened value, so the A2 rule would still read UNDECIDED.
Two readings stand at equal strength. (a) Discovery selection is real and large here; whether it explains the old comets'
V depends on a transfer that is a model and bounds only selection acting on the sky position at discovery. (b) The
selection is real but, through the transfer, too weak to make the old comets' V of +0.073; the old comets keep a tidal
pattern of their own. This run measures the deficit; it does not choose between (a) and (b) for V.

## Gate (section 3)

500 mocks of the OORT3D recipe (the no-deficit truth (b)_ref), seed 20261702, run through this run's own code: mean T2
-0.0014 (frozen E_b -0.0043; difference 0.0029, within 0.01); false alarm (T2 <= E_b - 3 sigma) 0.000 (at most 0.05).
**PASS.** No slot was forced. The gate used the no-deficit (b)_ref null, the truth that defines E_b. This is how the
run reads "the null" in section 3.

## The run

| quantity | value |
|---|---|
| comets (all classes, fragment rule) | 369; every comet had at least one kept reference offset |
| direction paths, max difference | 1.1e-16 |
| O (first observed at \|b\| < 15 deg) | 65 |
| E (from own tracks) | 106.13 |
| **T2** | **-0.3875** |
| sigma | 0.0719 |

| footing | word | d from E_b | d from E_a |
|---|---|---|---|
| canonical | **DEFICIT AT THE DISCOVERY POSITION, AS LARGE AS THE MAXIMAL CELL** | -5.33 | +1.17 |
| alt | **DEFICIT AT THE DISCOVERY POSITION, AS LARGE AS THE MAXIMAL CELL** | -5.33 | +1.22 |

Information (no word):
- **H2m** (reference within 20 deg of the discovery declination and ecliptic latitude): O 63, E 86.86 (361 comets),
  T = -0.275 +- 0.069. The deficit persists when the reference is held to the same declination and ecliptic band, which is
  where the modelled Galactic-blind hazards (declination, south, ecliptic) act.
- **H3d** (centre minus anticentre): centre side O 33 / E 58.15, anticentre side O 32 / E 47.98; T = -0.099 +- 0.152.
  Both sides show a deficit (centre -43 %, anticentre -33 %); their difference is under 1 sigma. The 2 : 1 centre weighting
  of the maximal cell is not seen at this precision.

## Section 6, information only (changes no word of OORT1)

T2 - 2 sigma = -0.531 lies beyond the w 15 table's end (-0.253 / -0.250 at p = 0.5), so p_hi = 1 on both footings and
B_T = 0.026 (the largest class-N transfer shift of any OORT3D cell at p = 1, plus mock noise).

| footing | p_hi | B_T | V (OORT1 primary) | V - B_T | d unscreened at V - B_T | d Newton floor at V - B_T | A2 rule's would-be word on [V - B_T, V] |
|---|---|---|---|---|---|---|---|
| canonical | 1 | 0.026 | +0.0615 +- 0.0160 | +0.0355 | +1.91 | -1.67 | UNDECIDED |
| alt | 1 | 0.026 | +0.0615 +- 0.0160 | +0.0355 | +1.97 | -1.67 | UNDECIDED |

OORT1's third run stays UNDECIDED on both footings; its bound B = 0.141 and its words are unchanged. B_T is a model
number. It bounds only selection that acts on the sky position at discovery (OORT3D "Limits").

## Twins

T-a (one mock, planted deficit w 15 deg, p 0.6): T2 -0.274 +- 0.078 / -0.274 +- 0.079 -> DEFICIT ... MAXIMAL CELL on both
footings: PASS. T-b (one mock, no deficit): +0.135 +- 0.077 / +0.027 +- 0.071 -> NO DEFICIT OF THE MAXIMAL SIZE: PASS.
T-c (one digit of the export mutated in a copy): sha256 mismatch, refused: PASS.

## Caveats

- The first-observation date is the start of the orbit's data arc, which can be a precovery found later in archive
  images. Such archives may also avoid the plane, so the deficit belongs to discovery and recovery together.
- What could make the deficit without Galactic-plane crowding: a hazard tied to the sky position that the mocks did not
  model (lunar phase, seasonal weather at particular sites, survey footprints that avoid the plane for reasons other than
  crowding). These act on the same position and are part of what (a) means here. Declination, southern and ecliptic
  hazards were modelled (H2m holds the deficit within those bands).
- The positions use the original-stage orbit as a parabola of perihelion q, with low-precision Earth positions.
  Errors of that size do not move |b| across the 15 deg cut systematically.
- The transfer behind B_T comes from OORT3D's mock model (templates, a drawn direction of motion, a step-shaped
  selection). A larger transfer would need selection tied to the apsidal line rather than to the discovery position.
  No such mechanism is named here.

## Departures

None from the criteria. Choices made where the text left room: the gate's null is (b)_ref (section Gate above). T-a and
T-b are separate single mocks per footing, drawn in turn from one generator (seed 20261703).

## For the owner

Three things are open, each the owner's question:
- Whether the transfer bound B_T (model-dependent) should ever enter a reading of V.
- Whether discovery records (MPC: discovery date and survey, as distinct from the arc start) should be fetched, to
  separate discovery from precovery.
- Whether a selection-weighted V (each comet weighted by the measured deficit) should be designed as a fifth run.
