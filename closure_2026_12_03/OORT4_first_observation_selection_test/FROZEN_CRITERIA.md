# OORT4 FROZEN CRITERIA (IN FORCE, 2026-12-04 03:19 UTC): comet positions at first observation (handle H2)

> **IN FORCE.** Committed alone, before any code of this run and before any statistic of it is computed on a real comet,
> under the owner decision `closure_2026_12_03/OWNER_DECISION_2026-12-03_OORT4_FOURTH_COMET_RUN.md` (the owner's words:
> "Yes, run it"). The text below this box is `closure_2026_12_03/OORT3D_comet_selection_design/DRAFT_RUN4_CRITERIA.md`
> (origin 89b8c9b4e1) word for word; only this heading and this box differ. Where it says "this draft", read "these
> criteria". Paths named `oort3d_*` are in that design lane's folder and are read, not edited.
> Not blind: OORT1's three runs and the design lane's forecasts are known. Nothing is fetched (the data are on disk).
> Information only; adopts nothing; changes no word of OORT1 and no registered label. kappa = 1/2 and 5.41 FITTED.
> Footings never pooled. Rule 6 and P9 stay ADOPTED. Never written: that anything confirms, supports, rules out or
> closes a theory.

## 1. Question

Were comets of the CODE catalogue first observed near the Galactic plane less often than their own orbits allow? This is
the physical content of OORT1 reading (a). Reading (b) predicts no deficit.

## 2. Data (on disk, sha256 checked against OORT1 `FETCH_LOG.md`)

`_external_data/oort1_comets_code/codec_results_original_preferred.txt` only (tag sha256-code-txt). Rows parsed as in
OORT3D `oort3d_lib.read_code_structure`, now also reading omega, Omega, i (original stage; frame check PASS in OORT1 A3).
All 369 comets after the fragment rule, every class. The HTML page is not read. No V is computed in this run.

## 3. Statistic (exactly OORT3D FROZEN_CRITERIA section 5, H2, with departure D-OORT3D-01)

- Perihelion direction p from (i, Omega, omega) with `oort1_common.perihelion_dir_ecl` (two paths agree to 1e-12),
  rotated to Galactic; direction of motion t = h x p, with h the orbit normal (the real one, not drawn). Position at
  offset tau from perihelion: parabola of perihelion q (Barker), Earth from the low-precision solar formula precessed to
  J2000 (`oort3d_lib.sky`).
- O = number of comets whose geocentric |b| at the first-observation date (arc1) is below 15 deg.
- Reference: strata q [0, 1.5, 3, 5, inf) au x era (< 1950, 1950-1997, >= 1998), a stratum under 10 comets pooled with its q
  bin over all eras. For each comet, up to 60 first-observation offsets (arc1 - T) of the other comets of its pool, the
  subset fixed by `numpy.random.default_rng(20261701)` in comet order. Keep offsets where the elongation is at least
  min(45 deg, 0.8 asin(r / R)). p_i = the fraction of kept positions at |b| < 15 deg. E = sum p_i,
  Var = sum p_i (1 - p_i), over comets with at least one kept offset.
- **T2 = (O - E) / E, sigma = sqrt(Var) / E.**
- Gate before T2: the run must reproduce, with its own code on mock catalogues (OORT3D recipe, seed 20261702, 500 mocks),
  E_b within 0.01 of the frozen value below and the null false alarm at most 0.05. If not, NO WORD.

## 4. Frozen predictions (OORT3D `oort3d_forecast.json`)

| truth | canonical | alt |
|---|---|---|
| (b), no deficit: E_b | -0.0043 | -0.0043 |
| (a)_ref, w 30 deg, p 1, centre 2 : anticentre 1: E_a | -0.4715 | -0.4752 |
| typical sigma | 0.082 | 0.082 |
| H2 mean at p = 0.1 / 0.2 / 0.3 / 0.4 / 0.5 (w 15, M1) | -0.045 / -0.090 / -0.134 / -0.184 / -0.253 | -0.043 / -0.085 / -0.138 / -0.195 / -0.250 |

Forecast: power 0.998 on each footing; false alarm 0.002 / 0.001 (declination, southern and ecliptic hazards up to double
strength included).

## 5. Words (per footing, never pooled, in this order)

1. NO WORD: a gate of section 3 fails.
2. **PARTIAL DEFICIT AT THE DISCOVERY POSITION**: T2 <= E_b - 3 sigma and T2 >= E_a + 3 sigma.
3. **DEFICIT AT THE DISCOVERY POSITION, AS LARGE AS THE MAXIMAL CELL**: T2 <= E_b - 3 sigma only.
4. **NO DEFICIT OF THE MAXIMAL SIZE**: T2 >= E_a + 3 sigma only.
5. UNDECIDED: otherwise.
Printed beside the word: T2, sigma, d from E_b and from E_a, and H2m and H3d computed the same way (information, no word).

## 6. Information only: what the measured deficit implies for V (no OORT1 word changes)

p_hi = the deficit at which the section 4 row (w 15) reaches T2 - 2 sigma (linear interpolation; p_hi = 1 beyond the
table's 0.5 end). B_T = the OORT3D transfer shift of class-N V at p_hi (row w 15 M1 of `oort3d_forecast.json`,
interpolated, plus 0.003 for mock noise). If p_hi > 0.5, B_T = 0.026, the largest class-N shift of any OORT3D cell at
p = 1, plus noise. Print V - B_T for OORT1's primary V (+0.0615 +- 0.0160) and the A2 rule's would-be word on
[V - B_T, V] as information. **This changes no word of OORT1.** The transfer is a model (OORT3D "Limits"). It bounds only
selection that acts on the sky position at discovery.

## 7. Twins

T-a: one mock catalogue with a planted deficit (w 15, p 0.6), run through the run's code, must read word 2 or 3.
T-b: one mock catalogue with no deficit must read word 4 or 5.
T-c: one digit of one row of the export mutated in a copy: sha256 mismatch, refused.

## 8. Order

This draft is committed alone as frozen criteria (on the owner's word) -> code committed -> gate -> one run -> RESULT.
