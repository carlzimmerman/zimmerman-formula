# OCR1C RESULT: OCR1's Cepheid gate with corrected DR4 parallaxes, and an error found in OCR1

2026-12-21. Word: **OCR1C-GATE-PASS** (not FRAGILE). Information only; no gate word moves; adopts nothing. kappa = 1/2, 5.41 and L* FITTED. Footings never
pooled. Criteria 83ce5ecb25, committed alone before the fetch. OCR1's as-frozen word stays NO VERDICT (DISTANCE SCALE).

## 1. The gate passes with Gaia's own correction

| | N | median parallax x distance | gate 0.93..1.07 |
|---|---|---|---|
| raw (OCR1 as frozen, reproduced) | 991 | 0.7845 | FAIL |
| **corrected (`tentative_parallax_bias`, median -59.4 microarcsec)** | 1,360 | **1.0338** | **PASS** |
| corrected, the same 991 stars | 991 | 1.0298 +- 0.0047 | PASS |
| four distance brackets | 1,080 to 1,360 | 1.0005 to 1.0572 | PASS |

So our Cepheid distances were right to about 3 %; the raw DR4 parallaxes were not. Mutations: wrong sign 0.618 FAIL, distances x 1.15 1.189 FAIL (both bite).
A permuted correction still passes (1.015): the gate cannot see the star-to-star part, as the criteria said.

## 2. ERROR IN OCR1: 991 of its 3,615 "Milky Way" Cepheids lie far outside the Milky Way

`cep_distance` finds each star's metallicity from its own distance, [Fe/H] = 0.57 - 0.060 R. For a star 880 kpc away that is about -52, which makes the star 27
magnitudes too faint and puts it a few parsecs from the Sun. 1,114 stars beyond 100 kpc were pulled inside 30 kpc this way, 945 of them in the Andromeda and Triangulum
fields (the rest not identified), and 991 entered the disc sample. They have almost no proper motion, so they return the Sun's own velocity. Nearly all fell in the 8-9 kpc bin.

| 8-9 kpc bin | N | V (km/s) | vR | vz |
|---|---|---|---|---|
| OCR1 as published | 1,208 | **240.28 +- 0.46** | -13.1 | +7.9 |
| only the distant stars removed (no parallax used) | 310 | **225.93 +- 0.95** | -1.5 | -0.4 |
| corrected parallax against distance, 5 sigma (frozen in the criteria) | 324 | **227.36 +- 1.03** | -1.5 | +0.6 |

Thresholds 3 and 8 give 227.4 and 227.7. V_c(R0) goes from 240.2 to about 227 to 228. From 9 to 17 kpc no bin moves by more than 1.4 km/s.
**No MWB1 or LFL1 label of OCR1 changes: NOT DIAGNOSTIC / LEVEL on both footings before and after** (only the "R0 dependent" tag moves).

## 3. What quoted the wrong number (`ocr1c_corrections.py`)

- **P3RC, case C:** EXCLUDED at 6.97 / 5.83 sigma becomes **UNDECIDED at 3.0-3.4 / 1.9-2.2 sigma** (canonical / alt). Its lane word stays P3RC-UNDECIDED.
- **MWCUR1:** the bin read 11.4 km/s above the record's giant-star curve; repaired it is 1.2 to 2.6 below. The two now agree near the Sun. Its remark that OCR1
  stays at 220-230 km/s out to 18.5 kpc is unaffected.
- **G12R1:** cases C13 and C12 stay LEVEL on both footings (canonical C12 Delta -6.08 becomes -6.25 / -6.11).
- **A0V1 / OUT1 (`ocr1c_a0fit.py`, their estimator unchanged): the repair makes this slightly worse for form B.** The a0 the Cepheid bins ask for goes from 1.738e-10 to
  **1.78e-10 to 1.80e-10**: 4.9 to 5.0 sigma above canonical (was 4.1), 2.4 to 2.5 above alt (was 2.3). The bad bin was not the cause of that tension; the cause is the
  outer disc, flat at 220 to 230 km/s from 12 to 18 kpc, which Monari's curve shows too. A0V1's label for this set (X) and OUT1's word (UNDECIDED) are not regraded here.
- OCR1's DR3 rehearsal has the same fault (403 of 2,820 stars). No published document quotes 240.28 (searched .md and .tex).

## 4. Against Monari (information; mostly the same stars)

From 10 to 17 kpc the repaired bins agree with Monari's DR4 Cepheid curve to 0 to 3 km/s, two different methods. At 9.5 kpc ours is 6 km/s lower. Ours has no usable bin beyond 19 kpc.

Lean: 6 theorems (gate rule, the runaway step), standard axioms, both false twins fail. See DEPARTURES.md.
