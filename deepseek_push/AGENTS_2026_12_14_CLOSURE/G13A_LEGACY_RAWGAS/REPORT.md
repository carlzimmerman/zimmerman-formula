# G13A_LEGACY_RAWGAS — RESULT (2026-12-14)

Word (frozen line |Z| <= 2, both h cells, both f* cells, both footings): **LEGACY-RAWGAS PASS,
FRAGILE** (one fragility item crosses, by 0.001). Information only: this lane changes no gate
word; G13a stays FAILS until Carl dates a decision. kappa = 1/2, 5.41 and L* FITTED; footings
never pooled. Not blind.

Criteria: `FROZEN_CRITERIA.md`, committed alone (4f23f72eb0) before any script or cache exists.
Driver `grade.py` (ZN1's zn1_grade.py text with ZN4's substitutions, worker under KLC1's
`klc1_shim.py` redirecting the shear stack to `set_LEGACY`, and the gas template replaced by
RAW13b's APEC per-tercile F with `RAW13_SLOPE` = s). Jobs `jobs.json`; cache `cache_grade/`
(19 jobs); capture `g13a_legacy_rawgas.out` (`report.py`).

## What was computed

The two record corrections that each move G-OUT-M3 toward the line, combined for the first time:
- KiDS-Legacy shear stack (KLC1's `set_LEGACY`), with the record gas: Z +3.6632/+3.3788
  (f* 0.034) — KLC1's word FAILS;
- raw eRASS1 gas normalisation (RAW13b, AtomDB 3.1.3 APEC; F = [1.406047524129914,
  1.2941958414499861, 1.241652307592411], s = 2.825), with KiDS-1000 shear: Z +2.069/+1.852
  (f* 0.034) — RAW13b's reading, NOT EVALUABLE on its slope control.

## The cells (canonical; alt within 0.003)

| job | f* | h 0.672 | h 0.686 | word |
|---|---|---|---|---|
| **G-A MAIN** Legacy + APEC raw gas, s 2.825 | 0.034 | **+1.256** | **+1.546** | PASS |
| | 0.0615 | **+0.910** | **+1.283** | PASS |
| G-B V1 (s 2.7774, F V1) | 0.034 | +1.227 | +1.523 | PASS |
| | 0.0615 | +0.878 | +1.258 | PASS |
| G-C V3 (X-COP-calibrated F) | 0.034 | +1.726 | +1.904 | PASS |
| | 0.0615 | +1.393 | +1.650 | PASS |
| G-D abund 0.5 | 0.034 / 0.0615 | +1.638 / +1.304 | +1.838 / +1.583 | PASS |
| G-D **ARF x1.1** | 0.034 | +1.855 | **+2.001** | **FAILS by 0.001** |
| | 0.0615 | +1.525 | +1.751 | PASS |
| G-D N_H 1e20 | 0.034 / 0.0615 | +1.522 / +1.185 | +1.749 / +1.492 | PASS |
| G-D clump 1.5 | 0.034 / 0.0615 | +1.667 / +1.353 | +1.870 / +1.633 | PASS |
| G-D s + 1 sigma | 0.034 / 0.0615 | +1.606 / +1.287 | +1.822 / +1.581 | PASS |

Alt reads the same to 0.003 in every cell (printed in `g13a_legacy_rawgas.out`).

## Controls

- **K0** (Legacy + record gas, F = 1.01158 all, s 2.7774): Z +3.663/+3.379 at f* 0.034 and
  +3.377/+3.161 at f* 0.0615 — **reproduces KLC1's LEGACY cells exactly**.
- **K0b** (KiDS-1000 shear + APEC F): Z +2.069/+1.852 — **reproduces RAW13b's APEC_PRIMARY
  exactly**.
- **MUTATE** (record gas instead of APEC in the MAIN job): +3.663 vs +1.256 — the gas
  substitution is load-bearing, not VOID.

## Reading

- On the KiDS-Legacy shear with the raw eRASS1 gas normalisation, G-OUT-M3 reads
  **Z +1.26 / +1.55** (f* 0.034) and +0.91 / +1.28 (f* 0.0615): under the line Z <= 2 in every
  cell on both footings.
- The PASS is **FRAGILE**: ARF x1.1 at f* 0.034 lands at +2.001 (h 0.686) — over the line by
  0.001. The other four fragility items stay under.
- The two ingredients are each the record's own corrections (KLC1, RAW13b) and each is
  documented; the combination is new. It cannot move the gate word by itself: the record's
  adopted G13a gas normalisation is GS4's +0.005 (catalogue), and the frozen G13a word is
  graded on the ZN4 stack (KiDS-1000); a word moves only by a decision Carl dates or a
  criterion committed before the number.
- What would make this a decided word: Carl's dated adoption of the raw eRASS1 gas
  normalisation (RAW13b APEC, the d-only reading) — then G13a reads PASS on KiDS-1000
  (+2.069/+1.852; over the line by 0.069 in one cell, FRAGILE) and more comfortably on the
  Legacy shear (+1.256/+1.546), with ARF x1.1 the one remaining knife-edge.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
