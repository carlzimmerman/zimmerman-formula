# FMX1 FREEZE (2026-12-10): FM v5b, committed before any Gault HUD cube is fitted with any v5 version

Frozen version: **v5b** (FROZEN_CRITERIA.md section 2 as changed by DEPARTURES D2; graded K1L by D3; no v5c, D4).
Run: `FM5=v5b python3 -I -B fmx1_run.py huds` (all 11 Gault cubes + the record's AGC 114905 C+D cube as information).

sha256 (as committed with this file):
- fm5.py       e1d9d1adaf214c6e2533a95c3501b6c69a37177436eb892c62a4299737c80753
- fmx1_run.py  1dd65fe3d744983f99b9cef6cca0baea0e4b19c481ef43b1f8272e52126c113b
- mock5.py     4ef175b755d3edc569edb6493e62455fa130e8af8a85e87471a5cf25bda71506
- RHC1 fm.py (read-only import)      a79515ab23ff5932007d972e6b29ad2a904f6efadcda257dc587463ef743345b
- RHC1 rhc1_run.py (read-only import) c0e6ff22d42892e905bf7dcb558ab52632434921457be42f27a31958828daeac

Control numbers (v5b):

| control | number | line | result |
|---|---|---|---|
| K-unit | 3e-4 | <= 0.01 | PASS |
| K2 all points | median 0.028 | <= 0.05 | pass |
| K2 per galaxy | DDO 154 0.018, DDO 168 0.032, DDO 87 **0.105** | each <= 0.10 | **FAIL** (DDO 87) |
| K1L (D3, S/N matched) | 43/44 ok; B +0.072 +- 0.020; coverage 0.70 | >= 75 %, abs(B) <= 0.10, 0.45-0.95 | PASS |
| K1V | 22/22 ok; mean -0.540; minus B -0.611 | -0.60 +- 0.15 | PASS |
| MUTATE (a) | K1L at a0 x 10: -0.408 | must fail | fails |
| K1L frozen noise (information) | 38/44 ok; mean -0.268; sd 0.93 | - | would fail |

v5a (not frozen): K2 FAIL 0.095 (DDO 168 0.214, DDO 87 0.104).

**Consequence fixed now, before any HUD number:** K2 fails, so by section 6 the word is NOT EVALUABLE on both
footings whatever the HUDs read. The HUD medians, the paired shift against RAW10, the law-mock null p and the LCDM
like for like are computed exactly as sections 5-6 say and reported as information, with the reading the lines would
give if K2 had passed. No version change after this file.
