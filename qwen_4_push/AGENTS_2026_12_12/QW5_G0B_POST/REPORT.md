# QW5_G0B_POST — the post-crossing continuation at the 2400-shell S-cos device: the signed delivery does not move, and the target stays out of reach

**Word: OPEN (exact step).** The step is the frozen slipped-sign discriminator, which
misses its threshold by 0.0039 at one of four cells (D11), and — separately — the
wall-off arms' termination at `log M_b = 9` (D7). Everything the step blocks is measured
beside it, per footing and never pooled:

- **`D_3` is UNCHANGED (numbers).** At the frozen benchmark (`log10 M_b = 10.75`,
  `z = 0.3`) the continuation arms give `D_3 = 0.08470` and `0.08655` canonical /
  `0.07801` and `0.07849` alt against the frozen `0.08570` / `0.07770`: **every
  movement is <= 1.168 %**, far inside the frozen 5 % band.
- **The target is FAIL.** `D_3` against 1 is 11.5-11.8x short canonical and 12.8x short
  alt; the charitable reading (`1 - X/(C_law/M_b)` = 0.39676 / 0.45352) fails too, by
  4.58x / 5.78x.
- **The corrected-sign transport identity HOLDS in every cell of every arm that
  completes**: ratios 0.935-1.002 on both footings and both masses (P3).
- **The pure multi-stream arm moves the delivery DOWN, not up**: where it completes it
  delivers **14.3-14.5x less** charge inside the record's surface (0.00546 / 0.00833
  canonical, 0.00495 / 0.00754 alt at `log M_b` 10.45 / 11.5 against 0.07823 / 0.12076
  and 0.07092 / 0.10930), and it fails the identity.
- **Conservation closes exactly**: the count ledger residual is 1.9e-15..4.4e-15 over
  5,700-5,950 surface crossings per cell; the donor book residual is 0; the energy book
  `Q_req/M_pass` = 0.0598 / 0.0755.

Criteria `FROZEN_CRITERIA.md` committed ALONE first at `394e65db34`, before any script,
run or number of this lane existed. Information only; adopts nothing; changes no gate
word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (`a0 = 9.3603e-11`) and alt
(`1.1312e-10 m s^-2`) are never pooled. Every number below is produced by
`qw5_post_engine.py` (36 runs), `qw5_post_analyze.py`, `qw5_post_twins.py` or the control
scripts, or read from a committed file named inline; the merged record is
`QW5_G0B_POST_results.json`, the run table `qw5_post_analyze.out`.

## 1. The question, and why the device cannot run a continuation "as frozen"

Codex (`astra_63_push/WAVE4_CLOSE.md` item 1) named this the first blocker: QW4_G0B_FLUX
measured the signed delivery at the moving third caustic, `D_3 = 0.08570` canonical /
`0.07770` alt against 1, and said plainly that the record's independent-shell equation is
exact only up to the crossing. The task here is to put QW5_FORMATION_CONT's post-crossing
continuation through the same moving-boundary accounting at the same 2400-shell S-cos
device and remeasure.

The device is `fable52_push/FLD1_fold_reach/fld1_shells.py` run through CSD1's own text
insertions (`csd1_shells.py`, `A = 11.3`, `z_i = 10`, `N = 2400`, scaled grid, law on). It
**is** rerunnable exactly as frozen, and this lane proves it: the null arm reproduces all
six stored S-cos histories with a maximum relative deviation of **0.000e+00 over 72
columns x 667 rows** — bit-identical, NaN positions included (P1/C1).

It **cannot** carry a continuation exactly as frozen, and the reason is CSD1's own
sentence: *"behind the fold FLD1's independent-shell equation is not exact (each shell
keeps its Lagrangian enclosed charge) and the central reflection is FLD1's device; the
action gives no answer there"*. The continuation says the opposite on both counts:

1. the acceleration is the position-only field `a(x) = -(1+Q_tot(x))/x^2 + W'(p(x))`, with
   `Q_tot` the sum over streams (QW5 T2(i)), not each shell's frozen label charge; and
2. crossing is an ordinary event, not a reflection.

`FROZEN_CRITERIA.md` therefore froze the substitution before any number existed (D1):
**S1** — every occurrence of the label charge `MX_i` in the force and in the wall radius
becomes the position-only enclosed charge `Q_tot(r)` (exact rank sum, CIC variant as
`sensitivity MSC`); **S2** — the wall is off in the pure arm (`MS`) and kept with `Q_tot`
in `MSW`; **S3** — the QW5 pressure channel `a_p = -(2 c_s2/Dx)(rho_i - rho_{i-1})/(rho_i
+ rho_{i-1})` at `c_s = 131 / 133 m/s` (QW5's `c_s2_crit x a0 r_M`) and at 10x, switched
on at `t_on = 0.8 t_first` of the same cell. Every other ingredient is the device's own.

## 2. The control: this is the device

| check | measured | rule | word |
|---|---|---|---|
| P1 null arm vs the stored device, 6 runs x 72 columns x 667 rows | max rel dev **0.000e+00**, all six bit-identical (NaN included) | <= 1e-6 | **PASS** |
| C2b frozen benchmark recomputed from the stored JSONs | **0.08570** / **0.07770** (max dev 3.53e-5) | <= 1e-4 | **PASS** |
| P2 corrected-sign identity on the frozen arm | canonical **1.0068** (10.45) / **0.9952** (11.5); alt **0.9719** / **0.9687**; slipped **0.3526 / 0.3692 / 0.3951 / 0.3882** | corr in [0.75,1.25], slipped <= 0.65 | **PASS** |
| C2a v=0 reduction (Reynolds at rest) | 9.376e-13 | <= 1e-10 | **PASS** |
| C2c comoving boundary (v = Rdot, S = 0) | 3.644e-13; Q drift 8.512e-16 | <= 1e-10 | **PASS** |

P2 reproduces QW4's K4 ratios digit for digit (1.0068 / 0.9952 / 0.9719 / 0.9687 against
0.9123-1.0068 over six runs; the two extra masses 9.0 match too). The harness is the
device, the reader is the record's, and the frozen benchmark is reproduced before any
continuation number is read.

## 3. The four arms, and what each actually did

Thirty continuation runs, six per arm, three masses x two footings (`qw5_post_analyze.out`
carries the full table with steps, wall time, termination, radii and the end-of-run
delivery).

| arm | what it is | what happened |
|---|---|---|
| **MS** | S1 exact rank charge, **reflection off** (the pure QW5 multi-stream statement) | terminates at `log M_b = 9` (both footings, `r_min < 1e-3 kpc`, t = 0.6938 / 0.6939 TU = 0.678 Gyr, 468 / 471 steps, before the record's `R_3` exists); at 10.45 and 11.5 it completes but delivers **14.3-14.5x less** inside the record's surface |
| **MSC** | S1 with CIC deposition (QW5's own force representation; D8) | same termination at 9.0 (464 / 467 steps); at 10.45 / 11.5 the same 14.3-14.5x reduction (0.00546 / 0.00833, 0.00495 / 0.00754) |
| **MSW** | S1 only — rank charge, **the device's own regularization kept** | completes all six cells; its own third caustic moves out (117.9 / 223.3 kpc canonical, 120.7 / 216.1 alt against the frozen 74.9 / 168.1), but at the record's surface `D_3` moves by <= 1% |
| **P / P10** | S3 — the frozen device plus the QW5 pressure at 1x and 10x the critical value | complete all six cells; the pressure does **not** remove the device's fold (the wall is not a label caustic); at its own inflated "R_3" the delivery wanders over 0.07-1.48, which is exactly why the accounting surface is the record's and not the arm's (D4) |

The `MS`/`MSC` termination is the measured form of CSD1's caveat: with the reflection gone,
the inner label edge falls through the centre, where `U(y) = a0 y/(a0 - |y|)` diverges as
`y -> a0` and the reduced law gives no answer. That is not a numerical accident — the same
integrator, the same ICs and the same `dt` rules reach `z = 0` in every other arm.

## 4. The signed delivery, per footing, against 1

The accounting surface is the record's own moving `R_3(t)`, read-only from the stored
CSD1 run of the same footing and mass (D4); the benchmark is QW4's bilinear interpolation
over the 9 / 10.45 / 11.5 cells in `log M_b` and in `z` (0 and 2.2).

| arm | footing | `D_3`(bench) | frozen | movement | target (1) | charitable (0.39676 / 0.45352) |
|---|---|---|---|---|---|---|
| MSW | canonical | **0.08470** | 0.08570 | **1.168 %** | FAIL (11.8x short) | FAIL (4.68x short) |
| MSW | alt | **0.07849** | 0.07770 | **1.015 %** | FAIL (12.7x short) | FAIL (5.78x short) |
| P | canonical | **0.08591** | 0.08570 | **0.240 %** | FAIL (11.6x short) | FAIL (4.62x short) |
| P | alt | **0.07801** | 0.07770 | **0.404 %** | FAIL (12.8x short) | FAIL (5.81x short) |
| P10 | canonical | **0.08655** | 0.08570 | **0.989 %** | FAIL (11.6x short) | FAIL (4.58x short) |
| P10 | alt | **0.07833** | 0.07770 | **0.814 %** | FAIL (12.8x short) | FAIL (5.79x short) |

The z=0 cells move the same way (MSW 0.08880 / 0.08256 against 0.09039 / 0.08189; P10
0.09119 / 0.08260). No arm reaches 1, or the charitable 0.397 / 0.454, in any cell of any
mass — the largest value any continuation arm reaches at the record's surface is 0.11727
(MSW, canonical, 11.5), below the frozen device's own best cell 0.12076.

**The pure multi-stream arm, where it completes, goes the other way.** At `z = 0` the
charge inside the record's `R_3` is 0.00546 (canonical, 10.45), 0.00833 (canonical, 11.5),
0.00495 (alt, 10.45), 0.00754 (alt, 11.5) against the frozen 0.07823 / 0.12076 / 0.07092 /
0.10930: a factor **14.33 / 14.50 / 14.33 / 14.50** less. The wall was not merely a
regularization; in the frozen device it is what sweeps material out into the third
caustic. Remove it and the delivery collapses, by the same factor on both footings.

## 5. The local ledger, conservation and the target

For each completing arm and footing, at the record's surface, over the whole admissible
segment (from the first output with `R_3 > 0`, `C_law > 0` and a finite `Rdot_3`):

| quantity | MSW canonical | MSW alt | P canonical | P alt | P10 canonical | P10 alt |
|---|---|---|---|---|---|---|
| `I_corr/Delta Q` | 0.9754 / 1.0024 | 0.9564 / 0.9754 | 1.0006 / 0.9991 | 0.9535 / 0.9710 | 0.9350 / 0.9884 | 0.9635 / 0.9762 |
| `I_old/Delta Q` (slipped) | 0.6106 / 0.5344 | 0.5969 / **0.6539** | 0.3204 / 0.3206 | 0.3622 / 0.3317 | 0.4355 / 0.3249 | 0.4254 / 0.3271 |
| crossings out / in (10.45) | 2207 / 3521 | 2195 / 3515 | 2282 / 3604 | 2247 / 3570 | 2310 / 3632 | 2315 / 3637 |
| count-ledger residual | 4.4e-15 | 1.9e-15 | 0.0 | 1.9e-15 | 2.5e-15 | 1.9e-15 |
| `Q(end)/q_total` | 3e-4 | 3e-4 | 3e-4 | 3e-4 | 3e-4 | 3e-4 |

(The two ratio columns are the `log M_b` 10.45 and 11.5 cells, in that order.)

- **P6 donor debit**: `gain = debit`, residual 0 in every cell and on the benchmark;
  `Q_req = 2.00e11` canonical / `2.52e11` alt `M_sun` against `P_patch = 3.35e12`
  (`Q_req/P_patch` 0.0598 / 0.0755). **PASS.**
- **P7 conservation**: label charge exact by construction (`q_total = 9.5120e13 M_sun`,
  no source or sink in the device); the exact count ledger closes at 0.0-4.4e-15; the
  enclosed charge never exceeds the total (ratio 3e-4). **PASS.**
- **P9 energy book**: `Q c^2` moved and debited (residual 0); `Phi_3/c^2` = 3.104e-07
  canonical / 3.397e-07 alt from R6CONV's committed column; `Q_req/M_pass` = 0.0598 /
  0.0755. **PASS** (bookkeeping only — the device has no energy integral, D9).
- **P4/P5 target**: FAIL on every arm and footing, as the table of section 4 shows.

**So the ledger is not the obstruction, and neither is the identity. The delivery
magnitude is** — exactly QW4's finding, now measured through the continuation: the flow
puts 8.5-8.7 % of `C_law(R_3)` inside `R_3` and no continuation member moves it by more
than 1.2 %.

## 6. Does the transport identity hold? Yes for the arms that complete — with one
caveat that is a threshold, not a physics, failure

P3, per arm, both footings, both masses (the direct `log M_b = 10.75` cell promised in the
criteria is withdrawn with its reason in D5 — the record has no stored surface there — so
the identity is measured on the 10.45 and 11.5 cells, which carry every graded number):

| arm | corrected `I/Delta Q` | slipped | word |
|---|---|---|---|
| MS | 14.84, 21.01, 40.54, -39.01 | -8.39, -14.62, -34.11, 45.41 | **FAIL** |
| MSC | -155.47, 11.84, 40.53, -17.00 | 161.95, -5.46, -34.10, 23.38 | **FAIL** |
| MSW | 0.9754, 1.0024, 0.9564, 0.9754 | 0.6106, 0.5344, 0.5969, **0.6539** | **FAIL (slipped sub-gate only)** |
| P | 1.0006, 0.9991, 0.9535, 0.9710 | 0.3204, 0.3206, 0.3622, 0.3317 | **PASS** |
| P10 | 0.9350, 0.9884, 0.9635, 0.9762 | 0.4355, 0.3249, 0.4254, 0.3271 | **PASS** |

Read plainly: **the corrected-sign identity holds at the record's surface in every cell of
every arm that reaches `z = 0`** (0.935-1.002, i.e. inside QW4's [0.75, 1.25]). It fails
badly in the two wall-off arms, where the surface is no longer a material boundary the
band estimator can describe. And the frozen slipped-sign discriminator, calibrated on the
device's own `R_3` where the flow is organised, misses `I_old/Delta Q <= 0.65` by
**0.0039** at the `log M_b = 11.5`, alt cell of MSW (0.6539), because the band there
carries mixed-sign flow: `|v_out|/|Rdot_3|` has median 1.68 and the two signs nearly
cancel in the integral. That is D11: a criteria-precision failure of a twin discriminator,
not an ambiguity in the corrected identity (0.9754 at that cell). It is reported, not
waived, and the verdict rule's OPEN is triggered by it.

## 7. Twins and controls

| | script | result |
|---|---|---|
| T2 | `twins/T2_phantom_not_once.py` | **FAILS AS REQUIRED**: debit 0 leaves +1.000000000, debit 2Q leaves -1.000000000, each to 1e-9 |
| T3 | `twins/T3_label_force.py` | **FAILS AS REQUIRED**: the label force at a coincident pair differs by 1.02e-04 / 8.40e-05 (>= 1e-6), the rank force by exactly 0 |
| T1 | `twins/T1_slipped_sign.py` | **caught at 3 of 4 cells** — slipped 0.6106 (canonical 10.45), 0.5344 (canonical 11.5), 0.5969 (alt 10.45) — and **missed by 0.0039** at the alt 11.5 cell (0.6539 against 0.65); all three catches are marginal (D11) |
| C1 | `twins/controls/C1_null_reproduction.py` | **PASS**: 0.000e+00 over all six runs, 72 columns x 667 rows |
| C2 | `twins/controls/C2_synthetic_reductions.py` | **PASS**: 9.376e-13 (v=0), 3.644e-13 (comoving), drift 8.512e-16 |
| C3 | `twins/controls/C3_force_algebra.py` | **PASS**: label = rank at the IC to 0.0; rank coincident-pair difference 0.0; CIC vs rank 6.31e-03 / 4.49e-03 printed |

`twins/` and `twins/controls/` carry the six scripts; `qw5_post_twins.out` is the capture.
The T1 miss is the honest twin failure the protocol asks to be declared.

## 8. What this establishes, and what it does not

It establishes, with numbers and per footing: the S-cos device is reproduced bit-for-bit;
the post-crossing continuation **does not move** the signed delivery at the record's
surface (<= 1.168 % on every arm); the target `D_3 = 1` is **not reached** (11.5-12.8x
short; even the charitable reading is 4.6-5.8x short); the corrected-sign transport
identity **holds** through the continuation wherever the arm completes; the ledger and the
count book close exactly; and the pure wall-off multi-stream continuation **reduces** the
delivery by 14.3-14.5x and cannot be followed at `log M_b = 9`.

It does not: reach the rule-6 target; produce a continuation-derived caustic (the surface
is the record's); establish that any observed object satisfies these premises; reopen G0b
or change any gate word; or regrade any frozen number of QW4, QW5 or CSD1.

## 9. Remaining open steps (named)

1. **A continuation-derived surface.** The record's `R_3` is a wall-reflection counter.
   A fold-tracking zero of `min_lambda J` on a continuum interpolant (QW5's named step),
   applied at the device level, would give a surface the continuation itself defines —
   the only way to ask the delivery question without borrowing the frozen device's
   boundary.
2. **The wall-off termination at log M_b = 9.** `r_min < 1e-3 kpc` at 0.678 Gyr, before
   `R_3` forms; the missing ingredient is a regularization of `U(y) -> a0` that the
   action supplies (a polarization cap, a pressure at the local caustic scale, or a
   central passage with a resolved core) — not a device.
3. **A pressure arm that actually removes the fold.** The QW5 critical value (131 / 133
   m/s) is set by a 1e-6 `r_M` caustic spacing; the device's wall is not that caustic, so
   the pressure leaves the fold intact. A pressure calibrated to the device's own
   fold spacing is a different member and needs its own grade.
4. **The slipped-sign discriminator.** 0.65 was calibrated on the device's own `R_3`;
   at a prescribed surface with mixed-sign flow it separates by 0.0039 too little. A
   0.70 threshold, or a per-cell `|v_out|/|Rdot_3|`-aware discriminator, would be the
   re-frozen instrument (D11).
5. **Energy at the device level.** No energy integral exists (time-dependent background,
   ramped baryon, `U(y)` not a potential in `r`); an action-level comoving energy for the
   S-cos family is open.
6. **5.41** stays FITTED; nothing here is evidence about it (K9's token scan is empty).

## 10. Hypothesis set attached to every number

The 2400-shell device: `fld1_shells.py` at `0d9227c7d5` with CSD1's insertions at
`c7b3195af1`; `A = 11.3`, `z_i = 10`, `N = 2400`, scaled grid `X in [0.03, 15] XM`,
KD1's footing settings, `EPS = 1 kpc`, `FW = 1.2`, KDK leapfrog with the device's adaptive
`dt` rules, 0.02 Gyr output cadence, `nice -n 19 python3 -I -B`. The continuation:
S1/S2/S3 exactly as frozen (D1-D3), `t_on = 0.8 t_first`, wall cap 2700 s, step cap 4e6,
`r_min` stop 1e-3 kpc. The accounting: the record's `R_3(t)` from the stored run,
`C_law = mph(R_3)`, `w = 0.05` band, CSD1's `+-0.25 Gyr` `Rdot_3` estimator, QW4's
bilinear benchmark. No random draws; no network; no CMB input anywhere in the chain.

## 11. Reproduction

```
cd qwen_4_push/AGENTS_2026_12_12/QW5_G0B_POST
python3 -B qw5_post_driver.py base      # 6 null runs (control C1; the 10.75 attempts are withdrawn, D5)
python3 -B qw5_post_driver.py cont      # 30 continuation runs (MS, MSC, MSW, P, P10)
python3 -B qw5_post_analyze.py          # P1-P9, C2b/C2a/C2c, tables -> QW5_G0B_POST_results.json
python3 -B qw5_post_twins.py            # twins + controls -> qw5_post_twins.out
```

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
