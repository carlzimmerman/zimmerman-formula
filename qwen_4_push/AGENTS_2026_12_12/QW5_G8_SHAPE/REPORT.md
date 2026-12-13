# QW5_G8_SHAPE · REPORT

Lane QW5_G8_SHAPE, qwen_4_push wave 2026-12-12. Frozen criteria `FROZEN_CRITERIA.md`, commit `0b98fedf65`,
committed **alone** before any script, number, capture or results JSON existed in this folder. Branch `main`;
pathspec commits only; every other lane and every record file read-only; no network.
**Information only: adopts nothing, changes no gate word.** kappa = 1/2; the share 5.41 and L* are **FITTED**.
Footings never pooled: canonical `a0 = 9.3603e-11 m/s^2`, alt `a0 = 1.1312e-10 m/s^2`.

---

## 1 · The verdict

**NO-GO (scoped): the enumerated family has no member that lands S4 in band, reaches the G6 floor with its own
length, is G8-healthy and is SFR1-stable — and the decisive obstructions are proved for the class, not merely
scanned.** 672 graded members (14 computed shapes × 8 frozen shape constants × 3 member classes ×
2 footings, plus the SFA1 Gaussian as a cited row); **0 full passes**. The closest members reach **3 of the 5
sub-tests** under the record's own G8 components (`P2a`, `P2b`, `G8a`, `G8c` — class II `step` at `c >= 3`)
and **2 of 5** under the frozen `P3` (which also carries G8b(ii), D2). The words "pass"/"P1-P4" below
are this lane's frozen test rule (`FROZEN_CRITERIA.md` section 5); they are not the record's gate words, and no
gate word is written or changed here.

Beside the word, three results that change what the next wave should try:

1. **The S4 overshoot is curable, and the cure is named.** `din` — the record's own tanh interpolating form
   `x^2/(1+x^2)` (FXG2's `N-RE-din`) — at the shape constant **`c = 2`** reads
   **S4 `1.1625` canonical / `1.2194` alt** and **EXT `1.1647` / `1.2009`**, both **inside** their bands, with
   the bins chi2 `7.398` / `8.610` against the line `14.067`. That is the first `r_e`-keyed shape on record
   inside the G2 band on **both** footings. It is an **edge** pass (population scatter wider than the band,
   section 6) and it is **not** a lane pass: it fails the single-mechanism G6 clause, G8c and SFR1.
2. **The obstruction is not the S4 overshoot, and the two halves exist separately.** Across all 672 members
   `P1 ∧ P2b = 0` — and `P1 ∧ P2b ∧ P3` stays `0` under either reading of G8b (D2). The G6-reaching,
   G8-healthy half is the record's own `step` at `c >= 3` (single branch, or with the hard cap at L*: pal4 `0`,
   r99 `172.4-347.3` pc, `G8a` **and** `G8c` pass) — and it misses the band by `0.061-0.165` in S4 and by
   `8.6-13.4` in the bins chi2 (`22.6-27.5`). The in-band half is the soft family (`din`, `gk`, `erf`, `atan`,
   `cedge`, `qd`), whose own Pal-4 screen reads `0.66-0.84` against the `0.02` line. **No member is both.**
3. **SFR1 closes the family outright.** Every one of the 14 profiles is a low-pass kernel:
   `min F^(q)` over `q ∈ [10, 1000]` runs from `-0.0908` (`step`) to `+0.0016` (`mu`) against the frozen
   `0.5` line, and the implied growth at `q = 100` is `64.5x` (`mu`) to `5.2e6x` (`cedge`). No shape in the
   family can be certified SFR1-stable, and the record's only lift of a smoothed screen (SFA1's, lifted in
   SFR1) is the one SFR1 proved unstable.

| item | word | the number that carries it |
|---|---|---|
| the frozen question (P1-P4, both footings) | **NO-GO (scoped)** | 0 passes / 672 members; closest 3 of 5 (record G8 components), 2 of 5 (frozen P3) |
| the in-band shape | **IN THE FAMILY (`din`, c = 2), not a lane pass** | S4 `1.1625`/`1.2194`, EXT `1.1647`/`1.2009`, chi2 `7.398`/`8.610`; edge pass (pop sd `0.0240`) |
| G6 by the shape's own length (P2b) | **INCOMPATIBLE with P1** | P1 rows' pal4 `0.66-0.84`; P2b rows' chi2 `22.6-27.5`, S4 `0.996-1.100`; `P1 ∧ P2b = 0` |
| the G8-healthy + G6-reaching half | **IN THE FAMILY (`step`, c >= 3), not a lane pass** | pal4 `0`, r99 `172.4-347.3` pc, G8a ✓ G8c ✓; chi2 `22.6-27.5`, S4 `0.996-1.100`; class II breaks the dwarfs; P4 fails |
| G8c (the record's switch clause) | **INCOMPATIBLE with P1, shape-independent** | at `M = 1e11 M_sun`, `r_M = 12204.4` pc; `S_hi(100 pc) = 0` to `8.1e-3` against `S_lo = 1` |
| SFR1 stability (P4-K) | **FAILED by every shape** | `min F^ = -0.0908..+0.0016` (line `0.5`); growth `64.5x..5.2e6x` at `q = 100` |
| class II (single branch) | **breaks the dwarfs** | dwarf length `4.43e4`-`inf` pc against `LMAX = 272.6` pc, all 224 rows |
| the SFA1 Gaussian at `ell := r_e` | **cited: canonical only, G6 not reached, SFR1 unstable** | `6.84313` kAU inside `[6.494, 6.978]`; alt `6.84313` under `[6.978, 7.365]` by `0.0020` in S4 |

---

## 2 · What the record fixes and what the shape supplies

**No framework parameter is fitted by this lane.** Every member has **0** fitted record parameters: `a0`, `L*`,
`ell`, `g_ext`, `mu`, `eta`, the band, the chi2 line, the Pal-4 line and the floors are the record's numbers,
never varied. The record fixes the **length** (`r_e`); the shape supplies only the **dimensionless profile**
and, in TIER 2, one **O(1) constant `c`** printed in every column.

| record-fixed (never fitted here) | value | source |
|---|---|---|
| `G, M_sun, AU, PC, c` | 6.6743e-11; 1.98892e30; 1.495978707e11; 3.0856775814913673e16; 2.99792458e8 | TWR1 `twr1.py:38`; SFA1 `sfa1.py:63` |
| `a0` per footing | 9.3603e-11 / 1.1312e-10 m s^-2 | FREEZE.md; ARA3/TWR1 |
| G2 band / bins line | 1.1614-1.1814 / 1.1917-1.2267; chi2 <= 14.067 | FREEZE.md row G2; MUT1/FXG2 reading R |
| G6 line / D10 floor | Pal 4 max S <= 0.02; 21.68 / 22.85 pc | FREEZE.md row G6; D10 README |
| `L*` | 25 pc, **FITTED**, the record's own screen | FREEZE.md; MUT1 `STEP25` |
| switch threshold | `g* = a0` | FXG2 section 3 |
| `g_ext`(WB) | 1.9e-10 (primary); 1.778e-10 (G1, beside) | ALT1/CQ1; GATE_PATHS G1 |
| `g_ext`(Pal 4) | `x_e a0`, D10's band; the record's `GE["P4"]` list grades G6 | D10; mut1_core `GE` |
| mass bands | WB 0.5-2.5 M_sun (char 1.5); P4 1.1028e4-4.154e4 (char 2.94e4) | ALT1/CW1; ALT1/CFG332 |
| `r_e` | `sqrt(G M / g_ext)` | FXG2 C2 RE key |
| `LMAX` | 272.6 pc | mut1_core |
| SFA1 / SFR1 numbers | cited, never recomputed | SFA1_A1_RESULT; SFR1 RESULT |

**Shape-supplied:** the profile `h` and its constants (`1`, `1/2`, `3/2`, `2`, `2/pi`, `e^-1`), the piece
structure, and the scale constant `c` on the frozen grid `{1/2, 3/4, 1, 3/2, 2, 3, 4, 6}`. **TIER 1** is `c = 1`
(no shape-supplied number at all); **TIER 2** is any other `c`, reported as a shape choice.

Arithmetic the lane performs on record constants (printed by the run, not assumed): `r_e(1.5 M_sun, 1.9e-10)
= 6.84313 kAU = 0.033176 pc`; `r_e(1.5, 1.778e-10) = 7.07401 kAU`; `r_e(Pal 4, 3e4 M_sun) = 7.78-57.22` pc
(record `GE` band) / `18.22-24.46` pc (D10 `x_e` band); `r_M(1e11 M_sun) = 12204.4` pc (can) / `11101.7`
(alt); the mass above which `r_M > L*`: `M_c = 4.196e5` / `5.071e5 M_sun`; the dimensionless onset a switch
needs to satisfy the record's own clause at `1e11 M_sun`: `x_on = L*/r_M(1e11) = 2.0484e-3` / `2.2519e-3`.
The one fixed dimensionless ratio the two environments offer: `r_e(Pal 4, strongest field)/r_e(WB) = 234.6`
(can) / `228.2` (alt).

---

## 3 · The family and the four tests (as frozen)

**Classes.** I: `hi = h(r/(c r_e))`, `lo` = form B's `step(25 pc)` (the record's own switch construction,
FXG2's). II: the same shape with **no** lo branch (the single-mechanism member). III: `hi = h(r/ell)`,
`ell = c r_e L*/(c r_e + L*)` (a soft minimum of the shape's EFE length and the record's `L*`, C^inf in `M`;
the **hard** minimum `min(c r_e, L*)` is printed beside in `g8shape_bands.out`).

**Shapes (14 computed + 1 cited).** Smooth monotone: `step`, `gk`, `din`, `mu` (the record's own `mu = x/(1+x)`),
`erf`, `atan`. Compact support: `css01` `[0,1]`, `ss231` `[2/3,1]`, `ss3`/`ss5` `[1/2,3/2]` (C^1 / C^2),
`css12` `[1,2]`, `cedge` (`exp(-1/x)`). Two-piece with continuous derivatives: `qp` (`x^2/2` then
`1-(1/2)exp(-2(x-1))`, value 1/2 slope 1 at 1) and `qd` (`x^2/(1+x^2)` then `1-(1/2)exp(-(x-1))`, value 1/2
slope 1/2 at 1). Cited: `sfa1`, SFA1's Gaussian with `ell := r_e`.

**Tests** (per footing, never pooled): **P1** the record's registered member pass (bins chi2 <= 14.067 **and**
S4 **and** EXT in band); **P2a** G6's graded word (`pal4 <= 0.02`); **P2b** the single-mechanism clause (the
shape alone screens Pal 4 **and** its own r99 reaches the D10 floor); **P3** (frozen) = `G8a ∧ G8b(i) ∧ G8b(ii) ∧ G8c`, where `G8a = bkey_kinetic_ok`, `G8b(i) = h' >= 0`,
`G8b(ii)` is mut1_core's force-monotonicity test and `G8c = switch_ok`; `P3r` = the record's own components
(`G8a ∧ G8b(i) ∧ G8c`, i.e. P3 without this lane's stronger G8b(ii), D2) is reported beside;
**P4** SFR1's stability (`min F^(q) >= 0.5` on `q ∈ [10, 1000]`, growth factor printed).

**Engine.** The record's own committed grader, imported read-only: `mut1_core.py` (`g2_grade`, `pair_S`,
`harness("bins")`, `harness("arm")`, `pal4`, `r99`, `sun_grade`, `bkey_kinetic_ok`, `switch_ok`, `health`) with
FXG2's three in-process patches. Controls C1-C3 reproduce FXG2's twelve rows, form B's `0.9925/1.0131` and
MUT1's `1.1719/1.1739/10.111/0.4248` **exactly** (`g8shape.out` stage 0; `g8shape_twins.out` controls).

---

## 4 · The pass table

**Counts over the 672 graded members** (`g8shape.out` stage 4; `tables.md`).

| class | footing | rows | P1 | P2a | P2b | P3 | P4 | full pass |
|---|---|---|---|---|---|---|---|---|
| I (switch on form B) | canonical | 112 | 8 | 112 | 9 | 0 | 0 | **0** |
| I | alt | 112 | 4 | 112 | 8 | 0 | 0 | **0** |
| II (single branch) | canonical | 112 | 8 | 9 | 9 | 85 | 0 | **0** |
| II | alt | 112 | 4 | 8 | 8 | 85 | 0 | **0** |
| III (soft cap at L*) | canonical | 112 | 8 | 112 | 0 | 11 | 0 | **0** |
| III | alt | 112 | 4 | 112 | 0 | 11 | 0 | **0** |

Joint counts, all 672: **`P1 ∧ P2b = 0`**, **`P1 ∧ P2b ∧ P3 = 0`**, `P1 ∧ P3 = 12` (all class II, where G8c
is NOT APPLICABLE), `P1 ∧ P4 = 0`, `P2b ∧ P4 = 0`. With the record's own components
(`P3r = G8a ∧ G8c`, dropping this lane's stronger G8b(ii), D2): **`P2b ∧ P3r = 17`** — every one of them a
class II `step`/compact member at `c >= 3` — and **`P1 ∧ P2b ∧ P3r = 0`** still, because all 17 fail `P1` on
the bins chi2 (`22.6-27.5`) and all fail `P4`. `P3r` counts: class I `0/112` both footings (G8c fails
everywhere, O1), class II `112/112`, class III `24/112`.

**The pass matrices** (`P1 P2a P2b P3 P4`; Y pass, n fail), class I, the record's own construction:

*class I, canonical (band 1.1614-1.1814)*

| shape | c=0.5 | c=0.75 | c=1 | c=1.5 | c=2 | c=3 | c=4 | c=6 |
|---|---|---|---|---|---|---|---|---|
| `step` | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYYnn | nYYnn | nYYnn |
| `gk` | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn |
| `din` | nYnnn | nYnnn | nYnnn | nYnnn | **YYnnn** | nYnnn | nYnnn | nYnnn |
| `mu` | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn |
| `erf` | nYnnn | nYnnn | nYnnn | nYnnn | YYnnn | nYnnn | nYnnn | nYnnn |
| `atan` | nYnnn | YYnnn | YYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn |
| `css01` | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn |
| `ss231` | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYYnn |
| `ss3` | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYYnn |
| `ss5` | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYYnn |
| `css12` | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYYnn | nYYnn | nYYnn |
| `cedge` | YYnnn | YYnnn | YYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn |
| `qp` | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn |
| `qd` | nYnnn | nYnnn | nYnnn | nYnnn | YYnnn | nYnnn | nYnnn | nYnnn |

*class I, alt (band 1.1917-1.2267)*

| shape | c=0.5 | c=0.75 | c=1 | c=1.5 | c=2 | c=3 | c=4 | c=6 |
|---|---|---|---|---|---|---|---|---|
| `step` | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYYnn | nYYnn |
| `gk` | nYnnn | nYnnn | nYnnn | nYnnn | YYnnn | nYnnn | nYnnn | nYnnn |
| `din` | nYnnn | nYnnn | nYnnn | nYnnn | **YYnnn** | nYnnn | nYnnn | nYnnn |
| `mu` | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn |
| `erf` | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn |
| `atan` | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn |
| `css01` | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn |
| `ss231` | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYYnn |
| `ss3` | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYYnn |
| `ss5` | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYYnn |
| `css12` | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYYnn | nYYnn | nYYnn |
| `cedge` | nYnnn | nYnnn | YYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn |
| `qp` | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn | nYnnn |
| `qd` | nYnnn | nYnnn | nYnnn | nYnnn | YYnnn | nYnnn | nYnnn | nYnnn |

Classes II and III are in `tables.md` (identical layout): class II's `P3` reads `Y` in 85/112 (the `step` rows
at `c >= 3` fail G8b(ii)), its `G8c` is vacuous and its `P2a`/`P2b` are the shape's own Pal-4 screen; class
III's `P2b` is `n` in **every** cell (the soft cap drags `ell` below `L*`: at `c = 6`, `r_e = 7.78` pc gives
`ell = 16.7` pc, not 25).

**The numeric rows where P1 holds** (every one; `pal4_sw` = the switch member's G6 word, `pal4_shape` = the
shape alone):

| class | shape | c | foot | chi2 | S4 | EXT | pal4_sw | pal4_shape | r99_P4 pc | park | G8a b c | min F^ |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| I | `gk` | 2 | alt | 10.913 | 1.2181 | 1.1980 | 0 | 0.680 | 333.3 | 0.668 | 1 1 0 | +0.0000 |
| I | `din` | 2 | canonical | **7.398** | **1.1625** | **1.1647** | 0 | 0.660 | 1147.0 | 0.982 | 1 1 0 | +0.0000 |
| I | `din` | 2 | alt | **8.610** | **1.2194** | **1.2009** | 0 | 0.695 | 1100.7 | 1.107 | 1 1 0 | +0.0000 |
| I | `erf` | 2 | canonical | 8.957 | 1.1737 | 1.1745 | 0 | 0.680 | 593.3 | 0.776 | 1 1 0 | -0.0073 |
| I | `atan` | 0.75 | canonical | 11.464 | 1.1681 | 1.1734 | 0 | 0.833 | 2762.5 | 3.150 | 1 1 0 | +0.0010 |
| I | `atan` | 1 | canonical | 7.670 | 1.1650 | 1.1695 | 0 | 0.781 | 3685.9 | 2.635 | 1 1 0 | +0.0010 |
| I | `cedge` | 0.5 | canonical | 12.133 | 1.1681 | 1.1739 | 0 | 0.836 | 2878.7 | 3.190 | 1 1 0 | -0.0059 |
| I | `cedge` | 0.75 | canonical | 7.004 | 1.1681 | 1.1714 | 0 | 0.764 | 4287.0 | 2.378 | 1 1 0 | -0.0059 |
| I | `cedge` | 1 | canonical | 5.347 | 1.1619 | 1.1647 | 0 | 0.698 | 5720.1 | 1.794 | 1 1 0 | -0.0059 |
| I | `cedge` | 1 | alt | 9.165 | 1.2150 | 1.2011 | 0 | 0.718 | 5489.3 | 1.999 | 1 1 0 | -0.0059 |
| I | `qd` | 2 | canonical | 7.466 | 1.1644 | 1.1673 | 0 | 0.662 | 569.4 | 0.982 | 1 1 0 | +0.0000 |
| I | `qd` | 2 | alt | 8.783 | 1.2219 | 1.2033 | 0 | 0.699 | 538.9 | 1.107 | 1 1 0 | +0.0000 |

Twelve P1 cells (8 canonical, 4 alt) — all soft profiles, **all with `pal4_shape ≥ 0.66` and G8c `0`.**

**The numeric rows where P2b holds** (`P2a` is `Y` in all of them):

| class | shape | c | foot | chi2 | S4 | EXT | pal4_shape | r99_P4 pc | r99_P4 min pc | park | G8c |
|---|---|---|---|---|---|---|---|---|---|---|---|
| I | `step` | 3 | canonical | 22.649 | 1.1000 | 1.1061 | 0 | 172.4 | 23.53 | 0.00124 | 0 |
| I | `step` | 4 | canonical | 24.299 | 1.0381 | 1.0506 | 0 | 230.0 | 31.19 | 0.00018 | 0 |
| I | `step` | 4 | alt | 24.013 | 1.0794 | 1.0503 | 0 | 220.7 | 30.50 | 0.00022 | 0 |
| I | `step` | 6 | canonical | 26.735 | 1.0056 | 1.0100 | 0 | 347.3 | 47.22 | 9.9e-06 | 0 |
| I | `step` | 6 | alt | 26.543 | 1.0319 | 1.0150 | 0 | 328.7 | 45.49 | 1.3e-05 | 0 |
| I | `ss231`/`ss3`/`ss5` (c=6), `css12` (c=3,4,6) | 3-6 | both | 22.6-27.5 | 0.996-1.100 | 1.00-1.12 | 0-1.1e-4 | 315-895 | — | ~0 | 0 |

Seventeen P2b cells (9 can, 8 alt) — all sharp profiles, **all with chi2 `22.6-27.5` and S4 `0.996-1.100`
(outside the band)**. Under the record's own components all 17 of the class II ones read `P3r` pass (G8a and
the vacuous single-branch G8c); under the frozen `P3` they fail G8b(ii) (D2). Either way `P1` fails on the
bins chi2, and the hard-cap cells (`step`, class III) fail it too.

**Class III, hard cap beside** (`g8shape_bands.out`): with `ell = min(c r_e, L*)` the only cells that satisfy
`P2b ∧ G8c` in the whole family are **`step` at `c = 3, 4, 6` canonical and `c = 4, 6` alt** — 3/112 and 2/112.
Their P1 rows are the `step` rows above: chi2 `22.6-26.7`, S4 `1.006-1.100`. That is the closest the family
comes to a pass, and it fails on the graded fit.

**Shapes' geometry** (`g8shape_bands.out`, the quantity the two clauses pull on):

| shape | `x_002` (h = 0.02) | `x_hi` (h = 1) | h(0.867) |
|---|---|---|---|
| `step` | 1.0000 | 1.0000 | 0.0000 |
| `gk` | 0.2010 | inf | 0.3134 |
| `din` | 0.1429 | inf | 0.4292 |
| `mu` | 0.0204 | inf | 0.4644 |
| `erf` | 0.2341 | inf | 0.4202 |
| `atan` | 0.0314 | inf | 0.4548 |
| `css01` | 0.0840 | 1.0000 | 0.9518 |
| `ss231` | 0.6947 | 1.0000 | 0.6503 |
| `ss3` | 0.5840 | 1.5000 | 0.3055 |
| `ss5` | 0.6353 | 1.5000 | 0.2625 |
| `css12` | 1.0840 | 2.0000 | 0.0000 |
| `cedge` | 0.2556 | inf | 0.3156 |
| `qp` | 0.2000 | inf | 0.3760 |
| `qd` | 0.1429 | inf | 0.4292 |

---

## 5 · The scoped no-go, proved

### 5.1 O1 — the record's switch clause and an in-band S4 are incompatible (shape-independent)

**Statement.** Let `S_hi = h(r/(c r_e(M)))` with `h` monotone non-decreasing, `h -> 0` as `x -> 0`, and let the
lo branch be form B's `step(25 pc)`. Then for **every** shape in the family and **every** `c`, the record's own
switch clause (`mut1_core.switch_ok`: `S_hi >= S_lo` at every point of `r ∈ [1e-3 AU, 1e3 pc]` for every
`M ∈ {1, 1.5, 3e4, 1e7, 1e9, 1e11} M_sun`) fails. **PROVED (scope: classes I and III, lo = form B's screen).**

*Proof.* At `M = 1e11 M_sun` the keyed length is `ell = c r_M(1e11) = c × 12204.4` pc (can) / `c × 11101.7`
(alt), because `r_e` with `g_ext = a0` is exactly `r_M` (FXG2's K3 identity, reproduced here to `4.44e-16`).
Take `r = 100` pc, which is a point of the clause's grid and is `> 25` pc, so `S_lo = 1`. Then
`x = 100/(c × 12204.4) = 8.19e-3/c`, and the run prints
`S_hi(25 pc, 100 pc, 1000 pc) = 0 / 3.36e-5 / 3.35e-3` for `gk` at `c = 1` (`0 / 0 / 0` for `step`,
`4.2e-6 / 6.7e-5 / 6.7e-3` for `din`, `2.0e-3 / 8.1e-3 / 7.6e-2` for `mu` — the largest of the family at
`x = 8.19e-3`), so `S_hi < S_lo - 1e-12` and the clause fails. The only escape is `h(x) = 1` for `x >= x_on`
with `x_on = 25/12204.4 = 2.0484e-3`, and such a shape is fully on across the **entire** WB band
(`x = r/r_e` up to `30 kAU/6.84313 kAU = 4.38`), i.e. the member **is the bare law** there: `S4 = 1.147`
canonical / `1.207` alt with bins chi2 `48.8` / `84.5` (FXG2 section 1, KMS1) — `P1` fails on canonical's S4
and on both footings' chi2. ∎

**Consequence, quantified by the table:** class I's `P3` is `0` in all 224 rows; class III's `P3` is `11/112`
per footing, and every one of those 11 is a `x_hi = 1` shape at a `c` where `P1` fails. `P1 ∧ P3` over
classes I and III: **0**.

### 5.2 O2 — the shape's own Pal-4 screen and an in-band S4 are incompatible (geometry)

**Statement.** `P2b` requires, at the binding cell `(M = 3e4 M_sun, g_ext = max GE["P4"])`, that
`S(21.68 pc) <= 0.02`, i.e. `21.68 <= x_002 × ell`, while `P1` requires the member's graded S4 in band.
**PROVED for the family** as the empty intersection of the two `c`-windows, with the numbers below.

*The numbers.* At the binding cell `r_e = 7.78` pc (can) / `7.57` pc (alt), so `P2b` needs
`x_002 >= 21.68/(c × 7.78) = 2.785/c` (can) / `3.018/c` (alt); on D10's narrower band (`r_e = 18.22-24.46` pc)
it needs `1.190/c` / `1.290/c`. The in-band shapes have `x_002 = 0.143` (`din`, `qd`), `0.201` (`gk`),
`0.234` (`erf`), `0.031` (`atan`), `0.256` (`cedge`) — so even at `c = 6` the requirement is `0.464`, a factor
`1.8-15` above what they offer, and at `c = 2` (where `din` is in band) it is `1.39`, a factor **9.7** above.
Pushing `c` up to meet it drives S4 below the floor first: `din` reads `1.1231`/`1.1719` at `c = 3`,
`1.0931`/`1.1350` at `c = 4`, `1.0537`/`1.0862` at `c = 6` (alt at `c = 3` is still in band, canonical is not).
Conversely the shapes that do satisfy `P2b` (`step` at `c >= 3`, the compact ones at `c = 6`) read chi2
`22.6-27.5` against the `14.067` line and S4 `0.996-1.100`. **`P1 ∧ P2b = 0` in all 672 members.**

*Why, in one sentence.* The graded fit wants a **soft** profile (the soft shapes' chi2 is `5.3-12.1`; the sharp
ones' is `19.2-44.1`), while the Pal-4 screen wants the shape to be **off at `0.867` of its own length**
(`floor/L* = 21.68/25 = 0.8672`), which only a sharp, late-onset profile delivers — and no shape in the family
is both.

**The two halves, exactly.** (i) **In band**: `din` at `c = 2` — `P1` passes on both footings (`1.1625` /
`1.2194`), `pal4_shape = 0.660 / 0.695` so `P2b` fails, `G8c` fails, `P4` fails. (ii) **G6-reaching and
G8-healthy**: `step` at `c = 3-6` — `pal4_shape = 0`, `r99 = 172.4-347.3` pc, `G8a` and `G8c` pass (with the
hard cap at `L*`; or on the single branch, where `G8c` is vacuous), but `chi2 = 22.6-27.5` so `P1` fails,
`G8b(ii)` fails, `P4` fails, and on the single branch the dwarfs break (`G10a`/`G12`, section 5.4). The two
halves are **disjoint in the family**: `P1 ∧ P2b = 0` over 672 members, and the record's two demands — a soft
profile for the DR4 bins (`chi2 <= 14.067`: only the soft shapes deliver it, `5.3-12.1`) and a sharp, late
profile for the Pal-4 screen (`x_002 >= floor/ell`: only `step`/`css12`/`ss231` deliver it) — have no common
member. **That is the scoped no-go, and it is the exact answer to the frozen question.**

### 5.3 O3 — SFR1 closes the family (every shape, no exception)

Every profile in the family is a low-pass kernel: `min F^(q)` over `q ∈ [10, 1000]` is `-0.0908` (`step`),
`-0.0497` (`ss231`), `-0.0073` (`erf`), `-0.0059` (`cedge`), `-0.0033` (`ss5`), `-0.0026` (`ss3`, `css12`),
`+0.0000` (`gk`, `din`, `css01`, `qp`, `qd`), `+0.0010` (`atan`), `+0.0016` (`mu`), against the frozen `0.5`
line. The implied growth `1/F^(100)` is `64.5x` (`mu`) to `5.2e6x` (`cedge`). SFR1's theorem then applies
verbatim: with `rho~ < 0` in every external field, the rate `sqrt(|rho~|/w)/F^(k)` is unbounded for every
low-pass lift, and SFA1's is the only lift on record. **`P4 = 0` in all 672 members**, and the cited `sfa1`
row is the same verdict by SFR1's own word.

### 5.4 O4 — the single-branch route breaks the record's dwarfs (outside the four tests)

Class II removes the switch, so G8c is NOT APPLICABLE and `P3` reads `85/112` — but the r_e key is monotone in
`M`, and at the SPARC/dwarf masses it swallows them: the shape's own length at the record's `GE["SP"]` list is
`4.43e4` pc to `inf` (median `2.83e5` pc over the finite ones; `83/224` infinite) against `LMAX = 272.6` pc, in **all 224 rows** — `G10a`/`G12` break.
This is FXG2's D1 health rule in its dwarf form: a `sqrt(M)` hi-branch length cannot be both the binary's
0.033 pc and the dwarf's 270 pc.

### 5.5 The exact missing ingredients, named

1. **A lift whose charge is not low-pass filtered.** SFR1's own MUTATE shows that dropping the filter from the
   kinetic form turns UNSTABLE into HEALTHY (bounded, 1.0 Myr). Every shape in the family dies on `P4`; no
   shape can fix that, because the defect is in the lift, not the profile. **This is the first missing object.**
2. **A length that is not `r_e` at the Pal-4 end.** `P2b ∧ G8c` needs the transition confined to
   `[floor/L*, 1] = [0.867, 1]` of the shape's own length — a **13.3 %** window fixed by the record's two
   numbers — while `P1` needs a soft profile whose `x_002` is `0.03-0.26`. No single `c` and no single shape
   satisfies both; the `r_e` ratio across the binding environments is `234.6` (can) / `228.2` (alt), which is
   what it is, and the shape multiplies it only once. **A second, independent length is the second missing
   object** — exactly the object JCL1 section 9 and TWO_LENGTH named.

---

## 6 · The witnesses

| id | witness | the numbers | source |
|---|---|---|---|
| W1 | the in-band member `din` at `c = 2` (class I) | can S4 `1.1625`, EXT `1.1647`, chi2 `7.398`, park `0.982`, S4 band-distance `0.890`; alt S4 `1.2194`, EXT `1.2009`, chi2 `8.610`, park `1.107`, band-distance `0.581` | `g8shape.out`; `g8shape_witness.out` W1 |
| W1b | its population scatter (the edge) | four PQ fits can `1.1850 / 1.1350 / 1.1800 / 1.1500`, mean `1.1625`, sd `0.0240`; alt `1.2050 / 1.2275 / 1.2250 / 1.2200`, mean `1.2194`, sd `0.0101`; sixteen EXT draws mean `1.1647` (sd `0.0180`) / `1.2009` (sd `0.0186`) | `g8shape_witness.out` W1 |
| W2 | the near miss on canonical | `gk` at `c = 2`: S4 `1.1600` — `0.0014` under the floor — chi2 `10.479`, park `0.588` | `g8shape.out` |
| W3 | the sharp side of O2 | `step` at `c = 3` can: pal4_shape `0`, r99 `172.4` pc (min `23.5`), park `0.00124`, but chi2 `22.649`, S4 `1.1000`; at `c = 6`: chi2 `26.735`, S4 `1.0056` | `g8shape.out` |
| W4 | O1's binding point | `M = 1e11 M_sun`: `r_M = 12204.4` pc (can) / `11101.7` (alt); `S_hi(100 pc) = 0 .. 8.1e-3` vs `S_lo = 1`; `x_on = 2.0484e-3`; `M_c = 4.196e5` / `5.071e5 M_sun` | `g8shape_witness.out` W2, W3 |
| W5 | the lengths | `r_e(WB) = 6.84313` kAU = `0.033176` pc; `r_e(Pal 4, 3e4) = 7.78-57.22` pc (record `GE`) / `18.22-24.46` pc (D10); ratio `234.6` / `228.2` | `g8shape_witness.out` W3; `g8shape_bands.out` |
| W6 | the SFA1 Gaussian at `ell := r_e` (cited) | `6.84313` kAU inside canonical's `[6.494, 6.978]`; alt's window starts at `6.978`, and at the nearest grid length `6.854` alt reads `1.2287` against the `1.2267` top — `0.0020` out; G6 not reached (`0.0332` pc vs the `21.68` pc floor); SFR1 UNSTABLE; `ell` FITTED and post hoc | SFA1_A1_RESULT; SFR1 RESULT |
| W7 | class II's dwarfs | shape length `4.43e4` pc to `inf` (median `2.83e5`, `83/224` infinite) vs `LMAX = 272.6` pc, 224/224 rows break | `g8shape.out` |

---

## 7 · Checks, twins, controls, files

- **Checks:** 12 named checks in the main run, `checks failed: none`; controls C1 (FXG2's six RE rows),
  C2 (form B), C3 (MUT1), C4a/C4b (`r_e` arithmetic and FXG2's K3 identity `4.44e-16` over 716,117 pairs),
  C4c (both Pal-4 bands), C5 (SFA1's cited tokens). Peak RSS **3.45 GB**, wall **1370 s**.
- **Twins:** `T1_drop_re`, `T2_invert`, `T3_drop_g8`, `T4_fit_width` — each exits **1** (caught on content);
  `g8shape_twins.out` prints each twin's own numbers and the reason it is caught: T1's fixed-length member
  reads pal4 `1.0` and r99 `0.0336` pc against the `21.68` floor (653x short), T2's inverted switch fails
  `switch_ok` on both footings, T3's stripped row is rejected by the checklist, T4's `0.05832` pc needs
  `c = 1.7579`, which is not on the frozen grid.
- **Controls:** C1-C5 each exit **0**; `g8shape_twins.out` carries their output (C1's six rows agree with FXG2
  to `<= 2.4e-3` relative, C2's `0.9925/1.0131`, C3's `1.1719/1.1739/10.111/0.4248`, C4's `6.84313` /
  `7.07401` kAU and K3 `4.44e-16`, C5's cited tokens).
- **Files:** `FROZEN_CRITERIA.md`, `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`; `g8shape_common.py`,
  `g8shape.py`, `g8shape_report.py`, `g8shape_bands.py`, `g8shape_witness.py`, `g8shape_twins.py`,
  `g8shape_det.py`;
  `g8shape.out`, `g8shape_bands.out`, `g8shape_witness.out`, `g8shape_twins.out`, `g8shape_det.out`, `tables.md`;
  `QW5_G8_SHAPE_results.json` (672 rows × 24 fields), `g8shape_bands.json`; `twins/T1-T4`,
  `twins/controls/C1-C5`; `_scratch/` untracked and not committed.

Rerun from this folder:

```
OMP_NUM_THREADS=1 python3 -B g8shape.py          > g8shape.out
OMP_NUM_THREADS=1 python3 -B g8shape_bands.py    > g8shape_bands.out
OMP_NUM_THREADS=1 python3 -B g8shape_witness.py  > g8shape_witness.out
python3 -B g8shape_report.py                     # writes tables.md from the JSON
OMP_NUM_THREADS=1 python3 -B g8shape_twins.py    > g8shape_twins.out
OMP_NUM_THREADS=1 python3 -B g8shape_det.py      > g8shape_det.out
```

Determinism: every pooled fit uses the record's own seeded rng `[20261208, 0|1, k, tag]`; the shapes and the
`c` grid are frozen. `g8shape_det.py` recomputes the four decisive members (`din` c=2 both footings, `gk` c=2
canonical, `step` c=3 canonical) in a **fresh process** and compares eight fields each with the committed
JSON: `4/4` members reproduce **bit-identically** (`max |dev| = 0.000e+00`, `g8shape_det.out`). One process at a time;
`OMP_NUM_THREADS=1` throughout.

---

## 8 · What the record already established (read-only, not re-derived)

- **FXG2**: the twelve zero-new-constant field-switch members read S4 **above** the band and **break G8**; their
  G6 PASS is the 25 pc lo branch. This lane reproduces all six RE rows exactly at `c = 1` and extends the
  family; the extension finds the in-band member and confirms the G8 break for every shape.
- **TWO_LENGTH**: `r_e` is the only family whose two lengths both reach the required neighbourhoods; every
  *graded* shape overshoots S4; the only in-band shape on record is SFA1's Gaussian and it is SFR1-unstable.
  This lane's finding is that the overshoot is a `c = 1` artefact of the graded set, not a property of `r_e`.
- **G2_PATH**: the band is `0.020` wide (canonical); class `C_M` misses it by `0.0144`; retirement is live but
  not triggered. Nothing here moves G2's word.
- **SFR1**: the Gaussian filter's lift is UNSTABLE in every external field; the unfiltered theory is bounded.
- **MUT1**: the only G2 passer on record carries a **fitted** hi length (`0.05832` pc), breaks G8, and is
  0/100 robust under +/-10%. Control C3 reproduces it; it is never a pass.

---

## 9 · Remaining open steps, named

1. **The stable lift.** A relativistic lift of a multiplicative `r_e`-keyed screen whose charge is not
   low-pass filtered — the first missing object (section 5.5). Without it no shape can be certified, whatever
   its profile.
2. **The second length.** A length that is `r_e` at the binary and **not** `r_e` at Pal 4, with the transition
   confined to `[0.867, 1]` of the shape's own length — or, equivalently, an independently derived long length
   (`L* = 25` pc stays FITTED).
3. **The graded fit of a sharp screen.** `step`'s chi2 is `19.2-44.1` (the `P2b` rows are `22.6-27.5`); a profile with `x_002 >= 0.867` and
   `x_hi <= 1` that also fits the DR4 bins to `<= 14.067` is not in this family and is not on record.
4. **The `c = 2` in-band member's population scatter.** `din` c=2's canonical pass rests on the four-population
   mean (`1.1625`) with population sd `0.0240`; whether the record's pooling convention should be read as a
   mean-of-four or a population-by-population test is an owner question, not a lane one.
5. **The SFA1 Gaussian's alt window.** `ell := r_e = 6.84313` kAU sits `0.0020` in S4 outside alt's window;
   no committed `g_ext` puts `r_e` inside both windows (they touch only at `6.978`).
6. **G2's retirement** (D15, live not triggered) is untouched by this lane; so is G2's word and every other
   gate word.

---

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
