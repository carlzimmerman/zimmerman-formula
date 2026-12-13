# QW5_G8_SHAPE · FROZEN CRITERIA

Lane QW5_G8_SHAPE, qwen_4_push wave 2026-12-12. Committed ALONE, before any script, number, capture,
results JSON, twin or build output exists in this folder. Branch `main`; pathspec commits only; every other
lane and every record file is read-only; no network. **Information only: adopts nothing, changes no gate word.**
kappa = 1/2; the share 5.41 and L* are FITTED; Rule 6 adopted, not derived. Footings never pooled:
canonical `a0 = 9.3603e-11 m/s^2`, alt `a0 = 1.1312e-10 m/s^2`.

---

## 1 · The frozen question

**Q.** Does there exist, in the family enumerated in section 3, a switch **shape** built from the record's own
structures, keyed to the record's own external-field (EFE) radius `r_e = sqrt(G M / g_ext)`, with its width
fixed by `r_e` and **no fitted length**, that on **each footing separately**:

- **P1** lands the record's own graded pooled wide-binary estimator `S4` **and** `EXT` inside the frozen G2 band
  with the frozen bins line met (G2's registered reading R);
- **P2** reaches the G6 floor `21.68` pc (canonical) / `22.85` pc (alt) with **its own** long length, and
  screens Pal 4 (G6's graded word);
- **P3** is **G8-healthy** in the record's own sense (G8a/b/c, section 4.3);
- **P4** is **SFR1-stable** in the record's own sense (section 4.4)?

**Frozen outcomes (exactly one of the three).**

| word | when |
|---|---|
| **SHAPE FOUND** | some named shape in the family passes P1-P4 on **both** footings; the name, the shape constant `c`, the witness values and the residual margins are printed |
| **NO-GO (scoped)** | no member of the enumerated family passes P1-P4 on both footings, **and** the reason is proved for the scope actually established (a shape-independent incompatibility, not just a failed scan) |
| **OPEN (exact missing ingredient)** | no member passes, and the obstruction is located in an object the family does not contain, named exactly |

Beside the word, the lane reports the **pass table** (every shape × every shape constant × both footings ×
P1/P2/P3/P4 with numbers), whether or not anything passes.

**Lane words for individual claims** (the brief's set): PROVED (scope) / PROVED MODULO `<named step>` /
OPEN (step) / REFUTED / NOT EVALUATED / STATEMENT FALSE. Closure is claimed only for the scope actually
established. A negative result is a deliverable.

---

## 2 · What the record fixes and what the shape supplies (the accounting rule)

The rule of this lane: **no framework parameter is fitted.** The record fixes the length; the shape supplies
only the dimensionless profile. Nothing in the family carries a length in pc, a mass, an acceleration or a
density. A shape constant `c` (section 3.3) is **shape data**, printed with every column, never called derived.

| quantity | value | status | source |
|---|---|---|---|
| `G`, `M_sun`, `AU`, `PC`, `c` | 6.6743e-11; 1.98892e30; 1.495978707e11; 3.0856775814913673e16; 2.99792458e8 | **record constant** | TWR1 `twr1.py:38`; SFA1 `sfa1.py:63` |
| `a0` canonical / alt | 9.3603e-11 / 1.1312e-10 m s^-2 | **record, per footing, never pooled** | FREEZE.md; ARA3/TWR1 |
| G2 band on the pooled estimator | 1.1614-1.1814 / 1.1917-1.2267 | **record threshold** | FREEZE.md row G2 |
| bins chi2 line | 14.067 | **record threshold** | MUT1/FXG2 reading R |
| G6 word line | Pal 4 max S <= 0.02 | **record threshold** | MUT1/FXG2 `pal4` |
| G6 / D10 floor on L* | 21.68 / 22.85 pc | **record threshold** | FREEZE.md row G6; D10 README |
| `L*` (form B's screen) | 25 pc | **FITTED, record's own, not a new fit** | FREEZE.md row G6; MUT1 `STEP25` |
| switch threshold `g*` | `= a0` | **record's own convention** | FXG2 section 3 |
| `g_ext`(WB) | 1.9e-10 (primary), 1.778e-10 (G1, beside) | **record, measured** | ALT1/CQ1; GATE_PATHS G1 |
| `g_ext`(Pal 4) | `x_e a0`, `x_e` D10's band | **record, measured** | D10; mut1_core `GE` |
| WB mass band | 0.5-2.5 M_sun, char 1.5 | **record class** | ALT1/CW1 |
| Pal 4 mass band | 1.1028e4-4.154e4 M_sun, char 2.94e4 | **record class** | ALT1/CFG332 |
| `r_e` | `sqrt(G M / g_ext)` | **record's own EFE radius** | FXG2 C2 RE key; TWO_LENGTH C4 |
| DR4 seven bins + the four/16 pooled populations | as committed | **record data, read-only** | ARA6; TWR1 `draw`; CW1 |
| `LMAX` | 272.6 pc | **record bound** | mut1_core `LMAX` |
| SFR1 negative-charge measure `rho~` and the 1.0 Myr unfiltered rate | as committed | **record result, cited** | SFR1 RESULT B2, D4 |
| **the shape profile `h`** and its constants (1, 1/2, 3/2, 2, 2/pi, e^-1) | section 3.1 | **supplied by the shape choice** | this lane |
| **the scale constant `c`** (`h(x/c)`, frozen grid + frozen bisection) | section 3.3 | **supplied by the shape choice; printed per column** | this lane |

`r_e` values are the record's: `6.84313` kAU at the WB (1.5 M_sun, `g_ext = 1.9e-10`) and `7.07401` kAU for
`1.778e-10`; `11.05-28.78` pc at Pal 4 canonical (`10.74-27.48` alt). **Nothing in this lane re-fits them.**
Arithmetic the lane performs on record constants (recomputed and printed by the run, never assumed):
`r_e(1e11 M_sun, g_ext = a0) = r_M(1e11) = 12.2 kpc` (K3 identity: RE with `g_ext := a0` is exactly `r_M`,
FXG2 K3); the mass above which `r_M > L*`: `M_c = L*^2 a0/(G M_sun) = 4.20e5 M_sun`; and the dimensionless
`x_on = L*/r_M(1e11) = 2.05e-3`.

---

## 3 · The enumerated family (frozen before any run)

### 3.1 The shapes

Every shape is a monotone non-decreasing map `h: (0,inf) -> [0,1]` of `x = r / ell`, with `h -> 0` as `x -> 0`
(screened) and `h -> 1` as `x -> inf` (law), and with **every constant O(1) and fixed by the form itself**.
The scale `ell` is fixed by the record (section 3.3). No shape has a free parameter of its own.

**A. Smooth monotone switches (6).**

| id | `h(x)` | note |
|---|---|---|
| `step` | `Theta(x >= 1)` | the record's own screen shape; FXG2's `N-RE-step` |
| `gk` | `1 - exp(-x^2/2)` | FXG2's `N-RE-gk`; Gaussian-keyed |
| `din` | `x^2/(1+x^2)` | FXG2's `N-RE-din`; `= (1/2)(1+tanh ln x)` |
| `mu` | `x/(1+x)` | **the record's own interpolating function** `mu = x/(1+x)` (F = "simple") |
| `erf` | `(1/2)(1+erf(ln x))` | Gaussian-smoothed step in log radius, unit log width |
| `atan` | `(2/pi) arctan x` | slow monotone |

**B. Compact-support shapes (6)** — `0` below `x_lo`, a polynomial bridge, exactly `1` at and above `x_hi`;
the support `x_hi - x_lo` is O(1) (width fixed by `ell`).

| id | `h(x)` | `x_lo, x_hi` |
|---|---|---|
| `css01` | `3t^2-2t^3`, `t = x`, `0<=x<=1`; `1` above | 0, 1 |
| `ss231` | `3t^2-2t^3`, `t = 3x-2`, `2/3<=x<=1`; `1` above | 2/3, 1 |
| `ss3` | `3t^2-2t^3`, `t = x-1/2`, `1/2<=x<=3/2`; `1` above (C^1) | 1/2, 3/2 |
| `ss5` | `6u^5-15u^4+10u^3`, `u = x-1/2` on `[1/2,3/2]`; `1` above (C^2) | 1/2, 3/2 |
| `css12` | `3t^2-2t^3`, `t = x-1`, `1<=x<=2`; `1` above (C^1) | 1, 2 |
| `cedge` | `exp(-1/x)` | 0, inf (C^inf, flat at 0; MUT1's `cedge`, m = 1) |

**C. Two-piece shapes with continuous derivatives (2).** One piece below `x = 1`, another above, joined with
equal value **and equal first derivative** at `x = 1`; the pieces are the record's own structures.

| id | `h(x)` | join |
|---|---|---|
| `qp` | `x^2/2` (`x<=1`); `1 - (1/2) exp(-2(x-1))` (`x>=1`) | value 1/2, slope 1 both sides |
| `qd` | `x^2/(1+x^2)` (`x<=1`); `1 - (1/2) exp(-(x-1))` (`x>=1`) | value 1/2, slope 1/2 both sides |

**D. The record's own filter (1, cited not rerun).** `sfa1`: SFA1's Gaussian member
`Phi = phi_N + K Phi_ph[K phi_N]`, `K^ = exp(-k^2 ell^2/2)`, one `ell`; the family member takes
`ell := r_e`. Its graded numbers are the record's own (SFA1 A1) and are quoted, never recomputed here;
SFA1's own frozen word is NOT EVALUABLE on its memory control.

### 3.2 The three member classes (frozen)

| class | `ell` | hi branch | lo branch | what it tests |
|---|---|---|---|---|
| **I** | `c r_e` | `h(r/ell)` | form B's `step(25 pc)` | the record's own switch construction (FXG2's); the two-branch member |
| **II** | `c r_e` | `h(r/ell)` | none (single branch) | a single-mechanism member: one shape, no second screen |
| **III** | `ell = c r_e L*/(c r_e + L*)` | `h(r/ell)` | form B's `step(25 pc)` | the two-piece length: `c r_e` at the binary, `L*` at the cluster, C^inf in `M`; lo = hi in the large-`M` limit |

Class III's `ell` is a soft minimum of `c r_e` and `L*`: `ell -> c r_e` when `c r_e << L*` (the binary) and
`ell -> L*` when `c r_e >> L*` (high mass, the dwarfs, the clusters). The hard-minimum variant
`ell = min(c r_e, L*)` is printed beside it. `L*` is the record's own FITTED screen, not a new constant.

### 3.3 The frozen scale grid

`c in {1/2, 3/4, 1, 3/2, 2, 3, 4, 6}` — **eight values, frozen**. TIER 1 is `c = 1` exactly (the shape's own
form at `r_e`, no shape-supplied number at all). TIER 2 is the other seven values (a shape-supplied O(1)
constant, printed in every column). **Frozen refinement:** between any two adjacent grid values whose `S4`
values straddle the band interval on the same footing, the run bisects `c` **three** times (deterministic,
same member, same footing) and reports the crossing. No value outside the grid and its stated bisection is
ever quoted as a pass.

---

## 4 · The four tests (frozen definitions, thresholds and lines)

All four are evaluated **per footing**, never pooled. The engine is the record's own committed code, imported
read-only: `mut1_core.py` (the registered reading R: `g2_grade`, `pair_S`, `harness("bins")`, `harness("arm")`,
`pal4`, `sun_grade`, `r99`, `bkey_kinetic_ok`, `switch_ok`, `health`) with FXG2's own three patches (the `ge`
stash in `S_member`, the `RE` key, the `din` shape) applied in-process only, as FXG2 applied them.

### 4.1 P1 — the graded S4 in band (G2's registered member pass)

`bins chi2 <= 14.067` **and** `S4 in band` **and** `EXT in band`, on the footing's own band. `S4` is the mean
over the record's four 30,000-pair PQ populations (`A.SAVED`), `EXT` the mean over TWR1's sixteen `EXT`
draws, each fitted with the record's own seeded rng `[20261208, 0|c, k, tag]`. A member whose `chi2` exceeds
3x the line still gets its pooled numbers computed and printed (FXG2's `beside()` rule) — the word is FAIL,
the number is never hidden. **Pass line: all three legs, per footing.**

### 4.2 P2 — the G6 floor reached by the shape's own length

Two clauses, both required:
- **P2a (G6's graded word):** `pal4(max over the record's Pal-4 g_ext band) <= 0.02`, over the record's own
  200-radius Pal-4 test set `[rlo, L95]`.
- **P2b (the single-mechanism clause):** the **shape alone** — class II's member, or class I/III's hi branch
  with the lo branch removed — satisfies `pal4 <= 0.02` **and** its own length
  `r99_P4 = max over the record's Pal-4 g_ext band of r99(h at ell; M = 3e4 M_sun) >=` the D10 floor
  (`21.68` canonical / `22.85` alt). This is the clause that forbids the fitted 25 pc lo branch from carrying
  the G6 word (TWO_LENGTH's "not a single-branch pass").

### 4.3 P3 — G8 health, the record's own G8a/b/c

| sub-row | what the record grades | this lane's computable form |
|---|---|---|
| **G8a** (H1, no ghost) | the kinetic form's inertia; the Q carrier's positivity | `bkey_kinetic_ok` for the shape: `S in [0,1]` and `2I + S Hess W_Q > 0` for every `S in [0,1]`, `y in [1e-6, 1e8]`, both footings |
| **G8b** (H2, no gradient instability) | the operator inequality on the tested domains; gradient instabilities only | (i) the screen is a **positive** response: `h'(x) >= 0` for every `x > 0` (a negative response is an anti-screen); (ii) the **screened law's force is strictly increasing**: `f(y) = (1 + h(sqrt y)(nu(y)-1)) y` has `diff f > 0` on `y in [1e-6, 1e8]` (mut1_core's `gf_wellposed` criterion, applied with the shape's own `S(y)` at `g_ext = a0`, the branch boundary) |
| **G8c** (H3, causality) | criterion B (one global time), the light-cone FAILS printed beside; **and** for a switch member the record's own switch clause | `switch_ok`: `S_hi >= S_lo` at **every** point of `r in [1e-3 AU, 1e3 pc]` for **every** `M in {1, 1.5, 3e4, 1e7, 1e9, 1e11} M_sun`, i.e. the hi branch never screens more than form B's own screen; plus ASG1's gradkey well-posedness at `g*` (increasing). For a **single-branch** member the switch clause is NOT APPLICABLE and is printed as such; the record's adopted one-global-time criterion then stands alone with the light-cone FAILS printed beside (a shape does not make a light cone) |

**Pass line: all three sub-rows.** The switch clause's tolerance is the record's own (`1e-12`).

### 4.4 P4 — SFR1 stability

SFR1's result is exact and is quoted, not re-derived: the filter lift's pencil is `omega^2 = rho~/(w F^2)`,
and wherever `rho~ < 0` (measured in every external field, `-3.22e-28` s^-2 canonical / `-2.35e-28` alt at
`4.3 ell`) the growth rate is `sqrt(|rho~|/w)/F^(k)`: **bounded without the filter, unbounded with it**
(`exp(k^2 ell^2/2)` for a Gaussian). Two readings are reported for every shape:

- **P4-K (kernel reading — the pass rule).** The shape is lifted as SFA1 lifts its Gaussian: the shell profile
  `h'(x)` is the convolution kernel, normalised so `F^(0) = 1`, i.e. `F^(q) = int_0^inf h'(x) j0(q x) dx`
  with `q = k ell`. **PASS iff `F^` does not decay: `min over q in [10, 1000] of F^(q) >= 0.5`.** The growth
  factor `1/F^(100)` and the implied growth time `1 Myr / F^(100)` are printed beside (SFR1's own scale).
- **P4-P (pointwise reading — beside).** If the shape is a pointwise multiplicative screen (no charge filter),
  no SFR1 lift exists on the record: the verdict is **NOT EVALUABLE**, and SFR1's own unfiltered row (bounded,
  1.0 Myr) is what stands. A NOT EVALUABLE is never a pass.

**The pass rule uses P4-K**, because SFR1 is the only lift on the record and a member must have one. Every
report row carries both.

---

## 5 · The pass rule, the tiers and the verdict

A **member** is `(class, shape, c, footing)`.

1. A member **passes** iff `P1 and P2a and P2b and P3 and P4-K` on that footing.
2. A shape **passes the lane** iff, for one `(class, c)`, it passes on **canonical and alt separately**
   (the two footings are never pooled; each must pass on its own band, its own floor, its own `a0`).
3. **TIER 1** = `c = 1`. A TIER-1 pass is **SHAPE FOUND** with **no shape-supplied number at all**.
4. **TIER 2** = `c != 1` from the frozen grid (or its frozen bisection). A TIER-2 pass is **SHAPE FOUND with a
   shape-supplied constant**, printed as such, with the sentence: *the record fixes `r_e`; the shape supplies
   `c`; no record parameter was fitted.*
5. If no member passes: **NO-GO (scoped)** if a shape-independent incompatibility is proved for the class in
   question, else **OPEN (exact missing ingredient)** with the missing object named.
6. **Beside always printed, never a pass:** G1 (`park`), G3 (worst planet), G10a/G12 (the dwarf/SPARC
   lengths against `LMAX`), the bare law's `S4`, form B's `S4`, MUT1's fitted-length control, and the SFA1
   Gaussian's cited rows.

---

## 6 · Twins (each must FAIL on content) and controls (each must PASS/compile)

**Twins — four, each a deliberate mutation that must be caught by the frozen checks; a twin that passes means
the criteria are wrong and that is written into DEPARTURES.md.**

| id | mutation | must be caught by |
|---|---|---|
| `T1_drop_re` | the `r_e` key replaced by the fixed length `6.84313` kAU (no `M`, no `g_ext` dependence) while the twin still claims a lane pass | the class-I/II member's own Pal-4 length (`P2b`): a fixed 0.0332 pc screen reaches neither the floor nor Pal 4; the twin's claimed pass is contradicted by its own printed `r99_P4` |
| `T2_invert` | the switch inverted (`S_hi <= S_lo`, screening where the field is stronger) while the twin prints G8-healthy | `switch_ok` / P3's G8c |
| `T3_drop_G8` | G8 and SFR1 rows dropped from the table while the twin declares a shape that passes S4 alone | the frozen checklist: a pass requires all of P1-P4; the checklist rejects a row with missing tests |
| `T4_fit_width` | the width given a fitted length in pc, tuned until `S4` lands in band, and declared "record-fixed" | the accounting rule: a length in pc is a fitted framework parameter; `n_fit > 0` rejects the "record-fixed" claim |

**Controls — five, each must pass (compile/pass).**

| id | control |
|---|---|
| `C1_fxg2_rows` | FXG2's twelve graded rows reproduce exactly (chi2, S4, EXT, pal4, park) |
| `C2_formB` | form B's `S4 = 0.9925` can / `1.0131` alt, tally 10/5/2 |
| `C3_mut1best` | MUT1's best member `S4 = 1.1719`, `EXT = 1.1739`, chi2 `10.111`, park `0.4248` — a CONTROL, its length FITTED |
| `C4_re_arith` | `r_e` arithmetic: `6.84313` kAU (1.5 M_sun, 1.9e-10); `7.07401` kAU (1.778e-10); `11.05-28.78` pc at Pal 4 canonical; FXG2's K3 identity (RE with `g_ext := a0` equals RM) |
| `C5_sfa1_cited` | SFA1 A1's rows cited exactly (1.1631 / 1.2250 at 6.978 kAU; the windows 6.494-6.978 / 6.978-7.365) |

Each twin is a standalone script that exits **1** when its mutation is caught (the required behaviour) and 0
otherwise; each control is a standalone script that exits **0** when the record number is reproduced.

---

## 7 · Failure rules and honest words

- **A `FAIL` reported honestly is a deliverable; an invented `PASS` is the one fatal error.** No number is
  quoted that a rerunnable script in this folder does not print.
- **No fabricated numbers.** Every number in REPORT.md comes from `g8shape.out` / `g8shape_twins.out` /
  `QW5_G8_SHAPE_results.json` or from the cited record file and line.
- **No absolute paths** in any committed output; the scripts resolve the repo relatively.
- **Footings never pooled**; no average across footings; no `a0` mixing.
- **Scope statements are exact.** A no-go is stated for the enumerated family and class only. A shape found is
  stated for the named shape, class and `c` only.
- If a script is interrupted, what ran is reported as what ran; nothing is reconstructed.
- `_scratch/` stays untracked and is never committed.
- **Termination line**, verbatim, on every committed file of this lane:
  `qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.`

---

## 8 · What the run must print (frozen output shape)

1. **Controls first** (C1-C5), then a hard stop if any control fails.
2. **The pass table**: one row per `(class, shape, c, footing)` with `chi2, S4, EXT, band-dist, park, worst
   planet, pal4_switch, pal4_shape, r99_P4, floor, G8a, G8b, G8c, P4-K min F^, P4-K growth factor, and the
   four words P1/P2/P3/P4`, plus the member word.
3. **The c-windows**: per shape, the set of `c` on which each single test passes (so the incompatibility, if
   any, is visible as disjoint windows).
4. **The witnesses**: `r_e` at every environment, `r_M(1e11)`, `M_c`, `x_on`, and the exact `S_hi`/`S_lo`
   comparison at the binding point of `switch_ok`.
5. **The outcome word** with its scope sentence.
6. Peak resident memory and wall time; `checks failed:` list or `none`.

---

## 9 · The known record obstructions this lane must respect (not re-derive)

- FXG2: the twelve zero-new-constant field-switch members all read `S4` **above** the band and all **break G8**
  (`switch_ok`: a `sqrt(M)` hi branch passes 25 pc above `~4e5 M_sun`). Their G6 PASS is the 25 pc lo branch.
- TWO_LENGTH: `r_e` is the only family whose two lengths both reach the required neighbourhoods; every graded
  shape overshoots `S4`; the only in-band shape on record is SFA1's Gaussian and it is SFR1-unstable.
- G2_PATH: the canonical band is `0.020` wide; class `C_M` misses it by `0.0144`; retirement is live but not
  triggered. Nothing here moves G2's word.
- SFR1: the Gaussian filter's lift is UNSTABLE in every external field; the unfiltered theory is bounded.
- MUT1: the only G2 passer on record carries a **fitted** hi-branch length (`0.05832` pc) and breaks G8;
  0/100 robust under +/-10%.
- The record's `L* = 25` pc is FITTED. A shape that reaches the G6 floor with `L*` in it is using a fitted
  record parameter, and this lane says so wherever it happens.

---

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
