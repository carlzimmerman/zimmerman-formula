# D10 (wave 1) — one supply rule for the three gas-rich dwarfs: FROZEN CRITERIA

Folder: `hy_41_flash_push/waves/w1_d10/`. Written **before** any out-of-sample row
(`part1b`, `part3`, `part1`, `part4`) is computed in this folder, and before the rule is
fixed. Everything below is a promise about what will be run; nothing below is a result.

**Information only; adopts nothing; moves no gate word; κ = ½, 5.41 and L\* FITTED;
footings canonical / alt graded apart and never pooled; cold dark energy is a gravitating
field component, never a particle.**

---

## 0. What is being tested

Door D10 (`hy_41_flash_push/OPEN_DOORS.md`, Priority 6) and Job 4 of
`deepseek_push/HANDOFF_2026_12_28_TO_CLOSURE/JOBS.md`: find **one supply rule with at most
two new numbers** that gives

| dwarf | supply wanted (cold mass per ordinary mass) | quoted range |
|---|---:|---:|
| NGC 3741 | 15.7 | 10 to 24 |
| DDO 154 | 6.3 | 4.3 to 9.2 |
| AGC 114905 | 0.4 | at most 1.6 |

and that, **graded once out of sample**, keeps EVP1's rows. The whole point is the
anti-self-deceit control of Job 4: *fix the rule on the three dwarfs first, then read it
once on the ultra-diffuse galaxies and the discs.*

## 1. Data — read only, never written

* `closure_2026_12_28/EVP1_every_part_at_once/evp1_lib.py`, imported read-only: `grade`,
  `part1`, `part1b`, `part3`, `part4`, `supply`, `pull`, `SSH`, `LB`, `NB`, `S_`, `AGC`,
  `D3`, `D4`, `AK`.
* The three dwarfs' catalogue numbers come from that library and nowhere else:
  * NGC 3741, DDO 154: SPARC row 1b, at the row's **last measured point** and at the star
    mass-to-light ratio 0.5 (`E.K5`): `M_b` = `S_["Mb"][i,K5]`, `s` = `SSH[i,K5]`,
    `R` = `S_["R"][i]`, `g_bar` = `GBK[i,K5]`.
  * AGC 114905: `E.AGC = {M: 1.42e9, s: 0.092, r: 10.0}`.
* The 45-dwarf row, the 143 UDG sample and the 153-disc sample are the record's own:
  `E.part1b`, `E.part3`, `E.part1`.

## 2. What is held fixed — the baseline rule set

The **only** thing a candidate rule changes is the supply function
`E.supply(M, s, P)`. Every other knob is frozen at EVP1's own saved set of 28 December,
`"with row 1b, without part 7"`, in `evp1_search_{canonical,alt}.json` — the plain set
that already meets every graded row except part 7 on both footings:

| knob | canonical | alt |
|---|---:|---:|
| s0 (free halo share) | 0.033691641852233736 | 0.022413174798926447 |
| k | 1.3272874717166148 | 1.9316787302727039 |
| p (puff) | 2.0035622312003367 | 6.226439191625193 |
| w (gas weight in the law) | 1.0 | 1.0 |
| q (flat share) | 0.5511956030526933 | 0.05521040764734811 |
| reads | 1 | 1 |
| X0, a, b | **replaced by the candidate rule** | **replaced by the candidate rule** |

This baseline is chosen for one reason: it is on the record, it was fixed on 28 December
without knowledge of this wave, and it meets `p1, p1b, p2, p3, p4, p5, p6, p8, p19`. So
every row this lane loses is lost to the new supply rule and to nothing else.

Known-answer check, run before anything else (`validate_harness.py`): this folder's call
must reproduce the record's own rows for that set. Recorded (NEW_RESULTS R1, canonical):
`p1=0.816, p2=0.176, p3=0.005, p4=0.979, p5=0.487, p6=0.469, p8=0.738, p19=0.214,
p7=9.6517, p1b=1.000`; alt `p7=8.8233`, `p8=0.912`. If the harness misses any of these the
grading does not run. (One known discrepancy is declared in advance: this folder gets
`p8=0.9367` canonical / `0.537` alt where R1 files `0.738 / 0.912`; both readings are
≤ 1, so the verdict on row 8 is unaffected. It is carried as a caveat, not repaired.)

## 3. The rule family — at most two new numbers

Every candidate rule has exactly the same two-number form:

```
X(M, s, r) = X0 * ( T(M, s, r) / T(NGC 3741) )^p        (no floor, no cap, no third number)
```

with **X0 and p** the only two numbers. `X0` is by construction the supply the rule gives
NGC 3741; `p` is the exponent. `T` is a trait built only from the three catalogue numbers
the record carries for **all four graded samples** — ordinary mass `M`, star share `s`,
radius `r` — because HBM5's 143 UDGs carry only `(M_b, M_s, R)` and AGC 114905 only
`(M, s, r)`. A trait that needs a measured rotation curve therefore cannot be fitted on all
three dwarfs (the record has no curve for AGC 114905) and cannot be graded on part 3; such
traits are **ineligible** by construction, not by choice (§3.3).

### 3.1 Family F1 — the named trait menu (each a two-number rule)

`g_b = G M/r²`, `a0` the footing's constant, `Σ = M/(π r²)`.

| # | trait T | note |
|---|---|---|
| 1 | `C = g_b/a0` | compactness, door08's menu |
| 2 | `Σ` | ordinary surface density, door08's menu |
| 3 | `t_dyn = r^{3/2}/√(G M)` | dynamical time, door08's menu (up to a constant) |
| 4 | `M` | ordinary mass (EVP1's `a`-variable, but outside its box: see §3.4) |
| 5 | `s` | star share (EVP1's `b`-variable) |
| 6 | `1 − s` | gas share |
| 7 | `M/r` | mass per unit radius |
| 8 | `Σ_g = (1−s)M/(π r²)` | gas surface density |
| 9 | `Σ_s = sM/(π r²)` | star surface density |
| 10 | `M_g = (1−s)M` | gas mass |
| 11 | `M_s = sM` | star mass |
| 12 | `C/s` | compactness per star share |
| 13 | `C(1−s)` | compactness times gas share |
| 14 | `r` | radius alone |
| 15 | `r/√M` | (dynamical time without the 3/2) |

Shapes that are identically ordered (a trait and its positive power or its reciprocal) are
kept in the menu on purpose: they are the same rule with p rescaled, and they are counted
as one candidate family, not as independent evidence.

### 3.2 Family F2 — the declared shape grid (completeness of "any power law in the three catalogue numbers")

`T = M^α s^β r^γ` for every integer `(α, β, γ) ∈ {−2,−1,0,1,2}³` that is not the trivial
all-zero shape, i.e. 124 declared shapes, each graded as the same two-number rule. The
exponents are **declared here, before any fit, and are not searched or fitted**: they are
part of the shape, so the rule still carries two new numbers. F2 exists to test the general
claim "no power law in the record's own catalogue numbers can do it", not to propose 124
theories; a survivor of F2 is reported as a survivor, with the family size stated.

### 3.3 Declared ineligible (and why)

* **Any trait built from the measured speed** — `V_last`, `V_last/V_max`, the outer slope
  `d ln V/d ln R`, `V_flat`, the Tully–Fisher residual. Reasons, both structural:
  1. the datum of row 1b *is* the measured speed at the last point, and AGC 114905's speed
     in part 4 is its own measured offset (`E.D4`), so a supply that is a steep function of
     the measured speed predicts the measurement from itself — R6's `V_last` entry
     (`p ≈ +6.0`) is a tautology, not a trait;
  2. the record carries no rotation curve for AGC 114905 (only `M, s, r`) and none for the
     143 UDGs, so such a trait cannot be fitted on the three dwarfs nor graded on part 3.
* **Traits that need data not in the record** (HI radius, optical scale length, tidal
  index, environment): not available for all four samples, and importing numbers from
  outside the record is not done in this folder.
* **Two-number step functions.** Declared dead before running: with only two values
  available, three targets that must sit in three disjoint ranges (`[10,24]`, `[4.3,9.2]`,
  `[0,1.6]`) cannot all be met by any step in any monotone trait, because the middle
  dwarf's range is disjoint from both the top and the bottom range. Step rules are
  therefore not in F1∪F2.

### 3.4 What "two new numbers" excludes

The rule may not also carry a floor (5.41), a ceiling, a break, or a fitted exponent on a
second trait. EVP1's `a` and `b` are dropped, not tuned: the candidate's `X0, p` replace
them. Note that EVP1's frozen search box is `a ∈ [−0.6, 0.6]`, `b ∈ [0, 2]`, `X0 ∈ [2,300]`;
any candidate whose effective exponent falls outside that box is a rule *outside* the
search that was already run, and is flagged as such.

## 4. Fitting protocol (the three dwarfs only)

1. For each shape `T`, evaluate `T` on the three dwarfs on each footing.
2. Fit `(X0, p)` by least squares of `ln X` on `ln(T/T_ref)` with **equal weights** on the
   three dwarfs (3 data points, 2 numbers → one degree of freedom left; this is the whole
   anti-overfit problem and it is not hidden).
3. A shape **qualifies** iff, on **both footings**, all three predictions lie inside the
   quoted ranges of §0. Nothing else is allowed to enter qualification.
4. `rule_fixed.json` is written by `fix_rule.py` and contains every qualifier, its `X0, p`,
   its predictions and its residuals, ranked by worst `|ln residual|` (ties → menu order).
   After that file exists, **no fitting is allowed**: `grade_rule.py` reads it and cannot
   change it.

The quoted targets are also re-derived from the record's own catalogue as an audit
(`X_req = (g_obs − g_bar)/g_N` at the last point, the amount of extra pull that would put
each dwarf on its measured speed), and the re-derivation is reported next to the quoted
numbers.

## 5. The single out-of-sample read

`grade_rule.py` runs **once** per qualifier per footing and prints, for both footings,
`grade()`'s own values-over-line:

`p1` (153 discs), `p1b` (45 dwarfs), `p1b43` (declared diagnostic: the same row with the
two fitted dwarfs NGC 3741 and DDO 154 removed — the cleanest out-of-sample read of the
dwarf population), `p2`, `p3` (143 UDGs), `p4` (AGC 114905), `p5`, `p6`, `p7`, `p8`, `p19`,
plus the raw misses `m1b, e1b, n1b` and the raw class offsets `p3` (dex) and `p4` (dex).

In-sample status of each required row is stated plainly and not blurred:
`p1b` contains 2 of the 3 fitted objects; `p4` **is** one of the three fitted objects
(AGC 114905); `p3` (143 UDGs) and `p5, p6, p8, p19` are out of sample; `p1` is out of
sample except for the 4 per cent of its weight carried by the three dwarfs' population
(EVP1 addendum A1).

**One computational convention, declared before the read.** EVP1's `part19` calls
`supply(M, s, P)` with no radius, because the recorded supply had none. A radius-dependent
rule needs one there. It is evaluated at the MOND radius of each mass,
`r_M = √(G M/a0)`, and the alternative of a fixed `r = 10 kpc` is printed beside it. This
is a convention for reading row 19, not a third number of the rule: at the masses that
carry row 19's weight (`≈3.8e10 M_sun`) every candidate's supply is far below 1, so the
row is carried by the free part and the convention cannot move the verdict. Both readings
are reported.

## 6. Kill lines — pre-registered

* **K1, the door's own line** (`OPEN_DOORS.md` D10, verbatim criterion): K1 **fires** iff,
  on **both** footings, *no* rule in F1 ∪ F2 that qualifies on the three dwarfs keeps all
  six rows `p1, p1b, p5, p6, p8, p19` at or under 1. A row counts as kept only if it is
  ≤ 1 on canonical **and** on alt.
* **K2, the stricter line asked for by this wave's brief**: the same test with `p3` and
  `p4` added (eight rows: `p1, p1b, p3, p4, p5, p6, p8, p19`). Reported beside K1; K2 is
  the harder test and its extra `p4` row is in-sample, so K1 is the formal line and K2 is
  the reported stricter one.
* **Rule-level kill**: a candidate that misses any of the eight rows by more than 1.5× its
  line on either footing is reported as "starved" or "overfed" with the row named. No
  candidate is ever "tuned" after the read; a failed rule stays failed and is reported.
* If every qualifier is killed, the door closes for this law and the gas maps (HBR2 /
  GMRT) decide — the handoff's ending 3, stated as such and not softened.

## 7. Declared diagnostics (run after the single read; they change no rule)

* **D-1** the `(X0, p)` map of the mass trait: which pairs meet the three dwarfs, and which
  keep `p1`; whether the two sets are disjoint. This turns "the best 3-point fit fails"
  into "no two-number rule in this trait can both".
* **D-2** the required-supply profile of part 1: the constant `X` at which `p1` reaches its
  line (bisection), i.e. the supply the 153 discs actually need.
* **D-3** the same for the 143 UDGs (`p3`) and for part 19 (the cosmic amount), so that the
  conflict is located, not merely asserted.

## 8. What this cannot do

It cannot test a kind of rule outside the formula of §3 (a supply that depends on a
galaxy's own past, a joined halo, a time-dependent supply), nor anything in motion. A
two-number rule that fits three galaxies is a drawing of what is wanted, not a theory. No
result here moves a gate word, and any adoption is Carl's alone.
