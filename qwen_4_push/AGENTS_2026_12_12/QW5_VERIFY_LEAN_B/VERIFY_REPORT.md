# QW5_VERIFY_LEAN_B — independent rebuild and audit, Lean lanes B

Lane: `qwen_4_push/AGENTS_2026_12_12/QW5_VERIFY_LEAN_B`. Protocol: `FROZEN_CRITERIA.md`
(committed alone at `0bd2ea515d`; §10 Bridge addendum at `0efb9beff2`, both before any result
text in this folder). Information only; this lane adopts nothing and changes no gate word.
Every number below is from a fresh execution whose capture is committed in this folder
(`V5_*.out`); the rerun is `V5_rerun.sh <repo-root> <scratch-root>`.

Toolchain (read from the record Lake project, not assumed): Lean 4.34.0-rc2
(`leanprover/lean4:v4.34.0-rc2`), Mathlib `85e3a25e006c35636f0e53b0e9296caca2685bc0`.
Record Lake project `fable_independent_2026/lean_2026`; its `.lake/build/lib/lean` folder is
OFF `LEAN_PATH` for every build, and every record module each lane imports was recompiled
from source into an empty `<out>` folder outside the repository (fresh-olean check: 55/55
modules present in `<out>`, see `verify_results.json` `fresh_oleans`).

## 1. Discrepancies (read this first)

**No substantive discrepancy. 7/7 Lean lanes MATCH; `astra_63_push/Bridge.lean` MATCH;
`QW4_CARRIER_BUILD` NOT APPLICABLE (it has no Lean module and claims none).**

Zero findings on every frozen failure rule (§7): no axiom outside
`[propext, Classical.choice, Quot.sound]`, `sorryAx` absent everywhere, zero `sorry`/
`admit`/`axiom`/`native_decide`/`unsafe`/`implemented_by` in lane proof code, every
declaration count equal to the claim, every twin failing on content, every control
compiling, every anchor set unchanged before = after, every claimed module present in the
import closure, no timeout (longest lane script well under 900 s; each lane's printed module
wall sums are 17–93 s, `V5_*_build.out`).

The only differences are the environment-dependent fields §6 graded non-substantive before
the run; both values are printed so nothing is hidden:

| lane | peak memory, lane's claim | peak memory, this rerun | delta | wall (sum of printed module seconds) |
|---|---|---|---|---|
| QW4_S12D_HELD | 2.34 GB (2337505280 B) | 2.33 GB (2333704192 B) | −0.16 % | 36 s |
| QW4_ELV1_CENTER | 3148201984 B (3.148 GB) | 3150135296 B (3.150 GB) | +0.06 % | 93 s |
| QW4_B7_NOVIKRUSAL | 6074.2 MiB | 6094.6 MiB | +0.34 % | 34 s |
| QW4_GAMMA_LIMIT | 2982.9 MiB | 2986.8 MiB | +0.13 % | 17 s |
| QW4_HEALTH_CONST | 3400056832 B (3242.5 MB) | 3397828608 B (3240.4 MB) | −0.07 % | 45 s |
| QW4_MOVING_ACTION | 3513745408 B | 3514023936 B | +0.008 % | 18 s |
| QW4_A1_CENTRES | 5656.9 MiB | 5654.0 MiB | −0.05 % | 37 s |

Observations (not claim mismatches, no threshold moves):

- **O1.** `QW4_ELV1_CENTER`'s committed capture prints its peak memory with the pre-fix
  mis-scaled divisor (`3148.202 GB`), which that lane's own REPORT QD5 note already records;
  the committed script now prints bytes and `3.150 GB`. Same quantity, capture older than
  the script.
- **O2.** `QW4_A1_CENTRES` reports 5654.0 MiB on the lane script's own `RUSAGE_CHILDREN`
  measure; an outer `/usr/bin/time -l` saw 6,525,353,984 B for its single largest process
  (BHS1.Variations). Both are environment-dependent; the lane's claimed number reproduces on
  the lane's own measure to 0.05 %.
- **O3.** `QW4_MOVING_ACTION`'s `--mutate-measure` exits 1 by design (a firing mutation). The
  frozen claim is 13/16 with B2, B3, B4 broken, and that is exactly what the rerun prints;
  the un-mutated control exits 0 with 16/16. Exit 1 here is the required outcome, not a
  build failure.
- **O4.** The Bridge `Sign` twin's literal sed rewrites the three `(1-|p s|)` sites; the three
  `(1-|p 0|)` sites (the force line) are untouched. The twin still fails on content
  (`ring failed`), which is the frozen requirement; the mutation is exactly `(1-|p|)` ->
  `(1+|p|)` as stated, and is not claimed to flip the `p 0` sites.
- **O5.** `QW4_S12D_HELD`'s "25 axiom prints" is the module-level `#print axioms` count; its
  "44" is the namespace audit, which also walks 19 automatically generated structure/def
  lemmas (e.g. `Held.eq_1`, `four.eq_1`). Both reproduce; neither number is inflated.
- **O6.** Seven `private theorem`s in `QW4_SphAction.lean` are not exported and therefore not
  listed by the namespace walk (private names are mangled). The coverage check is stated for
  public theorems (all present); the independent `sorry` scan covers private proof text too.
- **O7.** `QW4_CARRIER_BUILD`'s Lean-side citations exist: `Astra63.all_inner_amplitudes` in
  `astra_63_push/Supply.lean` (74fbabafbb) and `FDP1A2.lean` at
  `closure_2026_12_10/FDP1_field_depletion_cost/A2/FDP1A2.lean` (3d321cf948), not in
  `astra_63_push/`. The lane makes no Lean build claim of its own.

## 2. Table — lane | claim | audited | word

| lane | claim (frozen target) | audited from a fresh run | word |
|---|---|---|---|
| QW4_S12D_HELD | S12dCov exit 0, 0 errors/0 warnings; 25 module `#print axioms` all standard; `AUDIT QW4S12D: theorems 44, non-standard 0`; twins 4/4 fail; controls 4/4 compile; 11 anchors unchanged; BUILD OK | S12dCov exit 0, 0 errors, 0 sorry-warnings, 0 warnings; 25/25 module prints `[propext, Classical.choice, Quot.sound]`; audit 44, non-standard 0; source scan 0; twins 4/4 (linarith 26:48; rewrite 29:6; linarith 21:2; linarith 27:48); controls 4/4; anchors 11 unchanged; `QW4_S12D_HELD BUILD OK` | **MATCH** |
| QW4_ELV1_CENTER | 19 record + 3 lane modules; 44 theorems; twins 4/4; controls 4/4; 19 anchors; QW4EC BUILD OK | 22/22 modules exit 0 (19 record from source + 3 lane); `AUDIT QW4EC: theorems 44, non-standard 0`; 0 sorry; twins 4/4 (unsolved goals 15:14, 14:67, 20:43, 19:22); controls 4/4; anchors 19 unchanged; `QW4EC BUILD OK` | **MATCH** |
| QW4_B7_NOVIKRUSAL | 2 record + 1 lane; 35 theorems; twins 3/3; controls 3/3; 2 anchors; BUILD OK | 3/3 modules exit 0; `AUDIT QW4B7: theorems 35, non-standard 0`; `static_clock_gradient_zero`, `TK_Q_sq`, `TK_Q_ne_one` all present; 0 sorry; twins 3/3 (Type mismatch 18:2; positivity 15:2; Type mismatch 17:2); controls 3/3; anchors 2 unchanged; `QW4_B7_NOVIKRUSAL BUILD OK` | **MATCH** |
| QW4_GAMMA_LIMIT | 4 record + 1 lane; 29 theorems namespace `QW4.GL`; twins 3/3; controls 3/3; 4 anchors; BUILD OK | 5/5 modules exit 0; `AUDIT QW4.GL: theorems 29, non-standard 0`; 0 sorry; twins 3/3 (linarith 28:4, 34:4, 35:4); controls 3/3; anchors 4 unchanged; `QW4_GAMMA_LIMIT BUILD OK` | **MATCH** |
| QW4_HEALTH_CONST | 14 record + 1 lane; 16 theorems (13 named + 3); path checks 10/10; twins 3/3; controls 3/3; 14 anchors; BUILD OK | 15/15 modules exit 0; `AUDIT QW4HC: theorems 16, non-standard 0`; the 13 named theorems compile; `frozen path checks 10/10 PASS`; 0 sorry; twins 3/3 (positivity 16:13; unsolved goals 15:36; positivity 19:43); controls 3/3; anchors 14 unchanged; `QW4_HEALTH_CONST BUILD OK` | **MATCH** |
| QW4_CARRIER_BUILD | no Lean module; Lean-side content is a citation (Supply.lean / FDP1A2.lean); no Lean build claimed | 0 `.lean` files, no `twins/`; `Astra63.all_inner_amplitudes` present in `astra_63_push/Supply.lean`; `FDP1A2.lean` present at `closure_2026_12_10/FDP1_field_depletion_cost/A2/` | **NOT APPLICABLE** |
| QW4_MOVING_ACTION | 2 record + 4 lane; `QW4` 52, `QW4Witness` 67, `Astra63.Unheld` 5, `Astra63.Moving` 12, all standard; twins 3/3; controls 3/3; 2 anchors; covariant control 16/16; `--mutate-measure` 13/16 (B2,B3,B4); BUILD OK | 6/6 modules exit 0; all four audit lines exactly as claimed, 136 axiom lines all `[propext, Classical.choice, Quot.sound]`; 0 sorry; twins 3/3 (unsolved goals 24:63, 25:55, 23:58); controls 3/3; anchors 2 unchanged; covariant control exit 0, 16/16; `--mutate-measure` exit 1, 13/16, failed rows B2, B3, B4; `QW4 BUILD OK` | **MATCH** |
| QW4_A1_CENTRES | 2 record + 1 lane; 8/8 statements identical to the frozen file; 16 theorems; twins 3/3; controls 3/3; 2 anchors; BUILD OK | 3/3 modules exit 0; the lane's own comparison prints `L1..L8 IDENTICAL` (8/8, non-vacuous: it matches each frozen signature text against the Lean signature); `AUDIT QW4A1: theorems 16, non-standard 0`; 0 sorry; twins 3/3 (linarith 20:76; linarith 15:2; unsolved goals 9:57); controls 3/3; anchors 2 unchanged; `QW4A1 BUILD OK` | **MATCH** |
| astra_63_push/Bridge | 3 declarations standard; both twins fail; examples exact | 3/3 `[propext, Classical.choice, Quot.sound]` (fresh obj dir AND a second rebuild with the record build folder off `LEAN_PATH`); `Sign` and `Planar` both exit non-zero with `ring failed` at 67:4; `bridge_examples.py` exit 0, both interfaces `all exact checks passed`; each fails the other's interior identity at u = 24/25 by ±614656/313600000625 ≈ ±1.96e-06 | **MATCH** |

## 3. Per-lane detail (what the audit actually checked)

Every lane: the build script's own exit code and terminal `... BUILD OK`; each module line's
exit 0 / 0 errors / 0 sorry-warnings; the namespace axiom walk re-parsed line by line (every
set checked to be a subset of the allowed three); an independent source scan of every lane
`.lean` file for `sorry`/`admit`/`axiom`/`native_decide`/`unsafe`/`implemented_by` outside
comments; a coverage check that every public lane theorem appears in the namespace walk; the
twin/control labels and non-zero exit of twins; the anchor count and `unchanged` state; and a
fresh-olean check that every module (record and lane) was compiled into `<out>` from source
rather than satisfied from the record build folder. The attestation for each value above is
`verify_results.json` plus the captured `V5_*.out` files.

- **QW4_S12D_HELD** — 1 lane module, Mathlib imports only. Module log: 25 `depends on axioms`
  lines, all standard. Namespace audit: 44 theorems (25 lane theorems/lemmas + 19 generated),
  non-standard 0. All four twins fail inside their own files; all four controls compile.
- **QW4_ELV1_CENTER** — 19 record modules (ELV1 + DRV1.Law) and 3 lane modules compiled from
  source, in import order, all exit 0. `AUDIT QW4EC: theorems 44`; 41 public lane theorems
  all present. Four twins fail with `unsolved goals` at the frozen line:columns.
- **QW4_B7_NOVIKRUSAL** — BHS1.H.Covariant, BHS1.H.Bifurcation, QW4B7 from source.
  `AUDIT QW4B7: theorems 35`; the three criteria-named theorems are in the walk. Twins fail
  by type mismatch / positivity against the record theorems, as the lane claims.
- **QW4_GAMMA_LIMIT** — ELV1.Variation3, ELV1.FormB3, DRV1.Law, DRV1.Lattice plus
  QW4GL_Lattice from source. `AUDIT QW4.GL: theorems 29`. Three mutation twins fail in
  `linarith`; three controls compile.
- **QW4_HEALTH_CONST** — 14 DRV1 modules plus QW4HC_HealthConst from source; 13 named
  theorems present; `AUDIT QW4HC: theorems 16`; the lane's frozen path checks print 10/10.
- **QW4_MOVING_ACTION** — `astra_63_push/Unheld.lean` and `Moving.lean` plus four lane
  modules from source; four namespace walks as claimed; the covariant Python certificate and
  its frozen measure twin reproduce (16/16 and 13/16 with B2, B3, B4).
- **QW4_A1_CENTRES** — BHS1.Covariant, BHS1.Variations plus QW4A1 from source; the 8 frozen
  statements compare IDENTICAL; 16 theorems; twins/controls 3/3.

## 4. Bridge (owner-extended scope, FROZEN_CRITERIA.md §10)

- `bash astra_63_push/check_bridge.sh` exit 0: fresh isolated object directory, warnings as
  errors; `Unheld.lean` compiled from source first, `Bridge.lean` second.
- Axiom prints in that run: the five `Astra63.Unheld` declarations and the three
  `Astra63.Bridge` declarations, all `[propext, Classical.choice, Quot.sound]`.
- Twins: `Sign.lean` (sed `(1-|p|)` -> `(1+|p|)`) and `Planar.lean` (sed removal of
  ` + 2*deriv C/(1-s)`) both exit non-zero with `error: ring failed, ring expressions not
  equal` at line 67:4 — inside the twin file, at the `linear_combination -hrad` step.
- `bridge_examples.py` exit 0: `frozen` T = 119920665327/1003520002,
  f = 2398412804779999/2398413306540000 ≈ 0.99999979; `spherical` T = 240343090655/2007040004,
  f = 2403430404789999/2403430906550000 ≈ 0.99999979; both `all exact checks passed`.
  Cross-interface residuals at u = 24/25 (exact rationals): frozen against the spherical
  identity +614656/313600000625 ≈ +1.96e-06, spherical against the frozen identity
  −614656/313600000625 — both NON-ZERO, so the two interfaces are discriminated at the frozen
  interior point (`V5_bridge_residuals.out`).
- Supplementary: a second rebuild with the record Lake `.lake/build` folder off `LEAN_PATH`
  (Unheld from source into a fresh object dir) is clean, with the same three standard axiom
  prints; no `sorry`/`admit`/`axiom` in `Bridge.lean` or `Unheld.lean`.
- Scope: `Bridge.lean`'s three theorems are conditional on H1–H6; `fromRadial` consumes
  `Unheld.snapshot` (source line 49) to reach `99/100 <= f`. The certificate is the
  implication, not the satisfiability of H1–H6 in a physical system; `bridge_examples.py`
  exhibits one witness per interface, which is what makes the implication non-vacuous.

## 5. What this audit does NOT verify

The Lean build reproduces and the axioms are standard; that certifies the *formal* claims,
not the physics. Not re-derived here: the mathematical truth of any statement beyond its
compile (a compiling theorem can be trivial — none was found trivial, and the A1 statement
diff, the B7 named-theorem presence and the Bridge witness examples are the statement-level
checks that were run); the lanes' Python/sympy and data checks except MOVING_ACTION's frozen
covariant pair (the numeric lane covers the rest); private helper theorems as named exports;
and the anchor claim is the lane's own before/after SHA-256 comparison, re-run, not an
independent re-hash of a pinned upstream.

## 6. Totals

- lanes audited: 8 (7 Lean + 1 citation-only) plus `astra_63_push/Bridge.lean`;
  MATCH 7/7 Lean lanes, 1/1 Bridge, 1 NOT APPLICABLE, 0 DIFF, 0 TIMEOUT.
- theorems audited (namespace walks, every line re-checked): **320**
  (44 + 44 + 35 + 29 + 16 + 136 + 16); Bridge declarations: **3**.
- twins failing on content: 23/23 lane twins (+2/2 Bridge) = 25/25; controls compiling: 23/23;
  module compiles from source: 55/55; anchors unchanged: 11 + 19 + 2 + 4 + 14 + 2 + 2 = 54
  record sources.
- axioms outside `[propext, Classical.choice, Quot.sound]`: **0**. `sorryAx`: **0**.
  `sorry`/`admit`/`axiom` code lines: **0**.

## 7. Remaining open steps (named)

1. The parent's own rerun of `V5_rerun.sh` (this lane's deliverable is the script; its
   captures are from this run).
2. The numeric lane's re-run of CARRIER_BUILD's K-checks and A1_CENTRES' data rows (this
   audit covers only their Lean side).
3. Statement-*meaning* review of the seven lanes' headline theorems against their REPORT
   wording (mechanical checks only were run here: A1's frozen-statement diff, B7's named
   theorems, Bridge's witness examples).
4. Nothing in this lane moves a gate word; any word change is the parent's, on its own
   re-run.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
