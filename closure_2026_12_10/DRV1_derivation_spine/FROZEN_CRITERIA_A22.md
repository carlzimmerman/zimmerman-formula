# DRV1 addendum A22: frozen criteria (consolidation: SOB1 A7, SOB1 A8, ELV1 A3, HCK1 A3; closure checklist)

Carl's decision (2026-12-11). Written and committed alone, before any check or edit of A22. Information only: adopts
nothing, changes no gate word. kappa = 1/2, X = 5.41 and L* stay FITTED; footings never pooled. The criteria of A9 and
A14 to A21 are frozen and not edited. No new word: reading 1 uses A9's words; reading 2 uses A14's disclosed word
(PROVED MODULO NAMED CLASSICAL THEOREM, sub-statements only, outside the counts).

## 0. Inputs (the sweep)

Sweep rule: every commit on origin dated 2026-12-11 that adds or edits a file whose name contains `PATCH` or `SPINE`
outside DRV1's folder. Patches applied in A19 to A21 (BHS1 A8, A9, A10; HCK1 A1, A2; SOB1 A6) are not re-graded.
Result of the sweep (read before freezing: the four patch texts only, not their RESULT files or outputs):

| id | patch | lane criteria | lane result | DRV1 row |
|---|---|---|---|---|
| P1 | `SOB1_SPINE_PATCH.md` section "Addendum A7" | 871b9313dd | 67e5bada32 | S2b |
| P2 | `SOB1_SPINE_PATCH.md` section "Addendum A8" | 3c80328202 | 279fb3323b | S2b |
| P3 | `ELV1_SPINE_PATCH_4.md` | 821e431273 | c6d3c91534 | S14b |
| P4 | `HCK1_A3_S12D_PATCH.md` | 771121156b | 3eea5d5dae | S12d (P18M health) |

Not inputs, recorded beside:
- GCW1 (2e2f5d118d): reproduces lane GRAVCERT's certificate; it carries no DRV1 patch. Recorded as information on S18
  only (no row text change beyond one sentence).
- HIL1 (criteria only on 2026-12-11, no result): not graded. It is the lane that could remove S18-chart's cited
  premise; named in the checklist.
- `closure_2026_12_11/SPINE4_lean_foundations`: not committed on origin; not graded.

## 1. Checks (DRV1 runs them; own-tree watchdog, peak RSS <= 6 GB, LEAN_NUM_THREADS=2)

For each patch Pk:
- **V0 (record).** The patch text matches the lane's committed RESULT: same words, same named Props, same open items.
  The lane files on disk equal origin byte for byte (else origin is read).
- **V1 (build).** Rebuild the Lean modules the patch names (`lake build`): P1 `SOB1.Renorm`; P2 `SOB1.Exhaust`;
  P3 `ELV1.Wave4`, `ELV1.Hardy3`, `ELV1.Energy4`, `ELV1.Morawetz4`; P4 `lake env lean HCK1_A3.lean`. Exit 0.
- **V2 (axioms).** `#print axioms`, from DRV1's own file (P1-P3) or the lane file's own lines (P4), on every
  declaration the patch names; each must depend only on [propext, Classical.choice, Quot.sound] (or a subset).
- **V3 (no sorry).** grep of each named source for `sorry`, `admit`, `axiom `, `native_decide`: zero hits in code.
- **V4 (mutation).** One mutant per lane, from the lane's own committed mutant files, compiled by DRV1: it must fail.
  (P1: `sob1_a7_mmono_mutant.lean`; P2: `sob1_a8_mminty_mutant.lean`; P3: `elv1_mm_mutant.lean`; P4:
  `HCK1_A3_MUTATE.lean`.)

**Apply rule.** An item of a patch is applied iff V0-V3 pass for every declaration it cites; V4 failing to fail is a
departure and blocks the item. Items that cite sympy or numerics are applied as text labelled as such. A check that
cannot run under the cap is a departure and nothing is upgraded on it.

## 2. Grading

**P1, P2 (S2b).** Reading 1: S2b stays OPEN (existence on R^3 not proved). Reading 2: A14's word applies only if the
whole remaining gap is one named classical theorem with an equation-level locator. Browder-Minty (Zeidler II/B Thm
26.A) is named but unread, and the 3-D uniform bound, the H^1_loc glue and the decay class are also open, so A14's
word does **not** apply to S2b on R^3. Proved pieces enter the row as sub-statements outside the counts.

**P3 (S14b).** Reading 1: S14b stays OPEN (A9 final table). The patch's "stays PROVED (PARTIAL)" refers to the A1/A2
main-table word, which is not A9's; DRV1 records the A9 word as OPEN. Reading 2: `MorawetzIntegration` is a named
Prop of the lane, not a named classical theorem with a locator, so A14's word does not apply. If V0-V3 pass, the R^3
residual changes from "R^3 open (no gap)" to: gapless health PROVED as sub-statements (energy identity and
conservation, nonnegativity / coercivity, flat and medium Hardy, Morawetz identity and bulk); Morawetz decay PROVED
MODULO the Prop `MorawetzIntegration`; galaxy weighted Hardy, Morawetz for host and galaxy, finite propagation speed,
and KM1 off Minkowski OPEN.

**P4 (S12d, P18M).** Reading 1: S12d stays OPEN; reading 2 does not apply. P18M's health list (A20 frozen H1-H4) is
updated item by item to the patch's words if V0-V3 pass; P18M stays a candidate, not adopted; the postulate count
stays 2; P14 stays a POSTULATE.

**Counts (expected).** 26 PROVED, 1 PROVED-DISCRETE, 1 COMPLETE-WITH-NUMERICS, 2 POSTULATE (P14, P16), 1 FITTED, 3
OPEN (S2b, S12d, S14b), plus S18 OPEN. SPINE CLOSED NO; SPINE COMPLETE NO. If a check fails, the item it grades stays
where A21 left it.

## 3. The closure checklist (format frozen)

A single list, rows in this order: S2b, S12d, S14b, S18, P14, P16. Each item that stands between the row and its A9
closure gets exactly one type:
- **(a) missing proof** — a project-specific statement nobody has proved (Lean or paper);
- **(b) missing Mathlib piece** — a standard textbook object or theorem that the proof needs and Mathlib lacks;
- **(c) named unread classical theorem** — a published theorem named as the closer, not yet read at equation level;
  needs a fetch with Carl's go;
- **(d) postulate only data can decide** — physics input not derived by the action.

Tie rule: if an item is both (a) and (b), it is typed (b) when the missing step is a standard result absent from
Mathlib, (a) otherwise. A CAS step (sympy) the row relies on is typed (b) when Mathlib lacks the object it computes
(e.g. Lorentzian curvature of a general metric), else (a). For the rows P14 and P16, SPINE CLOSED needs no derivation
(A9 counts a POSTULATE as closed-as-postulate): their items are what would move them, typed (d) unless a derivation is
named. Each item names the lane that last touched it. The list is the checklist the remaining lanes work from; it is
information, not an instruction to any lane.

## Hygiene

No edits to SOB1, ELV1, HCK1, GCW1, HIL1 or SPINE4 files; no lakefile edit; explicit-path commits and lane-limited
replay; no quotes of Carl's words; verdict first.
