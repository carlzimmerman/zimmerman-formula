# DRV1 addendum A21: frozen criteria (BHS1 A10, HCK1 A2)

Carl's decision (2026-12-11). Written and committed alone, before any check or edit of A21. Information only: adopts
nothing, changes no gate word. kappa = 1/2, X = 5.41 and L* stay FITTED; footings never pooled. The criteria of A9 and
A14 to A20 are frozen and not edited. No new word: reading 1 uses A9's words; reading 2 uses A14's disclosed word.

Disclosed, read before freezing:
- `BHS1_A10_S18_PATCH.md`, BHS1 `RESULT_A10.md`, `BHS1_A10_Axioms.lean`, `BHS1_A10_MUTATE.lean`, and the statements
  of `bifurcation_path`, `no_limit_Tp`, `branches_differ` (imports: Mathlib only).
- `HCK1_A2_S12D_PATCH.md`, HCK1 `RESULT_A2.md`, HCK1 A2-D1 to A2-D4, `hck1_a2_lean.out`, and the list of
  `HCK1_A2.lean`'s definitions and theorems.

No `#print axioms` has been run by DRV1 for A21.

Hash note:
- BHS1 A10: the message cites criteria f73eb5d6ac; BHS1's result cites 426bc1a8f8. The criteria file is identical in
  both (git diff, 0 lines). The result is c341d77c4c.
- HCK1 A2: criteria c95799a505, result 720f4fbfad.
- The lane files on disk equal origin byte for byte.

## 1. Checks (DRV1 runs them; peak RSS <= 6 GB, LEAN_NUM_THREADS=2)

- **Watchdog.** It measures and kills only the PIDs of DRV1's own process tree. It never kills by name (A20-D2).
- **K1 (BHS1 A10).**
  - `lake build BHS1.H.Bifurcation`.
  - `#print axioms` on the 13 theorems of `BHS1_A10_Axioms.lean`, from DRV1's own file.
  - A sorry / axiom / native_decide grep of `BHS1/H/Bifurcation.lean`.
  - Compile `BHS1_A10_MUTATE.lean`: it must fail.
- **K2 (HCK1 A2).**
  - Compile `HCK1_A2.lean` with `lake env lean`; it carries its own 12 `#print axioms` lines.
  - A sorry / axiom grep.
  - Compile `HCK1_A2_MUTATE.lean`: it must fail.

A check that cannot run under the cap is a departure, and nothing is upgraded on it.

## 2. BHS1 A10: S18

**Reading 1 (A9's words).** **S18 stays OPEN.** The reason is unchanged.

**Reading 2 (A14's word).** S18-chart keeps A20's word and domain: D6(UH) per fixed s. A10 adds no cited premise and
removes none, so the word does not move.

**Sub-statement, beside the counts.** If K1 passes, it is **PROVED** (Lean, standard axioms, no cited premise), for
Lambda = 0 and M > 0:
- neither PG clock has a finite limit at the bifurcation sphere (`no_limit_Tp`, `no_limit_Tm`);
- T_+ -> -infinity on every approach to V = 0 at r -> rho > 0 (`Tp_atBot`), and T_- -> +infinity on every approach
  to U = 0 (`Tm_atTop`);
- the two PG configurations differ on region I by a non-constant function (`branches_differ`).

The PG configuration therefore cannot be extended to the bifurcation sphere, and the two branches cannot be glued
into one PG configuration.

**Scope record for S18-chart.** A20's "not certified" list is restated:
- **The bifurcation sphere, the second exterior and the glued extension.**
  - For the PG clock: a Lean NO-GO (Lambda = 0). S18-chart describes the black-hole branch I ∪ II (s = +1) and
    I ∪ IV (s = -1). It cannot be continued.
  - With another clock (Gaussian-normal / Novikov): **NOT DONE IN LEAN.** K0 (sympy, numerics) and textbook GR only.
    The missing pieces are a Kruskal curvature engine, A5's reduction for a general chart, and the Gaussian-normal
    clock.
- **Lambda > 0** (the SdS bifurcation spheres): not attempted.
- **r = 0, the axis, the level f = 1:** unchanged from A20 (the axis is a coordinate boundary, not formalised).

No count changes. The patch's word, PG CLOCK: BLACK-HOLE BRANCH ONLY (no-go proved), is recorded as BHS1's. DRV1
writes it as the sub-statement above; it is not a row word.

## 3. HCK1 A2: S12d and P18M

**Reading 1 (A9's words).** **S12d stays OPEN.** Residual (a), the covariant variation, is still sympy, and P18M is
not adopted.

**Reading 2 (A14's word).** **Does not apply** (CAS steps; no named theorem).

**P18M health, graded against A20's frozen list H1 to H4.** Recorded per item. If K2 passes:
- **H2 (no ghost).** Record **GHOST-FREE at the graded scope**, with the scope stated exactly:
  - Lean covers the finite-dimensional reduction L = a (td - 1)^2 - s a (tpd - 1)^2 + s lam (tau - tau'): its
    constraint chain, first class at s = 1 (3 constraints, 0 modes), second class for s != 1, the reduced coefficient
    (1 - s) a >= 0 iff s <= 1, and H bounded on the surface.
  - The field-level statement (the clock-pair densities are (1 - s) times K(Q)'s, all orders) is sympy.
  - GR's constraint algebra is cited (HCK1 A2-D3).
  - **Residual R1** (P-sector fluctuations inside the screen; strong coupling at cubic order) is **OPEN, not
    graded**.

  A20's H2 asked for "all orders"; that is met at sympy level for P = 0 inside, and not for P != 0 (R1). H2 is
  therefore recorded as **MET FOR P = 0 INSIDE THE SCREEN; R1 OPEN**.
- **H1 (definition).** Record **SWITCH CONSISTENT for class W** (step or smooth sigma(Psi), Psi algebraic in
  non-clock fields); class C is INCONSISTENT. Lean holds the layer algebra only (`layer_zero_iff`,
  `normal_stress_at_one`, `layer_coefficient`). J0 (diffeomorphism invariance) is an argument; J1 to J3 are sympy or
  argument.
  - A20's H1 asked for the switch "built". A rule class is given, but no Psi is shown to reproduce P14's L*. So H1 is
    recorded as **CONSISTENT IN CLASS W; NOT TIED TO P14's L* (OPEN)**.
- **H3 (well-posed):** NOT RUN.
- **H4 (boundary stress on data):** NOT RUN. J4's per-footing layer sizes are recorded as information for H4, never
  pooled.

**P18M status.** **Candidate, not adopted; the postulate count stays 2.**
- Before it can be tested against data, these are still needed:
  - H1's tie to L* (a Psi that reproduces P14's L*, or a stated reason why the switch's location is P14's);
  - R1;
  - H3;
  - H4.
- Information recorded: P18M with a switch is (A) with mu_K^2 -> (1 - s) mu_K^2 (sympy, field level).

## 4. Counts and words (expected)

- **Unchanged:** 26 PROVED, 1 PROVED-DISCRETE, 1 COMPLETE-WITH-NUMERICS, 2 POSTULATE (P14, P16), 1 FITTED, 3 OPEN
  (S2b, S12d, S14b), plus S18 OPEN.
- SPINE CLOSED NO. SPINE COMPLETE NO.
- **If any check fails,** the item it grades stays where A20 left it, and the failure is reported.

## Hygiene

- No edits to BHS1 or HCK1 files; no lakefile edit.
- Explicit-path commits and lane-limited replay.
- No quotes of Carl's words. Verdict first.
