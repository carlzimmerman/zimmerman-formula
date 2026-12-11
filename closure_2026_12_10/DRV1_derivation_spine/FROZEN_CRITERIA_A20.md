# DRV1 addendum A20: frozen criteria (BHS1 A9, SOB1 A6, HCK1 A1)

Carl's decision (2026-12-11). Written and committed alone, before any check or edit of A20. Information only: adopts
nothing, changes no gate word. kappa = 1/2, X = 5.41 and L* stay FITTED; footings never pooled. The criteria of A9 and
A14 to A19 are frozen and not edited. No new word: reading 1 uses A9's words, reading 2 uses A14's disclosed word with
A18's two conditions (premise, locator) as frozen.

Disclosed, read before freezing:
- `BHS1_A9_S18_PATCH.md`, BHS1 `RESULT_A9.md`.
- SOB1 `FROZEN_CRITERIA_A6.md`, `RESULT_A6.md`, the A6 section of `SOB1_SPINE_PATCH.md`, D25 to D28, and the lane's
  `sob1_a6_axioms.out` and `sob1_a6_mutate.out`.
- HCK1 `HCK1_A1_S12D_PATCH.md`, `RESULT_A1.md`, `hck1_a1_grade.out`, `hck1_a1_lean.out`, and the statements of
  `N1_no_go`, `N2_no_go_D1` and `C1_mirror`.
- DRV1's P2 text (SPINE.md, postulate list) and a grep for SPINE2 in DRV1's files (none).

No `#print axioms` has been run by DRV1 for A20.

Hash note:
- The message's hashes are the origin commits: BHS1 A9 28f9fdf9a3 / 20a41732c4, SOB1 A6 0dca52ba9e / b3f2aa58a2,
  HCK1 A1 aa0d37fac4 / 0913ec946c.
- BHS1's result text cites criteria 563c67ca05, the local twin. Its lane files are byte-identical to 28f9fdf9a3 /
  20a41732c4.
- The SOB1 working-tree files equal b3f2aa58a2 byte for byte.

## 1. Checks (DRV1 runs them; peak RSS <= 6 GB, LEAN_NUM_THREADS=2)

**K1 (BHS1 A9).**
- `#print axioms` on the `BHS1H` copies: `A5.sds_einstein`, `A5.stealth_covariant`, `A5.sds_free_fall`,
  `A6.Sg_line`, `A6.ELP_zero`, `A6.stealth_solves_A_hilbert`, `A7.stealth_action_stationary`.
- Also on the `Interior` statements `Q_one`, `normal_unit`, `gTT_eq`, `infall_inside`, `outgoing_inside`,
  `old_sub_new`, `nonpos_in`, `all_radii` and `f_eq_one_iff`.
- An independent copy audit: diff A5 to A7 against `BHS1/H/*` and report every changed line.
- `#check` of `stealth_action_stationary` on the wide domain, showing its hypotheses.
- A sorry / axiom-declaration grep of `BHS1/H/`.

**K2 (SOB1 A6).**
- `#print axioms` on `SOB1.R3U.unique_R3`, `formB_unique_R3`, `existsUnique_modulo`, `cutoff`, `gB_inj`.
- `#check` of `existsUnique_modulo`, to confirm `ExistsR3` enters as a hypothesis.
- A sorry / axiom grep of `SOB1/Unique.lean`.

**K3 (HCK1 A1).**
- Compile `HCK1_A1.lean` with `lake env lean`; it carries its own nine `#print axioms` lines.
- A sorry / axiom grep.
- Compile `HCK1_A1_MUTATE.lean`: it must fail.

A check that cannot run under the cap is a departure, and nothing is upgraded on it.

## 2. BHS1 A9: S18

**Reading 1 (A9's words).** **S18 stays OPEN.** A cited theorem carried as a hypothesis is not PROVED under A9, and
A9 has no domain-restricted PROVED.

**Reading 2 (A14's word).** A19 applied the word to S18-chart on D6(US) = {r > 0, 0 < f < 1}, off the axis. The word
extends to D6(UH) = {r > 0, f < 1}, off the axis, for each fixed s = +1 and s = -1, if all of these hold:
- K1 passes.
- The copy audit shows that only the domain definition and its direct consequences changed (the US conjunct, the
  openness interval, the projections `hr.2.2` to `hr.2`).
- The single premise outside Lean is still `HilbertIntegrated` with the same content and the same locator (Carroll
  gr-qc/9712019v1 eq. (4.66); Hilbert 1915), now stated on D6(UH).

A18's locator condition was met in A19, and it is not re-decided here.

Scope (frozen now, before any check):
- **Covered on reading 2:**
  - the black-hole horizon f = 0, crossed by the s = +1 chart;
  - the interior 0 < r < r_b;
  - for Lam > 0, the cosmological horizon and the region beyond it;
  - the s = -1 chart, the time reverse (white-hole branch), as a separate chart.
- **Not covered:**
  - r = 0 (excluded; for M > 0 a curvature singularity, not a chart point);
  - the polar axis sin theta = 0 (a coordinate restriction of the chart, not certified);
  - the level f = 1, which occurs only where 2M/r + Lam r^2/3 = 0;
  - the bifurcation sphere and the second exterior region, which no PG chart of either sign reaches;
  - one statement over a maximal extension that glues the two charts.
- **Words, not Lean:** which horizon branch each chart crosses (future / past) is a causal label, not certified.

The word stays on the sub-statement S18-chart. It is not applied to S18 as a whole, and it is never in the counts.

## 3. SOB1 A6: S2b and P2

**Reading 1 (A9's words).** **S2b stays OPEN.** Existence on R^3 is the Prop `ExistsR3`: not proved, not an axiom.

**Reading 2 (A14's word).** **Does not apply to S2b on R^3.** A14 requires that the single step outside Lean be a
published theorem named with author, year and theorem number. `ExistsR3` is not one; the patch itself says so.

**Sub-statement (beside the counts).** If K2 passes:
- **R^3 uniqueness: PROVED (Lean, standard axioms)** in the class stated by `unique_R3`: C^1 weak solutions;
  difference -> 0 at infinity; |w| |flux difference| <= K |x|^-(2+eps).
- **`existsUnique_modulo`: PROVED as an implication** from `ExistsR3`, in `InClass`.

Disclosed with it:
- D25: C^1 is assumed on R^3, not derived. On boxes it holds modulo Lieberman 1991 (A3/A14).
- D26: `InClass`'s orders, K/|x| on the potential and K/|x|^3 on the flux difference, were chosen by heuristic; no
  theorem derives them.

**P2.** DRV1's P2 is the radial divergence-form Euler-Lagrange equation. It has no clause at infinity: no phrase
"decay at infinity" appears in DRV1's P2 or POSTULATES.md; the phrase is in SOB1's patch only.
- So P2's text and word (POSTULATE) are unchanged.
- The patch's note is recorded as information on S2b's R^3 statement: `InClass` is the precise decay class in which
  uniqueness holds. It is not entered as a meaning of P2.

## 4. HCK1 A1: S12d, residual (e), P18M

**Reading 1 (A9's words).** **S12d stays OPEN.**
- Residual (a): the covariant variation of (A) is sympy (PNX1).
- The moving-source field equations and the sqrt(-g) variation are sympy or a standard identity, not Lean.
- P18M is not adopted.

**Reading 2 (A14's word).** **Does not apply.** The steps outside Lean are CAS computations without a single named
theorem locator.

**Residual (e) text.** If K3 passes, (e) is rewritten from "NOT DERIVABLE" to the following, with this scope
statement:
- **NO-GO IN CLASS Z**, Lean as an implication (`N1_no_go`, `N2_no_go_D1`): linear algebra from the hypotheses
  Z1 to Z4.
- Z1 is the contracted Bianchi identity (standard; not Lean).
- Z3 (the K(Q) Noether identity) and D1's E_tau = 2 k m_K2 v_z A_h00 are sympy (HCK1 D1 / A1), not Lean.
- **Class P(A):** NO-GO, screened by class Z; unscreened by the record's Mars bound (carried).
- **Class S:** COMPLETION EXISTS (graded) for the mirror holder, sympy plus the Lean bookkeeping `C1_mirror`. It is
  a candidate postulate, not adopted.

**P18M.** It is entered in SPINE.md's candidate list beside P18, as **candidate, not adopted**. The postulate count
stays 2 (P14, P16).
- P18's zero-stress clause is recorded as excluded by `N1_no_go`, given Z1 to Z3.
- The data words of HCK1's grade are recorded as HCK1's (PASS on both footings: Mars 0.173, Cassini, pulsars, G1).

**Health checks P18M needs before it can even be tested against data** (frozen list; DRV1 runs none):
- **H1 (definition).** The screen-boundary switch, built: a local, covariant rule for where the mirror term is on,
  with its junction conditions. Without it P18M is not a defined theory (it inherits P14's boundary, S18 OPEN).
- **H2 (no ghost, nonlinear).** A Dirac constraint analysis of the (tau, tau', lambda) system with gravity, to all
  orders and not only quadratic. It must show two things:
  - no propagating mode with negative kinetic energy;
  - the undetermined lambda (and the clock equation emptied on shell) are pure gauge, not a lost equation.
- **H3 (well-posed).** A well-posed Cauchy problem after gauge fixing, including across the H1 boundary.
- **H4 (no boundary stress).** The boundary layer's stress-energy, bounded, re-graded against Mars, Cassini gamma,
  the binary pulsars and G1, on both footings.

**SPINE2 note.** It is recorded as HCK1's finding: the identity holds for a lower-index current only, it is
convention-dependent, and its hypothesis fails on the held state. DRV1 cites no SPINE2 theorem, so no row changes.

## 5. Counts and words (expected)

- **Unchanged:** 26 PROVED, 1 PROVED-DISCRETE, 1 COMPLETE-WITH-NUMERICS, 2 POSTULATE (P14, P16), 1 FITTED, 3 OPEN
  (S2b, S12d, S14b), plus S18 OPEN.
- SPINE CLOSED NO. SPINE COMPLETE NO.
- **Reading 2 beside the counts:** S2b-box (A14) and S18-chart, now on D6(UH) per s if section 2 passes.
- **If any check fails,** the item it grades stays where A19 left it, and the failure is reported.

## Hygiene

- No edits to BHS1, SOB1 or HCK1 files; no lakefile edit.
- Explicit-path commits and lane-limited replay.
- No quotes of Carl's words. Verdict first.
