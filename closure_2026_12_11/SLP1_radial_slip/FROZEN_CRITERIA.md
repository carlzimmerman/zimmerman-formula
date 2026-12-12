# SLP1 — FROZEN CRITERIA: does the radial metric equation fix TPS1's slip constant c at first order?

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Committed alone, before any SLP1 proof, build output or result.

## Reason

TPS1 (origin 1165c5e576) proved that the gauge-fixed reduced static equations leave the slip constant free:
Psi' - Phi' = Lam r/2 + c/r^2 (`TPS1.slip_value`, `TPS1.c_free`). SRA1 fixes the radial metric scale (isotropic
gauge, A = B, R = r B) before varying, so the radial (A) equation is absent. The external model's note
(`astra_63_push/RADIAL.md`, with the computer-algebra self-check `astra_63_push/radial.py`; data, not edited) keeps
N, A, R independent until after variation and finds that the A slot, at first order, is E1 = 2 r (Psi' - Phi')
- Lam r^2 = 2c/r, so zero radial stress forces c = 0. This lane certifies that narrowly in Lean.

## Setting

`SLP1_Defs.lean` (imports the record through `TPS1_Equations`): the bulk density `Dbulk` (2K times the reduced
density per sin theta, radial covector eliminated with SRA1's Legendre value `SRA1.legH`), the residual `Erad`,
the weak-field family `weak` (N = 1 + e Phi, A = 1 - e Psi, R = r (1 - e Psi), Lam -> e Lam), `E1`, and witness
potentials. SRA1's and TPS1's definitions are reused, none redefined.

## Frozen statements (`SLP1_Main.lean`, every proof `sorry` at freezing)

- L1 `dbulk_iso`: with A = B, R = r B, Dbulk = 2K SRA1.lstar + 2 (N r B)'.
- L2 `dbulk_dA`, `erad_eq_deriv`: the A slot of Dbulk divided by N is `Erad` (a0, N, A > 0).
- L3 `log_gap`: 0 <= log(1+u) - u/(1+u) <= u^2/2 for u >= 0.
- L4 `weak_zero`, `weak_first_order`: Erad vanishes at zeroth order on the weak family and its first-order term
  (derivative at e = 0) is E1, for every mu and every a0 > 0; `E1_slip`: on the slip law E1 = 2c/r;
  `radial_fixes_c`: on TPS1's solution family (both TPS1 equations on a preconnected admissible U) the first-order
  radial residual is 2c/r on U, zero at a point iff c = 0, and zero on U gives slip Lam r/2.
- L5 witnesses: `witness_c0` (c = 0, Lam = 1, Phi' = -Lam r/3, Psi' = Lam r/6, E1 = 0, slip not zero);
  `witness_planted` (c = 1 at r = 1 gives +2); `witness_cfree` (TPS1's family: E1 = 2c/r, +2 at c = r = 1, zero iff
  c = 0); `radial_fixes_c_witness` (the hypotheses of `radial_fixes_c` are met, derivative 2c at r = 1).

## Words

- RADIAL EQUATION FIXES c = 0 AT FIRST ORDER (PROVED, scope): every statement L1-L5 proved as frozen.
- PROVED MODULO <named step>: as above with the named open step(s) listed below carried as cited, and any frozen
  statement weakened only as a recorded departure.
- REFUTED: a frozen statement of L4 is false (counterexample reported).

Whatever the word, these stay NAMED OPEN STEPS (not proved here, disclosed in the verdict):
(i) lifting a static A variation to a compactly supported one (with time cutoff, angular localisation and boundary
terms), so the A slot is the radial equation of the action; (ii) the unfixed-chart density from HIL1/BHS1 (the
Ricci contraction with independent A, R and its divergence; checked in computer algebra by the source only) and
the P domain; (iii) baryon radial pressure, layer stress and the gamma term are set to 0 (a source S changes the
test to 2c/r + S = 0); (iv) a common weak ordering of all equations (first order only here).

## Run of record

`build_slp1.py` (TPS1's script, lane prefix changed): import closure compiled from source into an empty folder with
the record's build folder off the path; axiom audit of every theorem under `SLP1` on [propext, Classical.choice,
Quot.sound]; source scan for sorry / admit / axiom; anchors of record sources unchanged. MUTATE twins, each must
fail on content, each with a control that compiles: T1 Lam sign flipped in the first-order residual; T2 radial
variation removed (TPS1's two equations alone claimed to force c = 0). Every hypothesis set has a witness;
smoothness, if used, is `ContDiff ℝ ∞`, never top. Peak RSS target 4-6 GB. Lakefile not edited.

## Hashes at freezing

- SLP1_Defs.lean SHA-256 88e3a39148dc9783432c42611a24753524aa7a220e403912310d4b9a788a671f
- SLP1_STATEMENTS_FROZEN.txt SHA-256 ebcf235168abed7b625b101ab6819b9516e14527d564a51653a72172ea7750c0 (the statement file with every proof `sorry`; it compiled against the
  record closure with exit 0, no error, 12 `sorry` warnings, one per statement)
