# QW5_CHAIN5 · FROZEN CRITERIA

Lane QW5_CHAIN5, qwen_4_push wave 2026-12-12. Frozen BEFORE any script, number, Lean file or build
output exists in this folder. Branch main; pathspec commits only. Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled: canonical
a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2. P14 and P16 are postulates pending screen
selection.

## 0 · The question, frozen

CHAIN step 5. `qwen_4_push/AGENTS_2026_12_12/QW5_CERT_MOTION/REPORT.md` section 5 printed the exact
signature of `LocalMovingContinuation` and named it **the ONE motion premise not derived**; its
nonvacuity sentence leaves persistence OPEN in exactly that sense. `astra_63_push/CLOSURE.md` step 5
is the same obligation. The frozen question of this lane:

> For the frozen moving spherical class (`astra_63_push/THEORY.md`, equations M1-M4; member = the
> QW5_CARRIER_NONHELD annulus member at the six stored cells, mu = 198/Mpc, footings separate), does
> the tau > 0 continuation of the member's slice exist with the conserved enclosed charge — i.e. is
> `LocalMovingContinuation` (section 1) true for the member's slice data — and if so, does the
> certificate `Astra63.Bridge.spherical` apply at every tau in the continuation?

Scope is the record's local non-held system only: no expansion term, no shear, gamma = 0, the
signed constitutive law, quadratic carrier term, spatially uniform mu > 0, K = 4 pi G. Not in scope:
the inner matching below 0.12 x_ta, the moving P-elimination (QW5_MOVING_BRIDGE f19121a4d0), the
mu ladder, formation history.

## 1 · The frozen statement, as printed by QW5_CERT_MOTION (verbatim)

The lane carries the printed text unchanged as `LocalMovingContinuationPrinted` (`def : Prop`,
never an axiom):

```
def LocalMovingContinuation (Qm : R -> R) (eta u1 u2 : R) : Prop :=
  exists eps : R, 0 < eps and exists Q V C : R -> R -> R,
    (forall u in Icc u1 u2, Q 0 u = Qm u) and
    (forall u in Icc u1 u2, V 0 u = 0) and
    (forall tau in Ico 0 eps, forall u in Icc u1 u2,
      HasDerivAt (fun t => Q t u) (-(V tau u * deriv (Q tau) u)) tau) and
    (forall tau in Ico 0 eps, forall u in Icc u1 u2,
      HasDerivAt (fun t => V t u)
        ((Q tau u - C tau u)/u^2/(1 - |(Q tau u - C tau u)/u^2|)
          - (1 + Q tau u)/u^2 - V tau u * deriv (V tau) u) tau) and
    (forall tau in Ico 0 eps, forall u in Icc u1 u2,
      deriv (deriv (C tau)) u + 2 * deriv (C tau) u / u
        = -eta^2 * (Q tau u - C tau u)/(1 - |(Q tau u - C tau u)/u^2|)) and
    (forall tau in Ico 0 eps, forall u in Icc u1 u2, |(Q tau u - C tau u)/u^2| < 1)
```

## 2 · The refined statement (frozen here, D1 recorded)

One symbol changes: `+ 2 * deriv (C tau) u / u` becomes `- 2 * deriv (C tau) u / u`. Frozen reason:

- THEORY.md M4, in r: `C_rr - 2 C_r/r = -mu^2 (Q-C)/(1-|p|)`.
- In u = r/r_M it is `C_uu - 2 C_u/u = -eta^2 (Q-C)/(1-|p|)`, eta = mu r_M.
- In s = 1-u the record's own H3 (`astra_63_push/Bridge.lean` `radial`; `QW5_Premises.h3_sform`) is
  `C_ss + 2 C_s/(1-s) = -b^2 (Q-C)/(1-|p|)`, b = mu R = eta x, whose chain-rule image in u is again
  `C_uu - 2 C_u/u` (d/ds = -d/du, applied twice).

So the printed `+2` is the s-form's `+2 C_s/(1-s)` with the sign of that term flipped after the
transcription. The lane freezes BOTH defs, proves the dictionary in Lean (`uform_iff_sform`), uses
only the refined def in the theorems, and prints the departure as D1 with its exact Lean witness.
Twin T2 restores the printed `+2` inside a theorem that needs the `-2` form and must FAIL.

## 3 · What must be Lean-proved (the algebraic core)

- **A1 velocity and current.** From `Q_tau + V Q_u = 0` and `Q_u != 0`: `V = -Q_tau/Q_u`; with
  `N = Q_u/(4 pi u^2)` the current `j = N V = -Q_tau/(4 pi u^2)`.
- **A2 charge conservation along labels.** If Q, V satisfy the transport identity on the slab and
  X solves `X' = V(tau, X)`, then `tau |-> Q tau (X tau)` has derivative 0: the enclosed charge of a
  label is constant. This is the content of "conserved enclosed charge" and it must be a theorem,
  not a restatement (two-variable chain rule, class regularity = C^1 joint continuity of the
  partials, the same class clause H1 carries).
- **A3 the surface law.** `d/dtau Q(tau,U(tau)) = 4 pi U^2 N(U) (Udot - V(U)) + J0` with
  `J0 = 4 pi eps^2 (N V)(eps)`; on a comoving surface (`Udot = V(U)`) it is `J0`, and with zero
  centre current it is 0 exactly; at the member's slice (V = 0, Udot = 0) it is 0 exactly.
- **A4 the constraint in u.** `C_uu - 2 C_u/u = f` has, for every continuous f and every Cauchy data
  `(C(u1), C_u(u1))`, exactly one C^2 solution, with the explicit Green kernel
  `C_u u = u^2 (d1 + int_{u1}^{u} s^{-2} f s ds)`, `C u = c1 + int_{u1}^{u} C_u`. This shows the
  constraint contributes no existence obstruction of its own (it is an ODE in u, not a BVP
  solvability condition).
- **A5 the s<->u dictionary and H3 at every tau.** The refined constraint at u = 1-s is exactly the
  certificate's H3 for `s |-> C tau (1-s)`, and the signed law is exactly H2 with
  `p s = (Q-C)/(x^2 (1-s)^2)`.
- **A6 the certificate at every tau.** For every tau in the continuation, the structural rows
  (H1-actual from A4/A5, H2 from the signed law, H3 from A5) are supplied by the moving equations;
  the data rows (H4a, H4b, H4c, H5b, H6) are per-tau hypotheses, printed. Then
  `99/100 <= f tau` by `Astra63.Bridge.spherical`, consumed as handed off, for every tau.
- **W1 a non-vacuity witness with genuine motion.** An explicit subclass of the refined def with
  `V(tau,.) != 0` for tau > 0 and exact rational data, certified in Lean. The frozen candidate is
  the zero-polarization cubic class `Q = C = -1 + B u^3`, `V = alpha u`, `(alpha,B)` solving
  `alpha' = -(alpha^2+B)`, `B' = -3 alpha B`; if it fails, the lane prints why and tries exactly one
  other explicit class, and reports either way.
- **W2 the printed def's status.** Either a witness of the printed def or a Lean theorem that no
  zero-polarization family with a nonzero charge gradient satisfies it (the sharpest form of D1).

## 4 · The one named step, if existence for the member's data is not proved

`ShortTimeCoupledSolution`, printed verbatim in REPORT.md: for the member's slice data
(Qm, Cm) — Cm of class C^2 on [u1,u2], `|pm| < 1`, and the certificate's data rows at tau = 0 —
there are `eps > 0` and jointly C^1 fields Q, V, C on `[0,eps) x [u1,u2]` solving M1-M4 in the
refined u-form with `Q(0,.) = Qm`, `V(0,.) = 0`, `C(0,.) = Cm`. It must be strictly stronger than
the refined def (so that the def follows from it in Lean) and it must be the ONLY unproved statement
the lane uses.

## 5 · Words, and their exact triggers

| word | trigger |
|---|---|
| **CONTINUATION PROVED (scope)** | the refined def is proved for the member's slice data (the six stored cells, P != 0). Nothing weaker earns this word. |
| **PROVED MODULO one named step (exact)** | A1-A6 and W1-W2 proved, and the member's existence reduced to exactly one named statement (`ShortTimeCoupledSolution`), printed verbatim. |
| **OPEN (exact step)** | any of A1-A6 unproved; the failing statement is named. |
| **STATEMENT FALSE** | the printed or the refined def is refuted (e.g. a Lean theorem that the frozen class is empty). |

A negative result is a deliverable. No gate word is written or changed by this lane.

## 6 · Thresholds, controls, failure rules

- **T1 build.** From source into an empty folder OUTSIDE the repository, the record lake build folder
  OFF `LEAN_PATH`; Lean 4.34.0-rc2 (6a10ac8c22beadecabdbb0919c2b50214762f91d), Mathlib
  85e3a25e006c. Axioms exactly `[propext, Classical.choice, Quot.sound]`, non-standard 0, zero
  sorry/admit; `#print axioms` over every theorem under the lane namespace; peak RSS reported.
- **T2 twins.** Every twin must FAIL on content: non-zero exit with an error inside the twin file.
  Every control must COMPILE. Frozen twin classes: (a) transport theorem with the velocity sign
  flipped; (b) the printed `+2` restored inside a theorem that needs `-2`; (c) surface law with `J0`
  dropped while the centre current is nonzero; (d) the witness with `B' = +3 alpha B`; (e) the cap
  `|p| < 1` dropped from the certificate composition. Each control is its twin with the mutation
  undone.
- **T3 no hidden axiom.** Any `def : Prop` the lane prints is never an axiom; nothing except the
  final implication theorem may depend on it, and the axiom audit shows it.
- **T4 numbers.** Only exact rational numbers inside Lean. The record's stored numbers are cited
  read-only with commit pins and are not recomputed into the record. No fabricated number.
- **T5 footings.** Canonical and alt reported separately, never pooled, never averaged. Every
  theorem of this lane is dimensionless (eta, b, x, Q, C, p, tau only); no a0 enters a Lean
  statement, and the report says so. The witness uses exact rationals, not a footing value.
- **F1** if A1-A6 do not all compile: word OPEN (exact step), failing statement named.
- **F2** if the printed def is unsatisfiable where the refined def is satisfiable, that is a finding
  about the printed text (D-item); it does not move the lane word for the refined def.
- **F3** a twin that passes means the criteria were wrong; DEPARTURES.md must say so.
- **F4** any unproved Lean step other than the single named step changes the word to
  PROVED MODULO `<that step>`; never PROVED.

## 7 · Deliverables

`FROZEN_CRITERIA.md` (this file, committed ALONE first), `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`,
`QW5Chain5.lean` (and, if the build splits, one further lane module), `build_qw5c5.py`,
`qw5c5_lean.out`, `qw5c5_axioms.out`, `qw5c5_twins.out`, `QW5_CHAIN5_results.json`,
`twins/*.lean`, `twins/controls/*.lean`. `_scratch/` stays untracked.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
