# QW5_SHORTTIME · FROZEN CRITERIA

Lane QW5_SHORTTIME, qwen_4_push wave 2026-12-12. Committed ALONE, before any script, number, Lean
file or build output exists in this folder. Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled: canonical a0 = 9.3603e-11 m/s^2,
alt a0 = 1.1312e-10 m/s^2. P14 and P16 are postulates pending screen selection.

## 0 · The frozen question

`ShortTimeCoupledSolution` is the ONE named step left by lane QW5_CHAIN5 (commit `c0e4fda0f3`,
criteria `343038b039`). Its own text, carried here unchanged:

> for the member's slice data `(Qm, Cm)` — `Cm` of class `C^2` on `[u1,u2]`, `|pm| < 1`, and the
> certificate's data rows at tau = 0 — there are `eps > 0` and jointly `C^1` fields `Q`, `V`, `C` on
> `[0,eps) x [u1,u2]` solving THEORY.md's M1-M4 in the refined u-form with `Q(0,.) = Qm`,
> `V(0,.) = 0`, `C(0,.) = Cm`.

As a Lean `def : Prop` (QW5_CHAIN5 `QW5Chain5Core.lean`, never an axiom):

```
def ShortTimeCoupledSolution (Qm Cm : R -> R) (eta u1 u2 : R) : Prop :=
  exists eps : R, 0 < eps and exists Q V C : R -> R -> R,
    MovingFields eps Qm eta u1 u2 Q V C and
    (forall u in Icc u1 u2, C 0 u = Cm u) and
    (forall tau in Ico 0 eps, forall u in Icc u1 u2,
      ContinuousAt (fun p : R x R => deriv (Q tau) p.2) (tau, u) and
      ContinuousAt (fun p : R x R => deriv (V tau) p.2) (tau, u) and
      ContinuousAt (fun p : R x R => deriv (C tau) p.2) (tau, u))
```

`MovingFields` is the refined u-form of M1-M4 (QW5_CHAIN5, departure D1 of that lane — `-2 C_u/u`,
the sign of THEORY.md's own M4 and of `Bridge.lean`'s H3):

```
(E1) Q_tau + V Q_u = 0                                        (transport of the enclosed charge)
(E2) V_tau + V V_u = p/(1-|p|) - (1+Q)/u^2,  p = (Q-C)/u^2    (force law, M2 in u)
(E4) C_uu - 2 C_u/u = -eta^2 (Q-C)/(1-|p|)                    (M4 in u)
(cap) |p| < 1
```

Frozen question, verbatim: **does `ShortTimeCoupledSolution Qm Cm eta u1 u2` hold for the member's
slice data, and if not, what is the exact minimal printed hypothesis set that implies it?**

## 1 · The three allowed outcomes, and their decision rules

The lane word is exactly ONE of the three below. Each is defined by a mechanical test that is applied
AFTER the run, on the committed artifacts only.

**S — SHORTTIME PROVED (scope: <printed data class>).** Awarded iff a Lean theorem in this lane has
statement `ShortTimeCoupledSolution Qm Cm eta u1 u2` for the frozen member's data (or for a printed
subclass S of it, with S printed and the member's membership in S decided by a shipped script), the
proof carries NO analytic hypothesis outside the printed class definition, the axioms are exactly
`[propext, Classical.choice, Quot.sound]`, there is no `sorry`, and the build is OK.

**R — REDUCED TO A STANDARD PDE THEOREM (exact hypotheses printed).** Awarded iff a Lean theorem in
this lane has statement
`ShortTimeCoupledSolution Qm Cm eta u1 u2` CONDITIONAL on a printed hypothesis bundle H, where
  (R1) every clause of H is printed verbatim in `REPORT.md` section "exact hypotheses" and in the
       Lean source, as a named `Prop` (never an axiom);
  (R2) the number of clauses of H is at most 4, and each clause is a standard-analysis statement of
       one of these three kinds only: (i) a Lipschitz/bound clause on a named norm, (ii) an
       existence+regularity clause for a named u-ODE or τ-ODE, (iii) a positivity/cap clause;
  (R3) every numeric constant appearing in H is measured at the member's data by a shipped script,
       and the resulting `eps = T*` is POSITIVE (printed to 3 significant digits), with a grid
       convergence check (two grids) at the frozen threshold of section 2;
  (R4) the bundle H is not the conclusion in disguise: H contains no clause that quantifies over the
       fields `Q`, `V`, `C` of the conclusion.

**O — OPEN (exact missing estimate).** Awarded iff no theorem of the form S or R is obtained; then
the report must print the exact estimate that is missing, as a formula with its constants, and the
reason it is not available.

A lane that obtains S or R may ALSO report an O — e.g. R for the member's data and a sharper
sub-case proved outright. The single word in section 0 of REPORT.md is the strongest test passed.

## 2 · Frozen numeric protocol and thresholds

Member data. `Qm` and `Cm` are the record's own annulus member of QW5_CARRIER_NONHELD /
QW5_CERT_MOTION: eta = mu_bench * r_M with mu_bench = 198/Mpc, the charge of the record's fitted
profile (`compensated_results.json`, log10 M_b = 10.75, z = 0.3, variant `c` — the record's own
variant, not a fitted score), and `Cm` the solution of `C_uu - 2 C_u/u = -eta^2 (Q-C)/(1-|p|)` with
`C(u1) = C(u2) = 0` on the annulus `[0.12 x_ta, 3.5 x_ta]`. Both footings are computed and reported
SEPARATELY; nothing is pooled, averaged or mixed. The two fitted scores (`m`, `p`) stay controls and
are never the reported number.

Frozen protocol.
- N1 · The measured slice-map Lipschitz constant `Ls` (the named norm: sup over u of
  `max(|dC|, |dC_u|)` on the annulus, per unit sup norm of `max(|dQ|, |dQ_u|)`) is measured on the
  ball `||(dQ, dQ_u)|| <= a_Q` with `a_Q = 0.05 max(|Qm|,1)` by three independent perturbations
  (a bump, a linear ramp, a cosine), each solved by the same BVP solver; the reported `Ls` is the max
  over the three.
- N2 · The bound `M` of the method-of-lines vector field on the ball is measured as the max over u of
  the two components of `F` at the member's data.
- N3 · `T* = min(a/(2M), 1/(2L))` with `a` the ball radius of the Picard theorem, `L` the total
  Lipschitz constant of `F` (slice map + algebraic force terms, the printed formula of the Lean
  module). POSITIVE `T*` is the pass condition; its magnitude is reported, not tuned.
- N4 · Grid convergence: every measured constant is computed on two meshes (n = 2400 and n = 4800
  intervals in u); the relative difference must be `<= 5e-3`, else the number is reported as
  NOT CONVERGED and cannot be used in R3.
- N5 · The method-of-lines integration of the coupled system is run over `[0, T*/2]` and `[0, T*]`
  with a stiff integrator at `rtol = 1e-10`, `atol = 1e-12`; the printed residuals are the
  scaled sup norms of (E1), (E2), (E4) and the cap at the two ends, each normalized by the natural
  scale `eta^2`, `1/u1^2`, `eta^2` and 1 respectively. PASS threshold: every scaled residual
  `<= 1e-6` and `max|p| <= 0.5` (the frozen cap margin; the member's static max is 0.0794).
- N6 · The certificate must hold along the continuation at the three sampled tau: `f >= 99/100`
  computed by the record's own definition
  `f = 1 - (Q-C)/(T (1-|p|))` at `s = 0`, i.e. `u = x_ta`, with `T = 1+Q`. Any `f < 99/100` is
  reported as a FAIL of the continuation's usefulness, not hidden (the short-time theorem does not
  require it; the record's certificate does).
- N7 · A static control: at `tau = 0` the shipped script must reproduce the lane's own frozen
  numbers for the member (C(x_ta) = 118.899446 canonical, 0.950967 two-radius ratio, |p| <= 0.079432)
  to `<= 1e-6` relative; a miss is a STOP RERUN and is reported as such.
- N8 · No network, no fabricated number, every number printed with its source file.

## 3 · Frozen Lean protocol

- Toolchain Lean 4.34.0-rc2, Mathlib `85e3a25e006c`. Build from source ONE process at a time,
  `nice -n 10`, `-DwarningAsError=true`, into an EMPTY folder OUTSIDE the repository, with the
  record's own lake build folder removed from `LEAN_PATH` (pattern of
  `closure_2026_12_11/SLP1_radial_slip/build_slp1.py`, repo depth `LANE/../../..`).
- Every theorem under the lane namespace audited by a Lean command that walks the environment;
  axioms exactly `[propext, Classical.choice, Quot.sound]`, non-standard 0, `sorry`/`admit` 0,
  warnings 0. Record anchors (SHA-256 of every record source in the import closure) unchanged
  before = after. Peak child RSS reported in MB.
- The run ends with the line `QW5_SHORTTIME BUILD OK` only if all of the above hold.
- A `def : Prop` is never an axiom: the named step and every hypothesis clause are `def`s, and the
  only theorems that depend on a hypothesis bundle are implications FROM it.

## 4 · Twins and controls (frozen list, 4 and 4)

Each twin is a Lean file that states a FALSE variant of one lane theorem; each must FAIL to compile
with an error INSIDE the twin file (not an import error). Each control is the same file with the
mutation undone and must COMPILE with exit 0. A twin that PASSES means the criteria were wrong and
must be reported in `DEPARTURES.md` (it is not a pass of the lane).

- T1 · Green-kernel sign: the constraint's carrier term with the printed `+ 2 C_u/u` (QW5_CHAIN5 D1)
  in place of the refined `- 2 C_u/u`; the twin asserts the resulting kernel formula at a point where
  it is false.
- T2 · Label transport dropped: the charge conservation along labels asserted with `Q_tau = 0`
  instead of `Q_tau = -V Q_u`; the twin asserts charge conservation under the dropped term.
- T3 · Picard over-reach: the abstract short-time theorem claimed with `T = 2/L` (violating the
  frozen `2 L T <= 1`), for a named concrete linear field where the iterate diverges.
- T4 · Characteristic reduction with the relative-motion term dropped (the surface law with
  `Udot - V` replaced by `Udot`); the twin asserts the dropped-term identity.
- Controls C1-C4: T1-T4 with the mutation undone (must compile).

## 5 · Failure rules (first kill)

1. A twin that passes, a control that fails to compile, a non-standard axiom, a `sorry`, a warning, a
   changed record anchor, or a failed build: the run is a FAIL and is reported as such.
2. A number that cannot be reproduced by the committed script is withdrawn, and the withdrawal is a
   `DEPARTURES.md` entry with the number named.
3. A hypothesis clause discovered during the run that is not in section 1's allowed kinds is a
   DEPARTURE (documented), and if it changes the word it is re-issued with the narrower scope.
4. If the numeric constants do not converge under N4, the lane word cannot be R with those numbers;
   it becomes O (with the missing estimate named) or R with the convergent numbers only.

## 6 · The words this lane will use

Exactly one of, in this spelling:
`SHORTTIME PROVED (scope: <printed data class>)` /
`REDUCED TO A STANDARD PDE THEOREM (exact hypotheses printed)` /
`OPEN (exact missing estimate)`.
Supporting words, only where earned: `PROVED (scope)`, `PROVED MODULO <named step>`,
`MEASURED (method, grid)`, `NOT CONVERGED`, `STOP RERUN`, `FAIL as frozen`.

Nothing here adopts a rule, changes a gate word, or touches kappa = 1/2, the share 5.41 or L*.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
