# QW5_CHAIN5 · DEPARTURES

Lane QW5_CHAIN5, qwen_4_push wave 2026-12-12. Information only; adopts nothing; changes no gate
word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.

D-items are departures from the frozen text, the frozen criteria, or the record's stated class.
Each is stated with its exact Lean evidence or its exact reason.

## D1 · The printed `LocalMovingContinuation` has the sign of the carrier term wrong

The text QW5_CERT_MOTION section 5 printed (and `QW5CertMotion.lean` carries) is

    deriv (deriv (C tau)) u + 2 * deriv (C tau) u / u = -eta^2 (Q-C)/(1-|p|)   (printed)

the u-form of THEORY.md's M4, `C_rr - 2 C_r/r = -mu^2 (Q-C)/(1-|p|)` with `r = r_M u`, is

    C_uu - 2 C_u/u = -eta^2 (Q-C)/(1-|p|)                                      (refined)

and the s-form H3 in `astra_63_push/Bridge.lean` (`C_ss + 2 C_s/(1-s) = -b^2 (Q-C)/(1-|p|)`) maps to
the refined form, not the printed one: with `s = 1 - u`, `C_ss = C_uu`, `C_s = -C_u`, `1-s = u`.
The printed `+2` is therefore the s-form's `+2 C_s/(1-s)` with the sign of that term flipped in
transcription.

Evidence (all in this lane):

- `printed_constraint_fails_zeropolarization` and `refined_constraint_holds_zeropolarization`: on the
  cubic zero-polarization family `C = Q = A + B u^3` the refined residual is `0` and the printed
  residual is `12 B u`, which is nonzero for `B, u != 0`. sympy `QW5C5_SYMBOLIC.out` S1a/S1b.
- `h3_at_s` + `deriv_reflect`/`deriv2_reflect`: the refined constraint at `u = x (1-s)` IS H3 at `s`
  (sympy S3a residual `0`).
- Twin T2 restores the printed `+2` inside a theorem that needs `-2`; it FAILS on content.
- `exists_printed_continuation_const` shows the printed statement is still satisfiable (on the
  constant `-1` fields), so the printed text is not FALSE — it is inconsistent with the record's own
  M4 on the cubic family.

Consequence: the lane freezes BOTH defs; `LocalMovingContinuationPrinted` is carried unchanged and
nothing depends on it; every theorem uses the refined def. This is a finding about the printed text,
not about the physics, and it moves no gate word. F2 of the frozen criteria applies.

## D2 · The carrier's class regularity is carried globally in u

`certificate_at_tau` and `certificate_on_continuation` require `ContDiff ℝ 2 (C tau)` on ALL of ℝ
(hence on the annulus), one step stronger than the record's H1 (`ContDiffAt ℝ 2 C` on
`I = [0,1/25]`). The reason is formal: `deriv_reflect`/`deriv2_reflect` build the reflected
derivative identity by `funext` over all `y`, so they consume differentiability everywhere. The row
is still the record's own CLASS-REGULARITY row (QW5_MOVING_BRIDGE premise typology), not a new
physical assumption, and it is printed in the theorem statement. A C²-on-the-annulus version would
need the reflection lemmas restated with local differentiability; not done here.

## D3 · The certificate's data rows are per-tau hypotheses, not derived

A6 supplies H1, H2, H3 at every tau from the moving equations. H4a (`q <= Q`), H4b (`C` antitone in
s), H4c (`C(1/25) >= 0`), H5b (the numeric grid bounds) and H6 (the definition of `f`) are carried
per tau and printed in `certificate_on_continuation` / `exists_certified_on_continuation`. Their
persistence in tau is NOT proved: it would be a continuity-plus-margin argument at tau = 0 (the
nonvacuity margins are read-only numbers of QW5_CERT_MOTION: gap `T-1-q` = 0.9940..1.0278 vs 1.04,
`C(0.96 x_ta)` = 117.942..118.010 vs 0, `q <= Q` with equality at the inner edge). The report says
"the certificate applies at every tau at which the data rows hold"; it does not claim the rows hold
for all tau.

## D4 · A4's existence half needs a source continuous at every positive u

`constraint_exists` takes `∀ u, 0 < u → ContinuousAt f u` — an extension of the annulus data off the
annulus, since the Green construction integrates from `u1` to any `u > 0`. This is why A4 is an
ILLUSTRATION that the constraint block has no solvability obstruction, not a step of the coupled
proof. On the annulus itself the representation (`constraint_green`) needs only
`u ∈ Icc u1 u2`.

## D5 · The non-vacuity witness is at P == 0, not in the member's P != 0 class

`exists_moving_continuation` and `witness_is_moving` inhabit the refined statement with the cubic
zero-polarization class (`p = (Q-C)/u^2 = 0` exactly). That is the boundary of the task's target
class ("the moving spherical P != 0 solution"). The witness proves (i) the statement form is
satisfiable, (ii) a genuinely moving, non-held continuation exists on a nonempty subclass
(`V_tau(0,u) = -B0 u != 0`), and (iii) the zero-polarization family is exactly the class on which
the PRINTED constraint fails (D1). It does NOT prove the member's `P != 0` continuation, which is the
named step. The lane word reflects this: PROVED MODULO one named step, never CONTINUATION PROVED.

## D6 · The Picard–Lindelöf constants are hand-derived bounds

`a = 2 B0`, `K = 19 B0 + 1`, `L = 22 B0^2 + 3 B0`, `T = B0 / L` are chosen so that
`L * T = B0 <= a` and the ball estimates close (`cubicField_bounds`, `cubicField_lipschitz`,
`cubicField_norm_le`). They are not optimized; `T` is small (e.g. `B0 = 1` gives `T = 1/25`) but
strictly positive for every `B0 > 0`, which is all the frozen statement asks (`eps > 0`). No number
is claimed to be physical.

## D7 · sympy S7 is a remark, not a computation

The Green kernel is verified in Lean (`constraint_green`, `constraint_exists`). sympy's S7 line
records what the kernel IS; the symbolic check that makes it a theorem is S4
(`(C_u/u^2)' = f/u^2`), which sympy reduces to `0`. No sympy claim is used as evidence for a Lean
theorem.

## D8 · The algebraic core carries the C^1 class clause for the chain rule

`bivariate_hasDerivAt`, and therefore `charge_conserved_on_labels` and `surface_law`, require the two
partial derivatives everywhere and their JOINT continuity at the point — the C^1 clause the record's
H1 also carries. Pointwise `HasDerivAt` data alone (what the frozen def literally states) is not
enough for a chain rule; the lane prints the stronger class rather than hiding an assumption. This is
a regularity clause, not a physical premise, and it is the same clause the record already carries.

## D9 · No twin passed; no criterion was wrong

All five twins fail on content and all five controls compile (`qw5c5_twins.out`). No frozen criterion
had to be relaxed. No number was fabricated; no physical constant was computed.

## D10 · Frozen twin class (c) is implemented as the relative-motion term, not as J0

FROZEN_CRITERIA section 6 froze twin (c) as "surface law with `J0` dropped while the centre current
is nonzero". The lane's A3 states the surface law WITHOUT a `J0` term
(`d/dtau Q(tau,U) = 4 pi U^2 N (Udot - V(U))`), because `J0` is the boundary/centre term of QW4 B8
and is zero for a regular centre; the content a mutation can remove is therefore the surface's
relative motion `-V(U)`. Twin T3 drops `-V(U)` (claiming `4 pi U^2 N Udot` from the same
hypotheses) and fails on content; its control is the real law. The frozen intent — a surface-law
mutation that only correct relative-motion bookkeeping can survive — is preserved; the literal `J0`
wording is not. No twin passed, so no criterion was wrong (F3 not triggered).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
