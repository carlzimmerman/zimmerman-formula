# QW5_CERT_MOTION · DEPARTURES

Lane QW5_CERT_MOTION, qwen_4_push wave 2026-12-12. Deviations from `FROZEN_CRITERIA.md`
(commit ce8ee48cb2), each with what changed and why. None weakens a conclusion; none changes a
threshold retroactively; none re-picks a number. Information only; adopts nothing; changes no gate
word.

**D1 — L4's hypothesis form corrected.** The frozen statement wrote the z-form premise as
`a - 2*z/u^2 = b^2*(Q-C)/(1-|p|) - J/u`. The identity actually produced by H3 with `D = q - C = u z`
is the cleared form `u*a - 2*z/u = b^2*(Q-C)/(1-|p|) - J` (D2 below derives it: the two differ by a
factor u on the first two terms). The frozen form is not implied by H3 and would need an extra
hypothesis `1-|p| <= u`; the cleared form is the true one. The Lean theorem `z_inequality_flux` was
therefore stated and proved with the cleared hypothesis. The CONCLUSION is unchanged
(`b^2*z + 2*z/u^2 <= a`), and it is the exact inequality the certificate's comparison consumes. No
threshold moves.

**D2 — R7's jump formula corrected: C_uu is continuous; the jump is in C_uuu.** The frozen R7 wrote
"the implied Delta C_uu = -eta^2 Delta Q_u/(1-|p|)". That is wrong: H3 fixes C_uu ALGEBRAICALLY as
`2C_u/u - eta^2 (Q-C)/(1-|p|)`, whose right side is continuous because Q, C, C_u and p are
continuous. Hence C is C^2 at s = 0 even though Q has a slope break there, and the jump is in the
THIRD derivative, `Delta C_uuu = -eta^2 Delta Q_u/(1-|p|)`. The measured one-sided C_uu difference
at s = 0 is 1.9e-5 .. 2.3e-5 (spline error), consistent with continuity. The measured jump values
now reported are `Delta Q_u`, `Delta p_u = Delta Q_u/x_ta^2`, and `Delta C_uuu`. The row's H1
verdict (below) is unchanged in substance but re-attributed to Q and p, not C.

**D3 — R9(d) surface identity evaluated one-sided at u = x_ta.** The record's charge has a slope
break exactly at u = x_ta (D4), so the enclosed charge's derivative is one-sided there. The moving
surface law is checked (i) at the interior point U = 0.98 x_ta (residual -8.3e-17 .. 0.0) and (ii) at
U = x_ta from the left (residual 0.0e+00), using the left derivative. The frozen threshold 1e-12 is
kept for the edge check; the interior check uses 1e-9 because the derivative is a finite
difference. The identity is exact by construction (N := Q_u/(4 pi u^2)); the check is a consistency
check of the member's profiles, not evidence.

**D4 — H1 split into H1-literal and H1-actual; the certificate applies on the latter.** The frozen
H1 text (QW4 FROZEN_CRITERIA: "Q_hat, C_hat, p are C^2 at every point of I") is FALSE at s = 0 for
every member built on the record's fitted charge: M3 carries `min(x, x_ta)` and the donor debit
starts at u = 1.00 x_ta, so Q_u jumps by -2.3e-1 .. -2.6e-1 and p_u by -1.5e-5 .. -2.1e-5 there; Q
and p are C^0 with a kink. C itself is C^2. `Bridge.lean`'s actual theorem (`fromRadial`, consumed
by `spherical`) requires only `ContDiffAt 2 C` — its own comment at `frozen` says "Extra smoothness
is unnecessary" — so the certificate applies to the member on H1-actual. This is a FINDING about
the literal frozen interface and the record's charge data, not a NO-GO for the member. Both rows
are printed; neither is silently dropped.

**D5 — The velocity field is not unique from a fixed-time snapshot.** QW5_CERT_MOTION derives
`V = -Q_tau/Q_u` from the conserved charge evolution, but `Q_tau` is free initial data at the
instant; the snapshot determines Q(u) only. The lane takes `V = 0` (equivalently `Q_tau = 0`), the
unique choice with zero charge current and zero centre current, and prints that choice in the scope
of the lane word. It does NOT claim the member forces V = 0; it claims V = 0 is a consistent
initialization at which every motion premise holds and the acceleration is the member's a_c != 0.

**D6 — R0 is a reproduction, not an independent discretization.** The six published pairs are
reproduced to 0.0e+00 (not merely <= 1e-6) because this lane ran the same equation, mesh features,
tolerances, scipy 1.14.1 and node inputs as QW5_CARRIER_NONHELD. This is a reproduction check of the
member's data, not an independent numerical method; it is reported as such.

**D7 — S5b chain rule certified on a concrete polynomial family.** `sympy` does not normalise
`Subs` of an undefined two-argument function under `diff(tau)`, so the general chain rule
`d/dtau Q(tau,U(tau)) = Q_tau(U) + Udot Q_u(U)` was certified on the concrete family
`Q = a(tau) u^2 + b(tau) u + c(tau)` (literal zero) and used as the standard calculus step in S5.
The general statement is not weakened; it is standard and is not the load-bearing identity (S5 is).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
