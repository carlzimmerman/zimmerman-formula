# QW4_SLIP_LIFT — DEPARTURES

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and
L* FITTED. Footings never pooled (this lane has no footing number).

- **D1 (Lean scope of O1).** FROZEN O1 asked for the four slot partials of `SLP1.Dbulk` as Lean derivative
  lemmas. They are NOT Lean-proved here. The closed forms `Dn`, `Dn1`, `Drr`, `Dr1` are stated in
  `QW4LIFT_Defs.lean` and proved exact against the density by computer algebra (K2: 0.0 deviation at 40
  rational jet points, every slot); the four `HasDerivAt` identifications were dropped at the build budget
  after the Lean chain-rule proofs repeatedly failed on the record's `Abs`/`log` slots. The Lean statements of
  `QW4LIFT_Order.lean` are about the closed forms, and the word for O1 is PROVED MODULO this identification
  (computer algebra, exact). Named OPEN for the next Lean lane.
- **D2 (Lean scope of O2/O5/O6).** `EN_zero`, `ER_zero` (the N- and R-slot residuals vanish at `eps = 0`), the
  full mass-sector order statement (`mu_orders`: order 2 in the density and in the `a`, `rr` partials) and the
  law sector's order-2 bounds are NOT Lean-proved. They are exact computer algebra (K3a for the zeroth order in
  all three slots; K4 for the sector orders). The A-slot counterparts `EA_zero`, `EA_first` ARE Lean-proved,
  as are `lam_orders`, `lam_first`, `mu_first`, `law_n1_order`, `law_n1_first`, `mu_rescale`.
- **D3 (`mu_rescale` hypothesis).** The identity `(M^2/eps)(1/(1+eps*Phi) - 1)^2 = eps M^2 Phi^2/(1+eps*Phi)^2`
  is proved under `eps != 0` AND `1 + eps*Phi != 0`. The second is needed: Lean's division is total with junk
  value 0 at a zero denominator, and the identity is false at `1 + eps*Phi = 0` under that convention. The
  frozen statement did not list it; it is added as a hypothesis, not as a change of content (the physical
  regime has `1 + eps*Phi > 0`).
- **D4 (lift scope).** The lift is proved on the record's *reduced* static density `SLP1.Dbulk` (SLP1's own
  object). The identification of that reduced density with HIL1's 4-D chart density is SLP1's open step (ii);
  it is cited (sibling lane QW4_CHART_DENSITY owns it) and not claimed. The variation class `Avar` is smooth
  (`ContDiff ℝ ∞`) with support in a compact `Kc ⊆ U`, as frozen.
- **D5 (hypothesis-set witness for L4/L5).** The positivity hypotheses `0 < ∫ t, chi t` and
  `0 < ∫ θ, η θ * sin θ` of `lift_pointwise` / `lift_iff` are satisfiable — `chi` and `eta` = the indicator of
  a non-degenerate interval make the integrals the interval's length and `∫ θ, sin θ` over `(0, π)` = 2 — but
  that witness is documented in REPORT.md by hand, not Lean-proved. The theorems are conditional on the
  hypotheses, so nothing is vacuous.
- **D6 (twin style).** T3 and T4 are stated as the false arithmetic claims that the mutations produce (a
  transplanted first-order coefficient; a zero law-flux coefficient) rather than as line-by-line copies of a
  lane theorem, because the theorems they mutate (`mu_orders`, `law_n1_order`) are Lean statements about
  closed forms whose A-slot component is the exact factorisation cited in the control. Each twin fails with an
  error in the twin file; each control cites the corresponding true statement. Disclosed under the house rule
  (a twin that passes would mean the criteria were wrong).

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes
no gate word.
