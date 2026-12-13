# Codex hints absorbed — 2026-12-12 (wave 5)

Codex landed commit a1c1173e52 ("Close the H1–H6 Lean implication, separate the
spherical radius factor and assess Qwen wave 4") with four new record files in
astra_63_push/. This note records what they say and how wave 5 is re-aimed. The
record files are read-only here; all wave-5 work stays in qwen_4_push.

## What landed

- **astra_63_push/Bridge.lean** — PROVES the H1–H6 -> Unheld.snapshot -> f >= 99/100
  implication. Declarations: `fromRadial` (where H2 is needed only at s = 0),
  `frozen` (literal frozen H2), `spherical` (physical H2 with u^2). Scope: outer
  edge, muR >= 200, stated bounds; it does NOT establish that any observed object
  satisfies the physical premises.
- **astra_63_push/check_bridge.sh** — fresh warnings-as-errors build in an isolated
  obj dir; twins `Sign` ((1-|p|) -> (1+|p|)) and `Planar` (dropped 2*deriv C/(1-s))
  must FAIL on content; replays the Qwen covariant lift control + sign/2over/flux/
  measure mutations.
- **astra_63_push/bridge_examples.py** — exact nonvacuity examples: b = 200,
  x = 112, q = 118, p = 1/(1+b^2 x^2); frozen C = q + u^2/2, spherical
  C = q + u^3 - u^4/4; each fails the OTHER's interior identity at u = 24/25.
- **astra_63_push/WAVE4_CLOSE.md** — assessment of wave 4. Gate tally unchanged:
  10 passes / 4 failures / 2 undecided / 1 scoped no-go; literal 17/17 unavailable
  on current scoring rules; even the favorable Newton outcome retires G2.

## H2 correction (carry into every use)

Frozen H2 `p x^2 = Q - C` omits u^2 for p = K P_r / a0; the local radius is x u.
Moving.lean already uses `p x^2 u^2 = Q - C`. Both coincide at s = 0. Do NOT
combine both interior identities away from s = 0 — that forces zero polarization.

## Consequences for wave 5

- **QW5_MOVING_BRIDGE re-scoped**: premises -> certificate is closed by codex; the
  remaining CLOSURE step-4 gap is the OTHER direction (moving solution -> premises).
  The lane also independently audits Bridge.lean (rebuild, axioms, twins, examples).
- **QW5_FORMATION_CONT is the G0b blocker** per codex: convergence-or-repair of the
  boundary model comes first; any continuation must be re-scored through the signed
  delivery (0.08570 canonical / 0.07770 alt against 1), each footing separately;
  conservation and target on each footing; a new law needs its own grade.
- **QW5_VERIFY_LEAN_B** extends its audit to astra_63_push/Bridge.lean.
- **New lane QW5_CARRIER_DYN**: G11a/G13a need a dynamically produced profile with
  matched donors — the carrier-first repair passed positivity and endpoint tests in
  30/30 cells but failed the held equation in all 30, and polarization supplies no
  independent free multiplier; the six fitted scores stay as controls.
- **G10c**: stop retrying that join (codex; matches QW4_A4_HUD_JOIN — the catalogues
  are disjoint and 8 matches < the preregistered 46).

Termination line: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED;
footings never pooled; adopts nothing; changes no gate word.
