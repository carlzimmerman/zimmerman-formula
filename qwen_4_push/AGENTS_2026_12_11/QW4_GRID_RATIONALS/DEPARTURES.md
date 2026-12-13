# QW4_GRID_RATIONALS — DEPARTURES (wave 2026-12-11)

Deviations from the frozen criteria or the handoff wording, each with its reason and
its consequence. Nothing here was silently relaxed; a twin that had PASSED on planted
content would have been reported here as "criteria wrong" — none did (both were caught
in all six cases; see REPORT.md sec 5).

D1 — "Derivative-sign premise" operationalized for T2 (planted high outer mass jump).
The task says a planted high outer mass jump must fail THE DERIVATIVE-SIGN PREMISE. A
measure-zero shell deposited just inside R does not change the smooth profile's pointwise
derivative anywhere on [0.96R, R], so the certified POINTWISE bound K4 (L > 0, computed
from the grid parameters t, X, xs, mt, xta via y/(1+y)^2) stays positive under T2 by
construction. What the certificate actually CONSUMES as the derivative-sign input is the
discrete annulus statement: q = Q(0.96R) lower-bounds Q throughout [0.96R, R] (the hmin
hypothesis of Unheld.snapshot), whose numerical shadow is 0 <= T(R) - T(0.96R), plus the
gap budget T(R)-T(0.96R) <= 104/100 that feeds hgap and the retention comparison. T2 is
therefore frozen against check K9 (the increment-and-budget pair), and BOTH numbers are
printed per case: the pointwise bound L (unchanged, positive) and the planted gap
(1.044...-1.078..., over budget). This reading was pre-announced in FROZEN_CRITERIA.md
sec 7 ("NOTE FOR DEPARTURES.md") before any mutant was run, so it is a frozen
operationalization, not a post-hoc relocation of the goalposts. If the parent reads the
task as demanding a pointwise-derivative violation instead, the honest statement is:
a measure-zero mass jump CANNOT violate a pointwise derivative sign; violating K4 would
require changing the profile's parameters (t < 0 or xs, mt, X <= 0), which is a different
planting than "outer mass jump" and was not run.

D2 — Exit-code polarity for mutants. FROZEN_CRITERIA.md sec 7 freezes: a mutant run
exits NONZERO precisely because the planted premise fails (that nonzero exit is the
evidence). run_lane.sh therefore treats exit 2 (= CAUGHT) as the passing outcome for T1/T2
and reserves exit 4 for "twin passed on planted content = criteria wrong". This polarity
is the opposite of a naive "script success = exit 0" reading and is stated here so no
parent misreads the captures. The internal mutant runs inside the C1 certification keep
the ordinary polarity (all_ok requires both mutants CAUGHT; exit 0 only then).

D3 — V3 tolerance kept at the frozen 1e-6, not tightened to the print resolution.
unheld.py prints f with 6 decimals; our exact rational f_worst differs from the printed
value by up to 4.4e-7 purely through their rounding. The frozen control tolerance is
1e-6; we did NOT tighten it to 5e-7 (which would fail on rounding alone, not on physics)
and did NOT loosen it. Deviations are printed per case so the parent can see the rounding
dominates.

D4 — Selftest tolerance made magnitude-aware for the libm comparison ONLY.
FROZEN_CRITERIA.md sec 7 (C2) froze "agrees with math.log / math.cosh within 1e-13
absolute". At exp(8.127) ~ 3384.6 the double ulp is ~4.5e-13, and libm's own error there
was measured independently (60-digit decimal reference): libm errs by 2.3e-12 while our
exact enclosure contains the true value with width 4.7e-37. A flat 1e-13 absolute test
against libm would therefore flag OUR CORRECT enclosure as bad. The selftest compares
with max(1e-13, 4e-15*|value|) — i.e., 1e-13 absolute wherever the magnitude allows it,
plus one double-ulp allowance where it does not — and the capture records an independent
decimal cross-check showing the enclosure is right and libm is the inaccurate party. The
enclosures themselves are unaffected: their correctness is proved by the series tail
bounds (< 2^-120 per call), not by the libm comparison, which is verification-only.

D5 — Peak-memory units. This host is macOS, where getrusage's ru_maxrss is reported in
BYTES, not KiB. The first draft printed 44560 "MiB" (a 43x overstatement); fixed to a
platform-aware conversion. Final reported figure: 47.1 MiB peak resident for the full
certification run (ru_maxrss raw value printed beside it so the parent can re-derive).

D6 — No Lean build in this lane. The wave brief's Lean-lane requirements (build from
source into an empty folder outside the repo, axiom audit, sorry scan) apply to lanes
that ADD Lean files. This lane adds NO Lean: the certificate chain Unheld.lean already
compiles in the record (check.sh, pin fbb4b0d5be) and this lane's deliverable is the
rational INPUT layer for it (CHAIN.md step 4's "replace floating inputs"). The Lean
instantiation of these six certificates is named OPEN in REPORT.md sec 6 rather than
silently skipped. Consequence: no peak-build-memory figure beyond the python run's, and
no new axioms to audit — the record's existing audit stands.

D7 — Robustness pass digit count. FROZEN_CRITERIA.md sec 3 froze the robustness
enclosure at 12 significant decimal digits. Kept as frozen. Note for the record: 12
digits is far tighter than any threshold slack (smallest slack +8.27e-4 on K11 vs
robust-width effects ~1e-10 relative), so the pass/fail verdicts are identical under
any digit count from 6 to 15; the choice of 12 is conventional, not load-bearing.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
