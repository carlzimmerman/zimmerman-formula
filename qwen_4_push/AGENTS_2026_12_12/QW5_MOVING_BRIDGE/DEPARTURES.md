# QW5_MOVING_BRIDGE — DEPARTURES (D1..D8)

Lane QW5_MOVING_BRIDGE, qwen_4_push wave 2026-12-12. FROZEN_CRITERIA.md commit 314a6dc89e.
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Footings never pooled.

## D1 — Mid-lane re-scope, recorded in the criteria before any work

The lane was dispatched (WAVE5.md) to state and prove H1-H6 -> Astra63.Unheld.snapshot. While the
criteria were being written, astra_63_push/Bridge.lean landed (commit a1c1173e52) proving that
implication. The parent re-aimed the lane by direct message: do not re-prove that direction; audit
Bridge.lean independently and attack the reverse direction (solution -> premises). The re-aim is
written into FROZEN_CRITERIA.md section 0, which was committed ALONE (314a6dc89e) before any
script, Lean file, capture or number existed in this folder. The frozen word set of that commit
was accordingly PREMISES DERIVED (scope) / PREMISES = NAMED OBLIGATIONS (exact) / NO-GO plus
BRIDGE INDEPENDENTLY VERIFIED / DISCREPANCIES. No criterion was edited after the commit.

## D2 — The H2 normalization correction: carried, proved, and enforced as a typing rule

The frozen H2 `p x^2 = Q-C` omits u^2 for p = K P_r/a0: the local radius is xu, so the physical
interior law is `p x^2 u^2 = Q-C` (Astra's `hP` in Moving.lean). The two agree exactly at s = 0.
This lane (i) states both forms separately, (ii) proves `QW5.h2_edge` (they are the same instance
at u = 1) and `QW5.h2_exclusive` (both interior identities at a point with s != 0 and x != 0 force
p = 0), and (iii) enforces the discipline: no theorem of this lane contains both interior
identities on a set where u != 1; the only joint appearance is `h2_exclusive`, whose conclusion is
p = 0. `Astra63.Bridge.frozen` (frozen normalization) and `.spherical` (physical normalization)
are audited as two separate interfaces; `fromRadial` consumes H2 only at s = 0, which is why a
physical solution can satisfy it.

## D3 — This lane's own exact recomputation initially evaluated T at the wrong radius

The first version of the exact recomputation inside `qw5_audit_bridge.py` computed T = Q(24/25)+1
instead of Q(1)+1 (bridge_examples: `T = Q.subs(u,1)+1`). It printed frozen T = 119.460825 where
bridge_examples prints 119920665327/1003520002. The disagreement was traced to this lane's own
script, fixed, and the audit rerun before anything was committed; the committed
`qw5_bridge_exact.out` agrees with bridge_examples **fraction-for-fraction** (frozen
T = 119920665327/1003520002, f = 2398412804779999/2398413306540000; spherical
T = 240343090655/2007040004, f = 2403430404789999/2403430906550000). No number in any committed
file came from the wrong version. Recorded because a number that changed mid-lane is exactly the
kind of thing the record must be able to audit.

## D4 — The Lean witness for the composed chain is the constant model (p == 0)

`QW5.witness_solution_to_infall` certifies that the premise set of `solution_to_infall` is
satisfiable, but its model is degenerate in the polarization (C = Q = 118, rho = 0, p = 0, f = 1).
The NONZERO-polarization model (p = 1/501760001, positive density, T = 119.750025,
f = 0.99999979) is the bridge_examples spherical family, certified in exact rational arithmetic by
`qw5_audit_bridge.py` — **not in Lean**. Formalizing a C^2 nonzero-p model (the derivative of a
cubic plus the charge identity) is named OPEN in REPORT section 7 item 2. The frozen witness
requirement is met literally by two witnesses; it is not met at full strength in Lean, and this is
the precise gap.

## D5 — Two independent reproductions of the Bridge audit, and what is NOT cited

`qw5_audit_bridge.py` regenerates both twins FRESH from Bridge.lean by its own edits (asserted
substitution counts 3 and 3), regenerates the control as a byte copy, and recomputes the example
numbers in its own exact arithmetic. Separately, `astra_63_push/check_bridge.sh` was executed as-is
and its verbatim output captured (`qw5_check_bridge_sh.out`, temp path sanitised to `<tmp>`).
Nothing in this lane cites a codex capture for evidence; the codex claims are compared against
this lane's own fresh runs and all match (REPORT section 2). Note that the record script writes its
twin files into its own mktemp directory; this lane's twins are separate files, so a later change
to Bridge.lean cannot silently invalidate them — `qw5_audit_bridge.py` asserts the substitution
count and fails loudly if the record source changes shape.

## D6 — The centre-flux constant J is exercised only as a mutation

Frozen QW4/QW5 rule: "J is RETAINED until regularity removes it (J = 0 at a regular centre); it is
never silently dropped." In the reverse direction this lane proves the J = 0 case (the frozen H3
has no flux term). Twin T3 (nonzero inner flux J added to the H3 conclusion) fails on content, and
REPORT section 3.6 states the direction result: with a retained flux the comparison inequality
`z'' >= (b^2 + 2/u^2) z` survives only for J <= 0. A derivation with J as a premise and `J`'s sign
or vanishing proved from regularity is NOT done (OPEN, REPORT section 7 item 4). No hidden J term
is dropped anywhere: the H3 statement as derived has no flux term and the mutation shows what
carrying one would cost.

## D7 — Axiom-audit breadth

The audit walks every theorem under QW5, Astra63.Bridge and Astra63.Unheld. QW5 includes Lean's
auto-generated `QW5.chargeRate.eq_1`, so the theorem count is 8 rather than 7; all report only
[propext, Classical.choice, Quot.sound] or a subset. No sorryAx; source scan over the lane module:
0 code lines containing sorry / admit / axiom / native_decide / unsafe / implemented_by.

## D8 — Numbers quoted from the record are quoted, not recertified

The H5b numeric row is external grid data. This lane replays astra_63_push/unheld.py (exit 0, the
six rows of REPORT section 3.6) and quotes QW4_MOVING_ACTION's exact rational certificate
(158/158) for the same six rows without refitting or re-deriving it. The exact certificate is
QW4's work; this lane's own evidence for the row is the float replay plus its reading of the
bounds. Footings are kept separate in every table; the alt-m row has T−1−q = −0.00596, reported as
it stands (the requirement is an upper bound only).


## D9 — Files exempt from the verbatim termination line, with the reason

Three committed files carry no 2026-12-12 termination line because any edit would destroy the
property that makes them evidence:

- `qw5_covariant_recheck.py` — a **byte-identical** copy of
  qwen_4_push/AGENTS_2026_12_11/QW4_MOVING_ACTION/qw4_covariant_lift.py (sha256 df31d49d…a71a30
  on both). Editing it would break the byte identity that the re-verification rests on; it still
  carries the QW4 file's own 2026-12-11 line. Its five captures carry this lane's lane note and the
  2026-12-12 termination line.
- `twins/QW5_BRIDGE_TWIN_{Sign,Planar}.lean` and `twins/controls/QW5_Control_Bridge.lean` — fresh
  mutations / byte copy of astra_63_push/Bridge.lean, generated by `qw5_audit_bridge.py`. Adding a
  line to the control would break its byte identity with the record source; adding one to the
  twins would make them not-a-mutation-of-the-record. Everything else in `twins/` and
  `twins/controls/` (the three QW5 twins and the three QW5 controls) inherits QW5_Premises.lean's
  termination line.


## D10 — Peak-RSS figures corrected to the committed run of record (no verdict changed)

The first results commit (f19121a4d0) quoted the peak RSS of earlier runs of the same scripts
(2,449,376,528 / 2,759,639,040 bytes). The final clean pass rewrote qw5_audit_bridge.out and
qw5_build.out, whose peak figures are 2,444,361,728 and 2,756,804,608 bytes. REPORT.md now quotes
the committed captures' values. The figure varies with the OS page cache; the verdicts, counts,
axioms, twins and anchors of the two runs are identical. The wall-clock cells of REPORT sections 2
and 5 are likewise the committed captures' own values. No physics number, theorem or gate word
changes.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.
