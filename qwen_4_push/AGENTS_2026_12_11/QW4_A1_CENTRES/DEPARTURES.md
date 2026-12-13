# QW4_A1_CENTRES · DEPARTURES (D1–D11)

Lane QW4_A1_CENTRES, qwen_4_push wave 2026-12-11. Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Every departure is written before or as it was used; none
changes a frozen threshold, and none is folded into a result silently.

**D1 — M2(a) is NOT EVALUABLE, and the lane does not claim M2 PASS.** The frozen M2(a) is a within-object ordering
test on objects with 3 or more radial points. The record's committed points file (`mmr1_main.json`) holds exactly one
radius per object: 258 objects, 0 with 3 or more distinct radii (`a1_numbers.out`, section M2a). The test therefore
has no qualifying object. The lane reports NOT EVALUABLE, prints planted controls that show the (a) logic can say
monotone (pass) and can catch a turning point (fail), and rests the family verdict on M2(b) plus MMR1's own curve
test for the decreasing half. The frozen conjunction "(a) AND (b)" is not scored as a pass anywhere.

**D2 — the G13a radius.** The points file carries `r_kpc = None` for the three OUTER G13a stacks. The lane uses
r = 2.0 Mpc, MMR1 RESULT.md's own printed "~2 Mpc", and states it in `a1_numbers.out`. Sensitivity: q scales as r^-3
and q_well as r^-1, so a factor-2 error in r moves q_well by 2 — the anchor values are 1.99e18 to 2.72e23, so the
verdict is insensitive. The inner band (2.47/2.26) is quoted beside and is not used in M1 because no radius is
printed for it.

**D3 — Phi from the baryons alone.** q_well uses Phi = G Mb/(r c^2), the baryon-only depth. The true depth is 2–4
times larger (the law's own dark mass), which makes the reachable clock density 4–16 times larger and q_well that much
smaller: the assumption is generous to the mechanism, and even so the anchors stay above 1e17. The sign of the
approximation is stated in the report.

**D4 — the frozen C0 wording for G13a.** C0 was frozen as "per-set median R equals MMR1's printed median". MMR1
prints no median for G13a; its printed row is the three terciles 0.60/0.91/1.56 (canonical) and 0.55/0.83/1.43 (alt).
The script compares the three values element-wise, which is stricter than a median comparison. No threshold moved.

**D5 — the Lean link is definitional, not re-proved.** `QW4A1.lean` imports `BHS1.Variations` (closure:
`BHS1.Covariant` + `BHS1.Variations`) and states its theorems on the record's own `Lmu`, `Qf`, `Sg`, `det4`. `Lmu`
**is** sqrt(-g) mu^2 (Q-1)^2/(2K) in that file's own header comment, so the identification of the clock slot with
`Lmu` is by definition, not by proof. The file does not re-prove SRA1's ceiling or SLP1's slip; both are cited. This
is stated in the report's section 9 and is what the word "PROVED (scope)" is scoped to.

**D6 — the addendum.** `FROZEN_CRITERIA_A1.md` was committed alone before any script or Lean file existed (commit
`68ce4d20cb`, on top of the base criteria `50ee7d60ea`). It adds M1' (the well-normalised clock ratio) because base
M1's saturation value needs Q -> 0, which no potential well attains, and it freezes the Lean statement list. It
relaxes nothing: base M1 is still computed and printed beside M1'.

**D7 — M2(b)'s MID values.** The G13a MID- tercile values (1.16 / 1.75 / 2.27) are MMR1 RESULT.md's printed
"beside (no word)" line; no JSON field carries them, so they are quoted as printed and not recomputed. The OUT
values are both printed and present in the points file, and C0 verifies the latter.

**D8 — one row, two frozen classes.** Map row R19 (heavier stellar populations) covers both the `baryon` and the
`stellar` entries of the frozen class list, because the baryon normalisation and the IMF are the same class seen from
(A) and from the data. The C1 check accepts a list of keys per row.

**D9 — the M5 T2 control's parameter.** The control for the free-coefficient twin uses `mu_198`, a record parameter,
so that it demonstrates the M4 check passing a compliant row rather than passing by accident. The twin itself uses
`alpha`, which M4 flags.

**D10 — no second-order slip attempt.** Row R5 is the only row left OPEN inside (A), and it is named, not attempted:
the second-order reduced density needs SRA1's `Rem` machinery, the baryon radial pressure and the gamma term, which
is a lane of its own (SLP1's own named steps). Attempting it here would have meant a half-posed derivation.

**D11 — no fit, anywhere.** No coefficient, function shape, gate scale or threshold was introduced by this lane.
The five map rows whose mechanisms need a free parameter (R10 gate scale, R15 key scale/shape, R16 vector coupling,
R17 scalar mass/coupling, R20 W shape) are printed as flagged by M4 and are labelled NOT DERIVABLE/PARTIAL
accordingly. The two attempts use only (A)'s constants and MKV1's two mu benchmarks, both stated as benchmarks.

**D12 — commit reconciliation (shared-index race; content unaffected).** The lane staged its files explicitly and
committed with an explicit pathspec list, but the shared index was swept by a sibling lane's commit while this lane
polled on `index.lock`: the whole deliverable of this lane landed inside `bf55ad6d76` ("WAVE_STATUS board ..."),
which is that lane's message, not this lane's. This lane's own commit `b81e486ac3` (immediately on top) contains
**none** of this lane's files and instead carries the 16 files of `QW4_QW4_LENSING_HALF` under this lane's message,
because at that moment the index held that lane's staging. No content of any lane was altered, deleted or reordered,
and no history was rewritten (a shared branch; the sibling may already have built on these commits). What this means
for the parent: attribute the QW4_A1_CENTRES content from commit `bf55ad6d76`, and do **not** attribute the
QW4_LENSING_HALF files in `b81e486ac3` to this lane — they are that lane's work under this lane's message. A
follow-up reconciliation commit adds this note using `git commit --only`, which commits the named paths and ignores
whatever the shared index holds.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
