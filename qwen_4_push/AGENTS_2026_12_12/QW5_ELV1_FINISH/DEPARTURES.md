# QW5_ELV1_FINISH — DEPARTURES (D1..D8)

Lane QW5_ELV1_FINISH, wave 2026-12-12. Under the committed frozen criteria `FROZEN_CRITERIA.md`
(commit f47fda2093, committed alone before any script, number, Lean file or build output existed in
this folder). Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED;
footings never pooled.

**D1 — F5 has a scope the frozen table does not spell out: the discharged form is the constant-K
instance.** F4 (frozen C-d, inherited from QW4) is stated for `K = fun _ => A`, the constant slot.
`growth_bound_galaxy` (Grow7, D33) carries a GENERAL continuous `K` with its conservation hypothesis
`hcons`. This lane delivers F5 in two forms: `T5_growth_bound_galaxy_slot` — the general-K statement
with `hcons` as an explicit hypothesis (that is D33's class, with the slot now a named parameter of a
proved theorem, not an unnamed gap) — and `T5_growth_bound_galaxy_discharged` — the constant-slot
instance `K = fun _ => A`, `k0 = A > 0`, where `hcons` is supplied by F4. The general-K slot is NOT
discharged and is NOT claimed to be: a general CONTINUOUS `K` has no time-slice derivative, so the
F1/F2 route does not apply to it, and adding differentiability of `K` would be a hypothesis the frozen
C-d does not carry. The frozen criteria's F5 row names `K` continuous with `k0 <= K`; the discharge is
claimed only at the constant slot QW4's own C-e freezes. **No number and no threshold changes.**

**D2 — the QW4 lane's two modules are imported, compiled from source, and anchored.** `QW5EF_Ptwise`
imports `QW4EC_Form` and `QW4EC_Centr` (read-only). The build script compiles them from source in this
lane's closure, reports them separately from the record modules (`## imported QW4 lane modules`), and
includes their SHA-256 in `qw5ef_anchors.out`, before = after. Nothing of theirs is edited or copied;
the alternative (re-deriving the excision lemma, the medium's explicit form and the cutoff) would have
duplicated 800 lines of another lane's proved work.

**D3 — `pdi_eDen_zero` is delivered as a difference form plus the equality form.** The QW4 run wrote
lemmas under these names but removed them uncompiled, so no statement text of theirs survives to
inherit; this lane re-froze both statements in its own criteria before any Lean file existed here. The
delivered pair is `pdi_eDen_eq_dEdt` (the equality, which is what F3 consumes) and `pdi_eDen_zero`
(the residue `pdi (eDen …) 0 z - dEdt … z` vanishing). Both are stated off the centre worldline only:
at the centre `pdi (eDen …) 0` is junk and no statement is made there.

**D4 — three binders appear in F1 and one in F3 that the proofs do not use.** F1 carries
`a0 > 0`, `R0 > 0`, `0 <= k` because the frozen statement does; the slice derivative itself needs only
ψ C² (the medium is constant along the slice, so no property of `galG` enters). F3's frozen text lists
`T >= 0`; `T >= 0` is used by F4/F5 (through `growth_bound`'s `hT`), not by F3, so the delivered F3
statement omits it. Statements are otherwise exactly as frozen; `set_option linter.unusedVariables
false` is set in the lane modules so the captures stay readable. No hypothesis is dropped from any
statement that needs it; none is added anywhere.

**D5 — the k = 0 witness uses a `smoothTransition` bump, not the record's `phiW`/`psiW` machinery.**
The criteria says "e.g. a `phiW`/`psiX`-style bump or `Real.smoothTransition` products" — the second
option is the one taken: `psiWit z = Real.smoothTransition (1 - sq3 (tail z))`, time-independent,
C^∞, supported in `{sq3 y <= 2}`, value 1 at the spatial origin (so non-zero, certified in Lean).
Any non-zero profile works at k = 0 because the medium vanishes identically there; this one is the
shortest certificate. Non-vacuity is claimed at k = 0 ONLY.

**D6 — the frozen route was followed in the order QW4 named, and the centre was never differentiated.**
F1 is proved by the product/sum rule on the slice with the medium's slice derivative exactly zero
(`GALift_emb`), so `eDen` is never differentiated as a 4-D function at the centre; F2 is then obtained
by UNIQUENESS of the derivative (the record's `hasDerivAt_time` supplies the off-centre candidate and
F1 the other), which is where the medium's own time derivative is seen to contribute nothing. No
regularity of `galG` beyond C-c (iii)'s O(|x|) bound is used anywhere, and the bound is used exactly
once, in F3's flux estimate.

**D7 — `pdi (eDen …) 0` at the centre is not asserted to exist.** The centre worldline is excluded
from F2, F3's divergence identity (a.e. in y), and F4's wave equation — exactly as QW4 froze C-d. The
integrated identity survives because the flux is O(|x|) there; that is the content of F3, not an extra
hypothesis.

**D8 — commit provenance of this lane's own files** is recorded in `REPORT.md` §5 and re-checked at
commit time: `FROZEN_CRITERIA.md` first and alone (f47fda2093), the result commit pathspec-only over
this folder. If a sibling's whole-index commit carries any of this lane's files before this lane's own
commit, that fact is stated in `REPORT.md` and no content is altered.

**Non-departures.** No hypothesis was added to any frozen statement; no record file, lakefile, root
`ELV1.lean`, DRV1 file or other lane's folder was touched; no number was fabricated; the four twins
each fail on content and their controls compile (captures in `qw5ef_twins.out`). `galG` is the
record's definition, not re-derived. A proof in Lean is not evidence about nature.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.
