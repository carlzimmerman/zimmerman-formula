# 07: Retire CARLS_DECISION_PROPOSED; every row is decided by a test, not a signature (2026-12-13)

Carl's standing decision (2026-12-10): Carl is never asked to accept or reject a postulate, a candidate or a gate reading. Frozen data tests and Lean decide. `AGENTS_2026_12_12/CARLS_DECISION_PROPOSED_2026_12_13.md` (D1 G0b, D2 G11a, D3 G2-P) breaks that rule.

**Freeze it as superseded and stop citing a "card if signed" anywhere.** The tally is what the tests give. No "13/17 if signed" lines in FINAL_CLOSURE, WAVE5_STATUS or IMPOSSIBILITY_SCOPE.

Each draft turns into a lane with a frozen line, written before any number:

- **D1 G0b → QW9_G0B_ACTION_TERM.**
  - First prove in Lean that ACTION_TERM (P_EX/P_DON) is a term of action (A). That means it comes out of the action's own variation, not out of an added postulate.
  - If it can only be added by hand, it is a NEW ASSUMPTION and G0b stays FAIL as frozen.
  - The two-clause inconsistency (ratio 1.657726 canonical / 1.829908 alt) is a fact about the row: report it, and do not read it as a pass.
- **D2 G11a → QW9_G11A_READING.**
  - Which reading (universal or W1 table) is the gate's text is settled by the gate's FROZEN criteria file, quoted by commit, and by nothing else.
  - If the frozen text is universal, the row is the proved NO-GO.
  - A second reading may be reported only as information.
- **D3 G2 → QW9_G2_BAND_DECIDES.**
  - The gate line is the frozen Gaia DR4 pre-registration, which is never edited.
  - QW8_BAND_TOP's band (gamma_v inside on both footings; canonical fragile at 0.25 sigma_top, seed 5555 excludes) is graded against that frozen line, under its frozen wording.
  - A "Newton-side PASS branch" registered after the DR4 label was seen is post hoc and is not used.
  - If the frozen line cannot decide (label 2.2 to 2.8 sigma, never 3), the word is WAITS (DR5), not PASS.

**Fragility first.** Before QW9_G2 grades anything, run the canonical top on 20 seeds, not 6. Report the fraction of seeds that keep gamma_v inside; the word carries that fraction.

Termination line: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
