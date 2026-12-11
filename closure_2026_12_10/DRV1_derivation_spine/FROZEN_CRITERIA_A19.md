# DRV1 addendum A19: frozen criteria (BHS1 A8's equation-level Hilbert locator on S18)

Carl's decision (2026-12-11). Written and committed alone, before any check or edit of A19. Information only: adopts
nothing, changes no gate word. kappa = 1/2, X = 5.41 and L* stay FITTED. The criteria of A9 and A14 to A18 are frozen
and not edited. No new word: reading 1 uses A9's words; reading 2 uses A14's disclosed word with A18's two conditions
exactly as A18 froze them.

Disclosed, read before freezing:
- `BHS1_A8_S18_PATCH.md`; BHS1's D47 to D53.
- The new docstring and statement of `HilbertIntegrated` (with `hsym`).
- The tail of BHS1's A8 Lean MUTATE output.
- A sorry grep and an axiom-declaration grep of `BHS1/*.lean`.
- A local search for a copy of gr-qc/9712019: none is on this machine.

No `#print axioms` has been run.

Hash note: BHS1 A8's criteria are 20a2845881 (message). BHS1's result commit cites acc83bf6de; the criteria file is
byte-identical in both. The result is 431771179b.

## 1. Check

`#print axioms` here on these `BHS1.A7` theorems, as rebuilt in A8 with `hsym`:
- `first_var_line`, `chart_identity`, `div_integral_zero`;
- `matter_first_variation_zero`, `action_hasDeriv`;
- `stealth_stationary`, `stealth_action_stationary`;
- `BHS1.A6.Sg_line` (Carroll 4.65 in Lean).

Confirm also:
- `BHS1/Stationary.lean` has 0 sorry, and no BHS1 module declares an axiom;
- `HilbertIntegrated` is a `def ... : Prop` entering only as a hypothesis;
- the A8 Lean MUTATE fails.

Peak RSS cap: 6 GB. A check that cannot run under the cap is a departure, and nothing is upgraded on it.

## 2. Premise condition (A18, section 2)

Met in A18. It stays met if `HilbertIntegrated` is still the only statement outside Lean. The `hsym` hypothesis
restricts the variation class to symmetric delta G^mn, which is the class of (A)'s own metric variations. It is an
admissibility condition on the variation, like `VarOK`, not a premise.

## 3. Locator condition (A18, section 3; rule for this case frozen here)

A18 requires a theorem or equation number for the integrated Hilbert variation, "from a copy actually read". The
condition is met if all of the following hold:
- (a) The file gives an equation-level locator for the cited statement: author, title, arXiv id and version,
  equation number.
- (b) The record documents that a named session read an actual copy for that equation content. BHS1's D52 says the
  coordinating session read the PDF.
- (c) The premise is stated no more broadly than the cited equation. The disclosed differences may only be:
  - restrictions: a subclass of variations, symmetry;
  - steps proved in Lean: the Lambda term through (4.65) = `Sg_line`;
  - a constant factor: 1/(4K).

DRV1 cannot re-read the source: no network is allowed in this lane, and no copy is on disk. Its own check of (b) is
therefore the record check only. This is disclosed as a departure, and it is not grounds to refuse. A18's condition
asks for a reading of a copy, not for DRV1's own reading.

Expected: **locator condition MET**.

## 4. Readings

- **Reading 1 (A9's words; the row word).** A cited theorem carried as a hypothesis is not PROVED under A9. A9 has no
  domain-restricted PROVED. **S18 stays OPEN**, and the counts are unchanged.
- **Reading 2 (A14's word).** If sections 1 to 3 pass, **A14's word applies to the sub-statement S18-chart**: the
  PG SdS stealth hole makes (A)'s action stationary on D6(US) (between the horizons, off the polar axis), for every
  gamma_L (every L*), Lambda, M, mu_K, K. The word reads PROVED MODULO NAMED CLASSICAL THEOREM (Carroll
  gr-qc/9712019 eq. (4.66); Hilbert 1915).
  - It is reported beside reading 1, never in the counts, as A14 did for S2b-box.
  - It is not applied to S18 as a whole, which also covers the horizon and the interior.
- **If any check in section 1 fails,** nothing changes and the failure is reported.

## Hygiene

- No edits to BHS1 files; no lakefile edit.
- Explicit-path commits and lane-limited replay.
- Peak RSS <= 6 GB, LEAN_NUM_THREADS=2.
- No quotes of Carl's words. Verdict first.
- Counts expected unchanged:
  - 26 PROVED, 1 PROVED-DISCRETE, 1 COMPLETE-WITH-NUMERICS, 2 POSTULATE, 1 FITTED, 3 OPEN, plus S18 OPEN;
  - SPINE CLOSED NO, SPINE COMPLETE NO.
