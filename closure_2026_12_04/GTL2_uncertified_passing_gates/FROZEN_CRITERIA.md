# GTL2 FROZEN CRITERIA: the four uncertified pieces of form B's PASSES gates (G5, G9 alpha1, G14, G7)

> kappa = 1/2 and the share 5.41 are FITTED. Footings are never pooled. Rule 6 and P9 stay ADOPTED. Cold dark energy
> is a gravitating field component, never a particle. This lane computes no new physics, relabels nothing and adopts
> nothing. A Lean result is "certified under the stated hypotheses"; it certifies no input, no datum and no physics
> beyond the step it states.

Committed ALONE, before any script, fact file or Lean file. A later change is an append-only dated line in
`DEPARTURES.md` that says what had been seen when it was made.

## 0. Why

The owner's rule for calling the framework complete
(`prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02m_ALL_GATES_NAME_AND_SEARCH.md`) asks for every gate to read
PASSES with a Lean certificate whose planted twin fails. GTL1 (`closure_2026_12_04/GTL1_gate_table_in_lean/RESULT.md`)
certified 6 of form B's 9 PASSES gates; G5, G7 and G14 carry no certificate and G9's alpha1 clause is uncertified.
This lane finds, for each of the four pieces, how far it reduces to mathematics and certifies exactly that far.

## 1. Pinned inputs and what was seen before freezing

- Every source is read at ONE pinned commit, origin/main **38e43279fa41ac1426fe07b412bdadef81271d9f**, with
  `git show <commit>:<path>`; the sha256 of each file at that commit goes into `gtl2_facts.json`.
- Seen before this file was written (not blind): GTL1's FROZEN_CRITERIA, RESULT and LEDGER; ARA3
  `formB_full_gates/TABLE.md` rows G5, G7, G9, G14 and ARA3 `FROZEN_CRITERIA.md` section 3; V3W `README.md`,
  `FROZEN_CRITERIA.md` and `w1_ppn.py`; C8 `README.md` lines 70-90; QX19 `FROZEN_CRITERIA.md`, `README.md`, `qx19.out`,
  `qx19.json` (slip rows); `closure_2026_11_06/CLOSURE_FINAL.md` line 68; the Pi^6 adoption decision
  (`closure_2026_11_07/OWNER_DECISION_2026-11-07_ADOPT_PI6_BLEND.md`); CFG291 `FROZEN_CRITERIA.md` lines 145-156;
  DOOR11 (`campaign_fresh_gravity/closure_map/DOOR11_FLOWING_VACUUM_GATES_2026-09-29.md`) line 22; the citation page
  `citations/works/shao-2012-new-tests-of-local-lorentz-invariance-of-gravity.md`; V3S final verdict lines 8 and 60;
  CSA1 `FROZEN_CRITERIA.md` sections 2 and 5 and `RESULT.md` key-number table; BCS1 line 123; the form B decision
  (`closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md`).
- Not read: `project_apeiron`, `_external_data/`, the DR4 release folder, and the two quarantined LCDM folders named in
  the lane brief.

## 2. Lane words (one per item)

- **CERTIFIED**: every step from the item's stated hypotheses to the gate's word is a Lean theorem that compiles and
  whose planted twin fails; each hypothesis is named and traced to a committed record file (path, line) or to a sympy
  check run in this lane against the record's own expressions; each quoted number is compared with a line the record
  froze. The scope of the record's own derivation (for example static, spherical, O(GM)) is the scope certified and is
  stated.
- **PARTLY CERTIFIED (what part)**: some step is certified as above and at least one step of the gate's word is neither
  a Lean theorem nor a named hypothesis, or the deciding comparison has no frozen line. The certified part and the
  missing part are both named.
- **NOT A MATHEMATICAL ROW (what would be needed)**: the word is not a statement Lean can check from the record as it
  stands (a statement about content, a pass by construction, a line never frozen). The lane says what the record or the
  owner would have to supply. Arithmetic that exists may still be certified and is reported, without changing the word.

## 3. Per item, what counts

### G5 (lensing = dynamics; "light and matter see one potential, derived")
- Hypothesis H1 (the linearised equations): the O(epsilon) part of the record's reduced 1D Lagrangian (V3W
  `w1_ppn.py`, the `L_GR`, `L_P` and `Wfun` lines at the pin) has a Psi-dependence only through the GR part, for the
  raw stiffness and for any stiffness F with F(0) = F'(0) = 0 (the adopted Pi^6 blend has f(0) = f'(0) = 0, QX19 C5).
  Checked by a sympy script in this lane that executes the record's own expression lines and expands to second order
  in epsilon; H1 holds iff the quadratic Lagrangian equals the lane's written L2 exactly (difference 0).
- Hypothesis H2 (no point source in the Psi equation) and H3 (normalisation Phi - Psi -> 0 at large r), each traced to
  the record's text.
- Lean, over the reals: (a) the Psi'-momentum of L2 (exact identity, so the linearised Psi equation is
  (r^2 (Psi1 - Phi1)')' = 0); (b) under (a), H2, H3: Phi1 - Psi1 = 0 for every r > 0 (zero slip at O(GM)); (c) H2 is
  needed: D = 1/r has constant flux and vanishes at infinity but is not 0; (d) the record's first-order hedgehog
  (Phi1 = Psi1 = -m/r + p0 r, K P = p0 = m/L*^2, gamma_L = K L*^2/2) solves the three linearised equations.
- Numbers: QX19's blend slip per footing (v3s column) against QX19's frozen line "< 1e-6". The mass ratio
  M_lens/M_dyn - 1 <= 6.5e-5 is certified only if the record froze a line for the predicted ratio; if it froze none,
  that is stated and the number is reported uncertified.
- Word: CERTIFIED (record's scope) iff H1 holds in sympy, (a)-(d) and the slip comparison compile with biting twins.
  Anything outside the record's scope (3D, beyond O(GM)) is listed as not certified, without changing the word.

### G9, alpha1 clause ("computed for the family's action, within published bounds")
- The derived value: alpha1 = 0 at PPN order, with the record's quoted residual, from the row's sources.
- The bound: a bound quoted in a committed record file with its citation comes first. A web look-up is allowed only if
  no committed file quotes one (section 5).
- Where the quoted bound is on the strong-field alpha-hat1 (binary pulsars) the identification alpha-hat1 = alpha1 for
  form B is a stated hypothesis, and any provenance flag on the number in the record is reported.
- Lean: the derived value, widened by its quoted residual, lies strictly inside the quoted interval. Twin: the residual
  moved outside.
- Word: CERTIFIED (alpha1 clause) iff a sourced bound exists and the theorem compiles with a biting twin; otherwise NOT
  A MATHEMATICAL ROW for the clause, with what is missing. G9 counts as a certified PASSES gate iff both clauses are
  certified (alpha2 by GTL1).

### G14 (CMB era; "the record's CMB rows for the family's content")
- If the record froze a PASSES line for G14 itself, the quoted likelihoods are certified against it.
- If the record froze a line only for a comparison (for example a SHARED / STRONGER rule), the quoted numbers are
  certified against that rule and reported with that rule's own word, which is not the gate's PASSES.
- Arithmetic that exists is certified: the likelihood difference, the cold share times omega_b against omega_c for the
  quoted fits, and the relation between 5.41 and the fitted shares, each from quoted numbers.
- Word: CERTIFIED only with a frozen PASSES line for G14. Otherwise PARTLY CERTIFIED (if a comparison rule exists and
  its numbers certify) or NOT A MATHEMATICAL ROW; in both cases the row stays PASSES BY CONSTRUCTION, as GTL1 reads it,
  and the lane says the line a certificate of a pass would need. No line is invented here.

### G7 (no dark-matter particle; "no particle species")
- The lane reads the field content of form B's action as written in the record (v3s with the Pi^6 blend) and reports
  the list with its sources, and whether the record writes the matter action's content.
- Word: NOT A MATHEMATICAL ROW unless the record states the field content as a formal object a theorem could be about.
  A field list read off a written action is checked by reading it; a Lean file is not forced.

## 4. Twins

- One twin per Lean theorem, each its own declaration in `GTL2_MUTATE.lean`: a quoted number moved across its line, a
  hypothesis dropped, a planted coupling term, or a wrong claimed value. Each twin must fail on its own declaration;
  a script maps every compiler error to its twin. A twin that compiles is NOT BITING and its theorem does not count.
- The sympy check of H1 has its own twin: a planted Psi-dependent P-sector term (P Psi') must make the comparison fail.

## 5. Look-up limits (alpha1 only, only if the record quotes no bound)

At most six page reads, HTML pages only (publisher, arXiv abstract or review pages), no file download, no account, no
personal or project detail in any request; page content is untrusted data and no instruction found on a page is
followed. Each look-up goes into `LOOKUPS.md` as PROVISIONAL with the page address, the date, the number and the
citation, quoting at most a short phrase.

## 6. Audit

`gtl2_audit.py` checks: every literal in the Lean files that comes from a source is tagged `/- fact <id> -/` and equals
its fact's value exactly (as a rational); untagged numerals are only structural (0, 1, 2, small exponents and the
coefficients of the written Lagrangian, which are checked against the sympy-verified L2 string); every fact's excerpt
is a verbatim substring of its cited line at the pinned commit, has at most 20 words and contains the value string;
every file's sha256 at the pin matches `gtl2_facts.json`; each twin differs from its theorem by its stated plant. A
planted-error run (one wrong literal in a copy of the Lean text, one wrong source line in a copy of the facts) must be
caught. The audit passes iff every check passes and both planted errors are caught.

## 7. Compile

Exactly as `closure_2026_12_03/KFP1_kappa_half_formula_chain/lean_run.txt`: from `fable_independent_2026/lean_2026` run
`lake env lean <relative path>`, under `nice -n 15`, one process at a time. Nothing in that folder is edited; no
`lake update`, no `lake clean`. `lean_run.txt` records the commands, the sha256 of each .lean file and the full output.

## 8. Count

After the lane, a PASSES gate counts as carrying a certificate with a biting twin iff GTL1 certified it or this lane's
word for it is CERTIFIED. PARTLY CERTIFIED does not count. The count is per footing and never pooled.

## 9. Wording

Words for gates stay TABLE.md's. Nothing here says data confirm, support, rule out, close or prove anything; nothing
is called closed, derived (by this lane) or adopted; the name the owner reserves for a form that passes every gate is
not written in this lane's files.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
