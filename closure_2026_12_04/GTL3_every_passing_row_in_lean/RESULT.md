# GTL3 RESULT: form B's PASSES rows after the G8 decision. Per footing, 17 PASSES rows and sub-rows: 14 carry a certificate (9 CERTIFIED, 1 aggregation only, 3 under stated hypotheses, 1 CITED), 2 are BLOCKED on a frozen line (G7, G14), 1 is H2N4's (G8b). 7 of the 10 PASSES gates are fully certified

> kappa = 1/2 and the share 5.41 are FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Cold dark energy is a
> gravitating field component, never a particle. This lane changes no gate word, relabels nothing and adopts nothing.
> The G8 change is the owner's decision of 2026-12-04, transcribed. A Lean theorem is proved in Lean under its stated
> hypotheses and certifies nothing beyond its statement.

**Record.** Criteria `FROZEN_CRITERIA.md` committed alone first (27ea11bf9f). Sources at origin/main 21f11e37cc (66 facts,
20 files, sha256 in `gtl3_facts.json`). Departures D1-D4 (`DEPARTURES.md`).

## Counts (canonical and alt each on their own; never pooled)

| lane word | canonical | alt |
|---|---|---|
| CERTIFIED (this lane, GTL1 or GTL2) | 9: G1, G3, G4, G5, G6, G10a, G11c, G12, R21 | 9: G1, G3, G4, G5, G6, G10a, G10b, G11c, G12 |
| CERTIFIED (aggregation only) | 1: G8 | 1: G8 |
| CERTIFIED UNDER STATED HYPOTHESES | 3: G0a, G8a, G9 | 3: G0a, G8a, G9 |
| CITED | 1: G8c (criterion B) | 1: G8c (criterion B) |
| OUT OF SCOPE (H2N4) | 1: G8b | 1: G8b |
| BLOCKED: NEEDS A FROZEN LINE | 2: G7, G14 | 2: G7, G14 |
| BLOCKED: NOT A MATHEMATICAL STATEMENT | 0 | 0 |
| ledger lines | 17 | 17 |

**PASSES gates fully certified** (the gate's own statement and every PASSES sub-row): **7 of 10 on each footing**,
G1, G3, G4, G5, G6, G9 (under stated hypotheses), G12. Not: G7, G14 (no frozen line), G8 (G8b not certified here).

## The revised table (deliverables A and B)

- `G8_ROWS_REVISED.md`: G8 PASSES; G8a PASSES; G8b PASSES (with limits L1-L5, each quoted from H2N3's review); G8c
  PASSES by criterion B, criterion A FAILS printed beside it, criterion B chosen after grading; the Jeans branch stated
  in words and charged under G0; counts 10 / 5 / 1 on each footing. 40 excerpts, every one re-read from git at the pin
  (`check_g8_rows.out`: CHECK PASSES); 7 planted errors all caught (`check_g8_rows_TWIN.out`). TABLE.md is unchanged.
- `GTL3.lean`: the table as data with TABLE.md's reading rule. `revised_words_canonical` / `_alt` give the sixteen
  gate words; `count_revised_canonical` / `_alt` give 10 / 5 / 1. The table object carries G8c's record
  (A FAILS, B PASSES, chosen after grading): `revised_carries_both`; a table that drops A or the flag is another
  object (`dropping_A_is_another_table`, `dropping_flag_is_another_table`). G8c set back to FAILS gives 9 / 6 / 1
  (`g8c_back_gives_9_6_1`), and the frozen table gives TABLE.md's 9 / 6 / 1 (`frozen_counts`). Twins: G8c back to
  FAILS with 10 / 5 / 1 claimed, A recorded PASSES, the flag false, G8b back to NOT DECIDED, G10 moved by G10b: each
  fails. The audit checks the Lean sub-row words against TABLE.md's word column at the pin and the decision's G8 words.

## Each row, one line

- **G0a** (both): CERTIFIED UNDER STATED HYPOTHESES. The record's reduced static Lagrangian (w1_ppn.py), weak field,
  Lambda = mu_K = 0, screening term absent, gives (sympy, difference 0) L2s; Lean: P equation, Gauss, and
  g^2 / (a0 + g) = g_N (`G0a_static_limit`, `G0a_law`, `G0a_P_equation`, `G0a_gauss`, two momentum identities).
  Twins (W without its log, sign flips, doubled mass) fail.
- **G1, G3, G4, G6, G10a, G10b alt, G11c, G12**: CERTIFIED by GTL1 (`G1_*`, `G3_*`, `G4_*`, `G6_*`, `G10a_*`,
  `G10b_alt`, `G11c_*`, `G12_*_rule` with DR4RES1); twins fail. G6 passes by construction; G12's numbers are DR4RES1's.
- **G5** (both): CERTIFIED by GTL2 at the record's scope (`G5_slip_zero` and companions). Leftover: the mass ratio has
  no frozen line, BLOCKED: NEEDS A FROZEN LINE, PROPOSED P5r.
- **G7** (both): BLOCKED: NEEDS A FROZEN LINE, PROPOSED P7.
- **G8** (both): CERTIFIED (aggregation only): `G8_word`, the count theorems; criterion A's FAILS is in the certified
  object.
- **G8a** (both): CERTIFIED UNDER STATED HYPOTHESES. C5's FRW lines re-executed at the pin give the record's beta = 0
  kinetic matrix string for string; Lean: no negative entry with K'' = 2 mu_K^2 and eta = 0 (`G8a_kin_entries`,
  `G8a_KQ_second`); with P's longitudinal part eliminated the zeta'^2 coefficient is positive for gamma_L >= 0
  (`G8a_sigma_eliminated`); Minkowski tensor kinetic 1/(16K) > 0, omega^2 = k^2 (`G8a_tensor_minkowski`). Twins
  fail; the sympy twin (K(Q) sign flipped) bites. Not in Lean: the Minkowski scalar sector (C5's numerics) and
  backgrounds beyond FRW and Minkowski.
- **G8b** (both): OUT OF SCOPE (H2N4); PASSES with limits by the owner's decision.
- **G8c** (both): CITED for criterion B: SV2_causality.lean (bytes equal to the pin) compiles; `SV2C.tau_advances`
  (a future-timelike clock gradient advances tau along every future causal displacement), `SV2C.chain_advances` and
  `SV2C.no_closed_loop` (legs with d tau >= 0, one > 0, cannot close), `SV2C.luminal_return` (a luminal return to a
  moving emitter takes positive time), `SV2C.boosted_backward` (a boosted observer can see an instantaneous leg run
  backward). Its 3 twins fail. Lean does not state that form B's signals satisfy those hypotheses. GTL3 adds criterion
  A's content (`G8c_critA_instantaneous_outside_cone`) and the both-readings record.
- **G9** (both): CERTIFIED UNDER STATED HYPOTHESES (GTL1's alpha2 and GTL2's alpha1 theorems; five hypotheses, three
  not tested; LEDGER.md).
- **G14** (both): BLOCKED: NEEDS A FROZEN LINE; PROPOSED P14a and P14b give different words (below).
- **R21** (canonical, outside the gate list): CERTIFIED, `R21_canonical`: 2.87 <= 4, FRZ1's frozen gate. Twin (6.37)
  fails. R21 alt (6.37, FAILS) is GTL4's.

## PROPOSED definitions (in `GTL3_PROPOSED.lean`; compiled, twins fail; never counted; none adopted)

- **P7 (G7):** form B's fields are those of the action as written (metric, khronon, spatial covector P) plus S_matter
  holding Standard-Model matter only; G7 PASSES iff none is a particle species beyond the Standard Model.
- **P14a (G14):** G14 PASSES iff form B's H0-free fit and LCDM read SHARED by CSA1's frozen rule (same free numbers,
  |Delta chi2| <= 0.5); under it G14 reads PASSES (0.0008).
- **P14b (G14):** G14 PASSES on a footing iff form B's footing-tied fit is not LCDM STRONGER by CSA1's frozen AIC rule
  (Delta AIC <= 4); under it G14 does **not** read PASSES on either footing (5.40 canonical, 5.47 alt).
- **P5r (G5's mass ratio):** the predicted |M_lens / M_dyn - 1| (6.5e-5) must lie below one sigma of the record's own
  isolated-lens amplitude A (0.206 canonical, 0.187 alt); under it the ratio passes.

## What H2N4 must deliver for G8b to count

H2N4 reads CERTIFIED (FINITE-DIMENSIONAL) at its local commit 26eca5021f (after the pin; information only, D1): the
operator inequality A^-1 - K L^-1 >= 0 that H2N2.lean assumed is proved for discretised operators of any size. For
G8b to count as a certificate in this ledger, one of these is needed:
1. the continuum statement (unbounded A_H and L, equal form domains, the Kato-type step, the Dirichlet outer face), or
   an owner's dated line that the graded object is the discretised operator;
2. a checked link that the record's code assembles A as D^T Ai D (H2N4 states Lean does not check its reading of the
   code), and |Y| < 1 on the graded backgrounds as a checked input;
3. H2N4's files at an origin commit, recompiled unchanged by a GTL lane with their mutants failing, and the chain
   from H2N4's lemmas through H2N2's theorems to "V >= gamma_L Theta" stated as one theorem.
The limits L1-L5 travel with G8b's word in any case; the Jeans branch is outside G8 by the decision (D2) and its
operator form (H2N4's Te_jeans hypothesis) does not bear on G8b.

## What the owner would have to decide

1. **G7:** adopt P7, decline it, or supply another field list (S_matter's content is the open item).
2. **G14:** adopt P14a (reads PASSES), P14b (reads not PASSES on both footings), another line, or keep PASSES BY
   CONSTRUCTION without a certificate. The choice decides the word; this lane prefers neither.
3. **G5's mass ratio:** adopt P5r, or keep the ratio as information beside a certified gate.
4. **G8b:** whether H2N4's finite-dimensional certificate counts, or the continuum step (item 1 above) is required.
5. **G9:** whether to run a sourced read of the Shao & Wex interval (the provenance flag) and a direct beta = 0
   derivation with the Pi^6 blend; and whether alpha-hat1 = alpha1 for form B needs its own lane.
6. **G0a:** whether the static weak-field limit in the unscreened region with mu_K = 0 (H-screen, H-vac) is the
   meaning of "derived" for G0a; at P9 the K(Q) term's own response is the rules' territory (G0b).

## Files and runs

`FROZEN_CRITERIA.md`, `DEPARTURES.md`, `G8_ROWS_REVISED.md` with `check_g8_rows.py` -> `check_g8_rows{,_TWIN}.out`,
`gtl3_sources.py` -> `gtl3_facts.json`, `gtl3_sympy_g0a.py` and `gtl3_sympy_g8a.py` -> `*.json`, `*.out`, `*_TWIN.*`,
`GTL3.lean` / `GTL3_MUTATE.lean`, `GTL3_PROPOSED.lean` / `GTL3_PROPOSED_MUTATE.lean`, `gtl3_lean_run.py` ->
`lean_run.txt`, `gtl3_twins.{out,json}` (GTL3 23 of 23 twins fail; PROPOSED 6 of 6; SV2 3 of 3; all main files exit 0,
standard axioms only), `gtl3_audit.py` -> `gtl3_audit.out` (AUDIT PASSES: 66 facts, 75 tagged literals, Lean
expressions equal the sympy strings, sub-row words equal TABLE.md and the decision, cited files byte-equal) and
`gtl3_audit_MUTATE.out` (a wrong literal and a wrong source line both caught), `LEDGER.md`, `RESULT.md`.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
