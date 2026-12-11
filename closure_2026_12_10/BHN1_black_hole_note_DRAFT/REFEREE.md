# BHN1 referee report and fixes (2026-12-11)

An independent referee (a separate Opus agent, read-only, given the draft TeX, facts, metadata and the record's files,
not the kit author's conclusions) read the draft before the final build. It checked the equations of the action, the
definitions, the metric, the Ricci formula, the flux J, `HilbertIntegrated` with `hsym`, the conclusion of
`stealth_action_stationary`, `VarOK` and `stealth_covariant` against the Lean sources, and every quoted record word
against its file; it found those faithful. Its items and what was done:

## Must-fix (all fixed)

| # | item | fix |
|---|---|---|
| M1 | Zenodo description said the standard axioms hold for "all" declarations of the library; `BHS1_Axioms.lean` checks a selected list | now "Lean's axiom check (BHS1_Axioms.lean, N declarations including every main theorem) prints only the standard axioms" |
| M2 | hypotheses on W and F incomplete (continuity and differentiability at 0 are required by `action_hasDeriv` / `stealth_action_stationary`) | box and Section 2 now say "continuous, differentiable at 0, with W(0) = W'(0) = F(0) = 0, F'(0) arbitrary", with departure D46 for why the zeros are needed |
| M3 | Limits tied the open join to the one-stiffness problem without a record source | now quotes BHS1's own reason (the holding force, rule 6 / P16, P14, physics not in the action) and points to FCN1 only as the companion note |
| M4 | "between the horizons" holds only for Lambda > 0 with both horizons present; the certified set is r > 0, 0 < f < 1 for every Lambda | abstract and description now state the set and give "between the horizons" as the Lambda > 0 case; DRV1's scope stays verbatim |

## Should-fix

| # | item | done |
|---|---|---|
| S1 | abstract read as unconditional | "conditional on one cited textbook statement of general relativity" added (abstract and description) |
| S2 | symmetry hypothesis attached to the matter part in the box | box now: matter result for every admissible variation; hsym only for the gravity part |
| S3 | box omitted hsym and compact support in the comparison | added |
| S4 | box and Section 2 disagreed on K | box: K != 0, "the Lean statement carries no hypothesis on K" |
| S5 | no delta-T term explained in the chart identity; base-jet conditions of (a) | sentence added after eq. (4); conditions added to (a) |
| S6 | why the horizon is excluded | Section 3: restriction of the certified domain, not a coordinate singularity |
| S7 | "dropped from rest far away" only for Lambda = 0 | now unit Killing energy (u_T = -1), rest at infinity for Lambda = 0 |
| S8 | "Lean cannot state the Einstein-Hilbert variation" too strong | now "not formalized here", with the reason |
| S9 | "predicts nothing that GR does not" broader than proved | now "on this background"; perturbations OPEN |
| S10 | the quote "That is de Sitter with Lam > 0" cryptic | table row now explains the sign check |
| S11 | departure D53 never named | named in the symmetry row |
| S12 | record terms undefined (cold term, cold share, gate card, footings, lead) | one paragraph of definitions in Section 1 (no number typed) |
| S13 | khronon citation; Carroll reference version; Gullstrand issue; stealth references are the note's context | Blas, Pujolas & Sibiryakov JHEP 04 (2011) 018 added; Carroll entry now v1; "no. 8" added; the stealth comparison marked as this note's context, not the record's |

## Recommendation carried to the publish step (not a fix in the kit)

The equation numbers and pages of Carroll's notes rest on one reading of the PDF by the lead (departure D52); this is
the note's only external citation. Before deposit, the author should check (4.54)-(4.67) and pp. 114-116 against
arXiv:gr-qc/9712019v1. The kit fetches nothing.
