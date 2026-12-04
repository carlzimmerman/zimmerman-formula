# KHS1 FROZEN CRITERIA: a deposit kit (DRAFT) for the kappa = 1/2 status note

Committed alone, before any generator script, fact extraction or note text. Drafted 2026-12-03 on the owner's
"Yes, draft it" (to "Should I draft the kappa = 1/2 status note next?"). The draft is not permission to publish:
publishing needs a separate owner decision, committed by itself, that names KHS1 and Zenodo.

kappa = 1/2 and 5.41 FITTED. Footings (canonical / alt) never pooled. Rule 6 and P9 stay ADOPTED. Cold dark energy is a
gravitating field component, never a particle. Adopts nothing.

## 1. Scope

A short note (about 3-4 pages) that states the status of kappa = 1/2 in the law a0 = kappa c sqrt(G rho) (rho = rho_DE
on the canonical footing, rho_crit on the alt footing): it is FITTED, and four lanes of 3 December 2026 say why it has
not become a derived number. The cited lanes, all under `closure_2026_12_03/`, committed and equal on origin/main:

- KFP1_kappa_half_formula_chain: the chain to kappa = 1/2 with every step labelled, certified in Lean (KappaHalf.lean),
  and the one open premise (`VacuumSourcedPerSteradian`), which given the definitions is equivalent to kappa = 1/2.
  It has no RESULT.md; its FORMULAS.md and kfp1_audit.out are the result files.
- KVR1_vacuum_energy_rules: 19 independent physical rules for the vacuum energy and the kappa each implies.
- KAV1_action_vacuum_energy: whether form B's adopted action fixes its own vacuum energy (not blind, by its own words).
- KME1_premise_mutation_engine: a mutation engine on premise A, and a Lean independence theorem.

Related deposits, cited, not repeated: "Premise A Is a Unit" (PAS, 10.5281/zenodo.24752747), whose finding is quoted in
one sentence from its own text; any other record with a DOI receipt in the repository that the note names.

Out of scope: AZT1 (its rewording / erratum is a pending owner decision) and KAV1's section 4 consequence for a0(z),
which is the same question; the wide binaries; every gate row; any new kappa value or new rule.

## 2. What is quoted

- Every number and every lane word in the note is read by `KHS1_sources.py` from the cited lanes' committed files
  (RESULT.md, FORMULAS.md, audit outputs, Lean files) by regex; none is typed into the note. The build fills the
  note's placeholders from `KHS1_facts.json`.
- Words quoted as the lanes wrote them: CONDITIONAL DERIVATION (KFP1), NO INDEPENDENT RULE GIVES ONE HALF (KVR1),
  ACTION SUPPLIES NO RULE (KAV1), ONLY RESTATEMENTS and INDEPENDENCE CERTIFIED (KME1).
- The open premise is named exactly as KFP1 states it.
- Measured kappa values are quoted only as the lanes quote them (CFG493 0.417 +- 0.095 canonical, 0.345 +- 0.078 alt).
  Values the campaign rules say not to quote (0.551, 0.465) are not printed.
- Each lane's status is stated: criteria commit, and blind or not where the lane says.

## 3. Forbidden wording

The note, metadata and README must not say or imply: that kappa = 1/2 is derived, explained or predicted; that the data
favour, support, confirm or rule out LCDM or the framework; "cold dark matter" or "CDM-like"; that a registered word
changes; that this note adopts, retires or recommends anything. No home path, e-mail address or personal name other
than the metadata creator.

## 4. Checks (build and audit)

- Build: facts written; note compiled with tectonic offline (network denied); a Lean 4 certificate on comparisons the
  note states (each printed kappa differs from 1/2 and its closed form agrees with its decimal under rounding, counts
  add up, orderings), with a mutant in which every theorem is negated and must fail on every theorem; an archive of
  every file read plus each cited lane's FROZEN_CRITERIA / RESULT / FORMULAS / Lean files, only files tracked at HEAD,
  with a sha256 manifest. Ends "BUILD: FINAL" only if all of that holds.
- Audit (`KHS1_audit.py`): A1 build FINAL; A2 facts re-read in a fresh process equal the facts file; A3 every archived
  lane file committed at HEAD and unchanged; A4 every Lean literal equals its fact; A5 certificate compiles, mutant fails
  on every theorem; A6 page one carries the banner, the four lane words and the open premise; A7 no forbidden string
  (section 3) in note, PDF text, metadata; A8 archive = manifest; A9 metadata is a new standalone record with its
  related DOIs and banner.
- `--twin`: planted errors, each must fail at least one check.
- Publish refusal test: the publish script refuses without a committed decision file naming KHS1 and Zenodo, before any
  network call or token read.
- An independent review of the PDF against the lane files follows the build, by a reader not given this kit's
  conclusions; every fix is recorded in DEPARTURES.md.
