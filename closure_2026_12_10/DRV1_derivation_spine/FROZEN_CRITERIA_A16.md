# DRV1 addendum A16: frozen criteria (BHS1 A5 on S18; SOB1 A4 on S14b; three records beside)

Carl's decision (2026-12-10). Written and committed alone, before any check or edit of A16. Information only: adopts
nothing, changes no gate word. kappa = 1/2, X = 5.41 and L* stay FITTED. The criteria of A9, A14 and A15 are frozen
and are not edited. No new word is frozen here: A16 uses A9's words (reading 1) and A14's disclosed word exactly as
A14 froze it (reading 2), and reports both.

Disclosed: before freezing, the following were read. No check below has been run.
- The patches `BHS1_A5_S18_PATCH.md` and `SOB1_SPINE_PATCH.md` section A4.
- The statements of `BHS1.A5.CovariantELForm`, `stealth_covariant`, `stealth_solves_A_covariant`,
  `SOB1.Torus.FormDomain` and `chain_modulo_formDomain`.
- The head of SOB1's `RESULT_A4.md`.

Hash note: BHS1 A5's criteria are 1e682f331c on origin/main. The same file, byte-identical, is in local commit
347bd931aa, which the result message cites. The result is 9d375de0a4 on origin/main.

## A14's word, restated (not changed)

**PROVED MODULO NAMED CLASSICAL THEOREM** requires all of the following:
- every step is in Lean with standard axioms, except one theorem from the published literature;
- that theorem is named with author, year and theorem number;
- it is carried as an explicit `Prop` hypothesis whose statement is in the file;
- its structure conditions are proved.

A premise that also contains a CAS-checked or numerically checked step does not qualify, nor does an unproved
hypothesis that is not that literature theorem.

## 1. BHS1 A5 (criteria 1e682f331c, result 9d375de0a4) on row S18

**Check.** Run `#print axioms` here on these four theorems:
- `BHS1.A5.sds_einstein`
- `BHS1.A5.stealth_covariant`
- `BHS1.A5.stealth_solves_A_covariant`
- `BHS1.A5.Q_one`

Also confirm:
- `BHS1/Covariant.lean` has 0 sorry and declares no axiom;
- `CovariantELForm` is a `def ... : Prop` that enters only as a hypothesis;
- the MUTATE output on disk records a failure.

Peak RSS cap: 6 GB. If the check cannot be run under the cap, it is recorded as a departure. In that case BHS1's own
output stands as the authority, alongside the static checks, and nothing is upgraded on the strength of a check not
run here.

**Reading 1 (A9's words; the row word).**
- A premise carried as a hypothesis is not PROVED under A9, so **S18 stays OPEN**.
- The reason narrows, because Palais's step, the ansatz restriction and the total-derivative drop are gone. The new
  reason: the identification of `Eg`, `ET`, `EP`, `Elam` as (A)'s Euler-Lagrange equations is the named premise
  `CovariantELForm`. That premise covers:
  - Hilbert's variation of sqrt(-g)(R - 2 Lam);
  - the mu_K term's algebraic variations, CAS-checked;
  - the P terms' linearity and the P equation, CAS-checked.
- What Lean proves: these equations vanish on the PG Schwarzschild-de Sitter chart in all components, for every
  gamma_L (every L*), Lambda, M, mu_K, K != 0.

**Reading 2 (A14's word).**
- The word applies to S18 only if the premise's whole content is Hilbert's theorem. That would need the mu_K and P
  variations to be Lean theorems.
- `CovariantELForm` bundles Hilbert's variation with CAS-checked matter variations, so the expected answer is: **the
  word does NOT apply**.
- Reading 2 then reads: "4-D covariant equations PROVED on the chart; EL identification = named premise (a literature
  theorem plus CAS-checked algebraic variations)". This is not a new word.

**Side note, words unchanged.** A2's Lambda-branch numbers stay NOT COMPUTED for gamma_L > 0.

## 2. SOB1 A4 (criteria 5b630bc96f, result 3d3aa12ea6) on row S14b

**Check.** Run `#print axioms` here on the 13 declarations listed in `sob1_a4_axioms.lean`. Also confirm:
- `SOB1/Torus.lean` has 0 sorry and no axiom;
- `FormDomain` is a `def ... : Prop` that enters only as a hypothesis;
- the MUTATE output on disk is as predicted.

Reading check, frozen now: read the proof of `chain_modulo_formDomain` and record which parts of `FormDomain` it
uses.

**Reading 1 (A9's words).**
- S14b's statement is G8b's chain on the physical domains. Those are the graded shell (bounded), with R^3 as the
  limit. On R^3, G8b's chain is OPEN, with no gap.
- A9 has no domain-restricted PROVED, so **S14b stays OPEN**.
- The residual text is replaced as the patch proposes: H-W, H-R, H-T are DISCHARGED ON T^3 for constant media.

**Reading 2 (A14's word, and domain-restricted sub-statements reported as A14 did for S2b-box).**
- **(a) S14b-T3** (G8b's chain on T^3, constant media, complex scalars). Every step is in Lean with standard axioms
  and no premise, so the sub-statement is **PROVED (on T^3 only)**. It is reported beside the counts, never in them.
- **(b) S14b-bounded.** A14's word applies only if two conditions hold:
  - `FormDomain`'s whole content is one literature theorem with author, year and theorem number;
  - no other unproved hypothesis remains.

  The medium's pointwise-to-operator bound is carried as a hypothesis (hlo, hhi on M). If it is an input bound on the
  medium of the kind any PROVED theorem assumes, it does not block. If it stands for an unproved step from the
  pointwise medium of the physical problem, it blocks. Decided by reading the patch's own description, which calls it
  "the pointwise-to-operator bound of the medium", a step. So the expected answer is that the word **does NOT apply**.
  A chapter citation without a theorem number also fails A14's naming condition.
- **(c) R^3:** OPEN.

## 3. Records beside, no count change, no word change

Each is recorded in A16's section only, with hashes. None is re-run or graded:
- **DCS1** aa4f65ce5e: in Lean, at mu_K = 0 A13's well-posedness wall is removed on every box. The physical sector is
  EXCLUDED by data, per DCS1.
- **KGD1** e9b4b6a8fe: the data do NOT DECIDE between kappa = 1/2 and 0.4607 (a gate needs about 4 % on a0). kappa
  stays FITTED.
- **FDP1** b5a2b2fa16: under linear response, action (A) forbids Model U's charge transfer, f <= 1 (Lean).

## Hygiene

- No edits to BHS1, SOB1, DCS1, KGD1 or FDP1 files; no lakefile edit.
- Explicit-path commits and lane-limited replay.
- Peak RSS <= 6 GB, LEAN_NUM_THREADS=2.
- No quotes of Carl's words. Verdict first.
- Counts expected unchanged:
  - 26 PROVED, 1 PROVED-DISCRETE, 1 COMPLETE-WITH-NUMERICS, 2 POSTULATE, 1 FITTED, 3 OPEN, plus S18 OPEN;
  - SPINE CLOSED NO, SPINE COMPLETE NO.
