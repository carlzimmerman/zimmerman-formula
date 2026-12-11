# DRV1 addendum A15: frozen criteria (BHS1 A4 on S18; HCK1 on S12d and candidate P18)

Carl's decision (2026-12-10). Written and committed alone, before any check or edit of A15. Information only: adopts
nothing, changes no gate word. kappa = 1/2, X = 5.41 and L* stay FITTED. A14's criteria are frozen and are not
edited.

Disclosed: before freezing, the two lanes' patches were read (`BHS1_A4_S18_PATCH.md`, `HCK1_S12D_PATCH.md`), along with
the statement of `BHS1.A4.PalaisStaticSpherical` and HCK1's theorem list. No check below has been run.

## 1. BHS1 A4 (criteria 94a7967df8, result 057e79fd86) on row S18

- **Check.** `#print axioms` here on `BHS1.A4.stealth_reduced_EL`, `BHS1.A4.stealth_solves_A` and
  `BHS1.A4.eh_total_derivative`. Confirm `PalaisStaticSpherical` is a `def ... : Prop` entering only as a hypothesis,
  and that `BHS1/Reduced.lean` has 0 sorry. If a check fails, S18's text is unchanged.
- **Reading 1 (A9's words; the row word).** A covariant step carried as a hypothesis is not PROVED under A9, so
  **S18 stays OPEN**. Its reason is updated: the reduced Euler-Lagrange system is now Lean, so the OPEN reason is no
  longer "a CAS step with no named postulate". It becomes "the covariant-to-reduced step is the named premise
  `PalaisStaticSpherical`".
- **Reading 2 (A14's disclosed word, one word for both rows).** PROVED MODULO NAMED CLASSICAL THEOREM applies only if
  the premise's whole content is one theorem from the published literature, named with author, year and theorem
  number. A step checked by CAS or numerics is not such a theorem.
  - `PalaisStaticSpherical` bundles three steps: restriction of (A) to the ansatz, dropping a total derivative, and
    Palais's symmetric criticality (Palais 1979).
  - The rule: if the restriction and total-derivative steps are each Lean theorems or literature theorems, the word
    applies. If either rests on CAS or numerics (BHS1's K0), the word does NOT apply, and reading 2 is "reduced EL
    PROVED; covariant step = named premise (literature theorem plus a CAS-checked restriction)", not a new word.
  - A15 freezes no further word. The patch's "PROVED MODULO NAMED POSTULATE" is not an A9 or A14 word and is not
    used.
- **Side note recorded on S18, words unchanged.** A2's Lambda-branch numbers are NOT COMPUTED for gamma_L > 0.

## 2. HCK1 (criteria e8978a6eb2, result 588db0e449) on row S12d and candidate P18

- **Check.** `#print axioms` here on HCK1's Lean theorems. Confirm 0 sorry, and that the MUTATE file fails.
- **Grading.** Reading 1 (A9's words) is expected to leave **S12d OPEN**. The moving-source inconsistency of P18 and
  the P18H completion come from sympy (D1), and P18 is not adopted. The residual texts (e) and (f) are replaced as the
  patch proposes, if the check passes.
  - P18 gets HCK1's note: inconsistent for moving sources at mu_K != 0; static reading excludes the constant-mu_K
    branch, mu_K <= 1.417e5 / Mpc (Lean); data word NOT DECIDED; P18H is a different postulate.
  - The A14 word is not applicable: HCK1 has no classical-theorem premise.

## Hygiene

Explicit-path commits, lane-limited replay. No edits to BHS1 / HCK1 / SOB1 files. No lakefile edit. Peak RSS <= 6 GB,
LEAN_NUM_THREADS=2. No Carl quotes. Verdict first.
