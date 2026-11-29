# FBC1: form B in one Lean file

**CERTIFIED as mathematics: 86 theorems, compile exit 0, standard axioms only, 90 of 90 mutants fail.
NO COMPLETION as physics: the end state is a hypothesis, the conversion that would produce it is not formalised at
all, and kappa and the share stay fitted.**

kappa = 1/2 FITTED; not theory closed. Adopts nothing. Untracked (commit freeze until Gaia DR4, 2026-12-02);
nothing committed, nothing pushed. Prepared for a Zenodo deposit on the owner's word of 2026-11-20 ("publish to
zenodo but dont push to repo"); once issued, the DOI is in `deposit/DEPOSIT_RECORD.md`. Not a lane with data: no
criteria, no label on any row, no scorecard word, count or row list changes. Not a second closure statement: the record's closure statement is
`closure_2026_11_15/BCS1_bounded_closure_statement/BOUNDED_CLOSURE_STATEMENT.md` and stands as written.
Cold dark energy is a gravitating field component, never a particle. Nothing here says the data favour the framework.

The owner asked for the entire theory, complete, certified in Lean, in one shot.

## The answer

1. **Certified.** `FBC1.lean` writes the algebra and calculus of the adopted form (form B) for a point mass or a
   round system as one set of definitions and theorems, and Lean accepts all 86.
2. **What "in one file" means here.** Each statement the file makes carries one of five tags: a theorem (86); a
   fitted constant (kappa, and the share 5.41); a rule that is not a solution (the hot branch); the missing sixth
   rule (candidate arithmetic only, NOT ADOPTED); or a hypothesis (`StandingEndState`, section 9).
   Not in the file: the covariant equations (E1) to (E6), rule 1's field content, discs, external fields and the
   screening term gamma_L.
3. **Not completed.** Lean checks that conclusions follow from rules. It cannot supply a rule. The missing piece is
   unchanged from the closure note of 2026-11-20: cold dust must turn into the law's standing halo as it settles, and
   nothing in action (A) does that. Nothing in this folder derives it, and no mechanism is proposed here.
4. **The recent Lean record of the form compiles today.** The 89 certificate files recompiled are the 75 in the
   lane folders of 2026-11-07 to 11-20 and 14 kept in `fable_independent_2026/lean_2026` (the QX files of
   2026-11-06, MK1, MK2, GRW1). They hold 943 theorems and lemmas and recompile on the same build, 89 of 89 with
   exit 0. Other older certificates and the mutation twins were not recompiled.

## What the file contains

Names are the theorems in `FBC1.lean`. Sources: CF = `closure_2026_11_13/CJ1_candidate_completion/COMPLETED_FORM.md`,
EQ1 = `fable52_push/EQ1_cold_dark_energy_equations/EQUATIONS.md`,
SLR1 = `closure_2026_11_20/SLR1_second_law_requirements/REQUIREMENTS.md`,
BCS1 = the closure statement named above, a0kit = `a0kit/a0kit.py`,
LFS1 = `closure_2026_11_10/LFS1_leafwise_flux_supply/RESULT.md`.

| part | theorems | what is proved | source |
|---|---|---|---|
| 1 The law, g^2 / (a0 + g) = g_N | L1, L2 | the root solves it and is the only nonnegative solution | CF rule 4 |
| | L3 to L6 | zero for no baryons; g_N <= g < g_N + a0; strictly increasing in g_N; increasing in a0 | |
| | L7 | g_c g = a0 g_N; 0 <= g_c < a0; g_c = a0 g / (a0 + g) | EQ1 section 6 |
| | L8 | the mu form and the nu form | EQ1 sections 5, 6 |
| | L9 | limits, as limits: g / g_N tends to 1 and g_c to a0 at high acceleration; g^2 / (a0 g_N) tends to 1 at low | |
| | L10 | around a point mass v^4 = G M (a0 + g) exactly; v^4 tends to G M a0 | EQ1 section 6 |
| 2 The scale | K1, K2 | a0^2 = kappa^2 c^2 G rho; at kappa = 1/2, Lambda = 32 pi a0^2 / c^4 | CF rule 4; a0kit |
| | K3, K4 | (c H / a0)^2 = 8 pi / (3 kappa^2) for every density; kappa = 1/2 iff Z^2 = 32 pi / 3 | a0kit |
| | K5, K7 | footing ratio 1 / sqrt(Omega); a0 follows sqrt(rho_DE) | a0kit; CF rule 4 |
| | K6 | pressure scale and column density at kappa = 1/2 | EQ1 section 6 |
| | K8 | arithmetic: kappa 1/2, H0 67.4, Omega_Lambda 0.6847 give 9.3603e-11 < a0 < 9.3604e-11; Omega = 1 gives 1.1312e-10 < a0 < 1.1313e-10 | CF rule 6 (H0, Omega_Lambda); BCS1 (the footings) |
| 3 The halo of a round system | P1 to P3 | g around a point mass; enclosed cold mass X(x) = [sqrt(1 + 4 x^2) - 1] / 2; X g = a0 | EQ1 section 6 |
| | P4, P8 | x - 1/2 < X < x; x^2 - x^4 <= X <= x^2; X strictly increasing; X < x^2 (the cap, for the law's halo around a point mass only) | EQ1 section 6 |
| | P5, P6 | X = R iff x^2 = R (1 + R); 59.502 < X(60) < 59.5025 | EQ1 section 6; SLR1 W2 |
| | P7 | dX/dx = 2 x / sqrt(1 + 4 x^2), positive and below 1 | EQ1 sections 4, 6 |
| | P9 | the capped halo: the law inside x_t = sqrt(Xs (1 + Xs)), the share outside, field continuous, a0 / Xs at the junction; no charge, no halo | EQ1 section 6; CF rule 5 |
| | P10 | the same cap in SI for a point mass; a charge under that cap is inside its own horizon only above c^4 / (4 G a0) | SLR1 W3 (its general form is not proved) |
| 4 Law sector of action (A) | A1 to A3 | W'(p); stationarity gives K\|P\| = a0 u / (1 + u), below a0 for every field; eliminating P gives J | EQ1 section 2 |
| | A4, A5 | J'(A) = (1 - mu) A / K, which is \|P\|; mu(g / a0) g = g_N is the law | EQ1 sections 2, 5 |
| | A6 | the stress identity, radial form, for any round profile: an identity of the law sector, which does not use the field equation | EQ1 section 5 |
| | A7 | an isothermal profile's pressure gradient balances v^2 / r exactly when sigma^2 = v^2 / 2; with v^4 = G M a0 that is (1/2) sqrt(G M a0) | EQ1 section 6 |
| 5 The falling clock | C1 to C3 | w = (Q - 1) / (Q + 1); c_s^2 = (Q - 1) / Q; conservation gives w = w0 / (w0 + a^3), w0 = I0 / (4 mu^2) | EQ1 section 3 |
| | C4, C5 | w(a) <= eps iff mu^2 >= I0 (1 - eps) / (4 eps a^3); with I0 4.037e-8 and z 3400 the line lies between 198 and 199 per Mpc; w is larger earlier | EQ1 section 3; SLR1 W1 |
| | C6 | a standing clock in a well carries dust 2 mu^2 (-Phi) / I0 times the mean | EQ1 sections 3, 5 |
| 6 Wall W1 as logic | W1a, W1b, W1d | no one constant and no one-key stiffness meets an early floor above a galaxy ceiling; the record's lines leave no value | SLR1 W1 |
| | W1c | scope only: W1a and W1b do not exclude a stiffness with a second variable. A statement about functions, with no dynamics. Every such key tried on the record fails, and it says nothing about W2 or W3 | SLR1 sections 4, 5 |
| 7 Amount, hot branch | B1, B2 | the halo to 60 r_M is 10.99 to 11.0 times the share; the own share ends it at 5.88 to 5.89 r_M | SLR1 W2 |
| | R1 | retained fraction and total mass of the hot branch | CF rule 5 |
| 8 Candidate rule 6, NOT ADOPTED | J1 to J3 | the speed intersection v = a0 / (10 q H); the same-radius ratio is 1 at v_200 = q v* / (q - 1); 668.5 to 668.6 and 807.9 to 808.0 km/s | CF rule 6 |
| 9 The end state, as a hypothesis | Z1 | IF a region's charge ends in the standing state with nothing beyond, the junction radius is forced and the profile is the capped law | EQ1 section 6 |
| | Z2 | such a profile exists as a static shape | BCS1 section 4 ("The standing state exists.") |
| | Z3 | IF it holds, the field is the law inside and Newton for M_b (1 + Xs) outside | EQ1 section 6 |
| | Z4 | IF the share beyond the junction is carried by the polarization, the action's polarization law needs a clock acceleration a0 Xs / (x^2 - Xs) there: the field at the junction, positive and below the field beyond it | LFS1 ran this branch (its MU3) and its verdict stands; only the closed form is added here |

## The hypothesis, and what the record already says against it

`StandingEndState Xs M xt` says: the law's halo inside a junction, the whole share inside it, nothing beyond. It is
EQ1 section 6's capped halo for an isolated round system with mu_K = 0 and gamma_L = 0. It is an enclosed-mass
profile and nothing more. It leaves out everything BCS1 section 6 lists as missing (a flow of the action that carries
the charge in, the transition of finite width, the conserved current's interface condition, the equation for the
clock behind a fold), the standing clock's own dust, neighbours and external fields; and the share Xs is an input
rule, not an output.

On the record the flow does not reach it (COL1 BREAKS DOWN; CSD1 SHORT; GCR1: at least 99.8 % of the delivered charge
stays dust). And in action (A) its second clause is itself in question. LFS1 (2026-11-10, ILL-POSED): a static
region whose edge lies in free-falling clock has zero polarization charge in total, by Gauss, so from outside it
shows only its baryons, and the clock's acceleration jumps from the field to zero at the edge. LFS1 also ran the
other branch, the polarization continued past the edge (its mutation MU3): the edge row then passes and the label
stays ILL-POSED, because a static halo cannot grow and its charge has to be carried in by the clock's flow. Z4 adds
only the size of the hold that branch needs: the clock outside held at A = a0 Xs / (x^2 - Xs), between standing
and free fall. It does not get past LFS1's verdict, a held clock is not shown to avoid LFS1's wall, no lane has
graded its reading, and it is not a mechanism.

## What the file does not certify

- **Physics.** No data row, no label, no pass. Lean checks deduction; whether galaxies obey rule 4 is the scorecard's
  business, and the scorecard is unchanged.
- **kappa and the share.** Both are fitted. kappa is an argument of `a0of`; 5.41 appears only as a literal inside
  arithmetic. K3 holds for every density, so the match of a0 to c H is an identity once kappa is chosen, not a test.
- **The conversion.** Not formalised, even as a hypothesis. Only its outcome is, and only as a hypothesis.
- **The covariant equations.** (E1) to (E6) of action (A) are not formalised: Mathlib has no general relativity.
  Parts 4 and 5 certify their weak-field static and expanding-background reductions.
- **Wall W3 in general.** SLR1's W3 bounds the charge inside any surface for any flow. Only its pointwise part (A2:
  the polarization is below a0) and the point-mass case (P4, P10) are proved; the Gauss step is not formalised.
- **The missing sixth rule.** Part 8 is arithmetic of the candidate, which is NOT ADOPTED.
- **Inputs.** A decimal theorem certifies arithmetic on the quoted inputs, not the inputs.

## Checks

| check | result | file |
|---|---|---|
| certificate compiles | exit 0, Lean printed nothing | `compile.txt` |
| axioms of each of the 90 declarations | propext, Classical.choice, Quot.sound only; no sorryAx | `compile_AXIOMS.txt` |
| mutation twin: one altered statement per theorem, same proof | exit 1; 90 of 90 mutants fail; 100 errors, every one inside a mutant; the unchanged first part compiles | `compile_MUTATE.txt`, `fbc1_mutants.json` |
| audit by script (it also ties this note's counts to the outputs) | 24 of 24 | `fbc1_audit.py` |
| audit self-test, damaged inputs | 15 of 15 caught | `fbc1_audit.py --mutate` |
| statements spot-checked numerically outside Lean (20,000 random cases; the decimal brackets) | agree | not stored |
| existing certificates, recompiled (75 of 2026-11-07 to 11-20, 14 kept in `lean_2026`) | 89 files, 89 exit 0, 943 theorems and lemmas, 0 errors, 0 sorry; 25 files carry linter warnings (unused names, one deprecated tactic); none declares an axiom | `existing_certificates_recompile.txt` |
| independent read of the statements against the sources | see below | |

A mutant that fails shows its proof does not go through for the altered statement. Each alteration was chosen to make
the statement false, and each was checked by hand to be false; Lean does not prove that.

**The independent read.** A second session (Opus, read-only) compared every theorem statement of the first version
(85 theorems) with CF, EQ1, SLR1, BCS1 and the closure note, re-deriving the formulas by hand. It found no formula,
factor, sign or number in a theorem statement that differs from its source. It did find, and these are corrected:
one wrong formula in a comment (A4 had mu A / K for (1 - mu) A / K); a sign convention left unstated (A6); one
theorem stated more weakly than its comment (C4a, now stated with I0); a comment claiming more than its statement
(A7, now proved as stated); A6 described as holding the halo when it is an identity true for any profile; W3, Z1,
Z3 and W1c worded more strongly than what is proved; three sentences of this note that claimed too much ("every
statement of the form", "the whole Lean record", "the conversion stays a hypothesis"); and six wrong source tags.
A second pass over the corrected text, the restated C4a and A7 and the added A7b and Z4 confirmed Z4's algebra and
the account of LFS1, and found three more points, also corrected: the recompile's date range was misstated; Z4
carried a clause that reduced to 0 = 0 (removed); and Z4 was worded as if LFS1 had not run that branch (it had,
as MU3). A third pass read Z4's final comment, this note and the deposit note against the sources and found no
mismatch and no overstatement; it flagged stale counts in the deposit metadata, which were corrected before deposit.

**Removed before deposit.** The first versions carried a theorem B3 that restated the arithmetic of AMW1's primary
census (a fraction 0.0746 of baryons in galaxies). The closure note's version 1.1, deposited the same afternoon
(DOI 10.5281/zenodo.24405672, note IMF1), found that this census had counted the total-flux correction twice; on
the pinned scale the census admits both sides. B3 was removed, not restated: AMW1's and IMF1's own certificates
carry that arithmetic. The count went from 87 to 86 theorems.

Two readings the arithmetic makes exact: the CMB coldness line quoted as "at least 198" per Mpc is 198.26 on its
own inputs (C4b brackets it between 198 and 199); and the record's footings 9.3603e-11 / 1.1312e-10 are what
kappa = 1/2 gives with H0 67.4 and Omega_Lambda 0.6847 (K8). `a0kit.footings()` returns 9.3542e-11 / 1.1356e-10
instead, which AMW1 and SLR2b already note in their own outputs.

## Re-run

From this folder: `python3 fbc1_build.py` (writes the twin, the axiom listing and the mutant map),
`bash run_compile.sh` (about 40 s), `python3 fbc1_audit.py`, `python3 fbc1_audit.py --mutate`,
`bash recompile_existing.sh` (about 3 minutes). Lean `v4.34.0-rc2`, the Mathlib already built in
`fable_independent_2026/lean_2026`; nothing was rebuilt or downloaded.

## Limits

- The statements are for a point mass or a round system and for the quadratic clock term; discs, external fields and
  the screening term gamma_L are not in the file (the lanes SCS2, SCS3 and QX17 carry their own certificates).
- A7 is about an isotropic pressure; A6's stress is not reduced to it here.
- W1a to W1d are logic about numbers and functions. They restate the wall; they do not prove it, and the lines they
  use are the record's.
- The recompile covers certificates, not their mutation twins, and no certificate older than 2026-11-07 other than
  the 14 kept in `fable_independent_2026/lean_2026` (the QX files of 2026-11-06, MK1, MK2, GRW1).

kappa = 1/2 FITTED; not theory closed. Adopts nothing.
