# BHS1 addendum A8 — RESULT: equation-level locator for Hilbert's variation

Criteria: `FROZEN_CRITERIA_A8.md` (committed alone first). Carl's decision (2026-12-11). Information only: adopts
nothing, changes no gate word, edits no DRV1 file. kappa = 1/2, 5.41 and L* stay POSTULATE-FITTED.

## Verdict

**LOCATOR EXACT.**

- `HilbertIntegrated` is Carroll's eq. (4.66), with three changes:
  - the Lambda term added through (4.65), which Lean proves as `Sg_line`;
  - a factor 1/(4K) on both sides;
  - variations restricted to a subclass of Carroll's.
- One extension had to be removed. The A7 premise also covered non-symmetric delta G^mn. A symmetry hypothesis
  `hsym` now removes it. The frozen guess (EXACT after a symmetry hypothesis) held.
- Word proposed for S18: **PROVED MODULO HILBERT (cited by equation: Carroll gr-qc/9712019 (4.66); D41 proved).**

## Locator

Sean M. Carroll, "Lecture Notes on General Relativity", arXiv:gr-qc/9712019v1 (3 Dec 1997, only version), chapter 4
"Gravitation", printed pp. 114-116. The equations used are:
- (4.54)-(4.55): S_H = int d^n x sqrt(-g) R.
- (4.56): delta S = (dS)_1 + (dS)_2 + (dS)_3.
- (4.60): delta R^r_mln = nabla_l delta Gamma^r_nm - nabla_n delta Gamma^r_lm.
- (4.61): (dS)_1 is a total covariant divergence, zero by Stokes.
- (4.65): delta sqrt(-g) = -(1/2) sqrt(-g) g_mn delta g^mn.
- (4.66): delta S = int d^n x sqrt(-g)(R_mn - (1/2) R g_mn) delta g^mn.
- (4.67): the functional-derivative form.

The printed (4.57) carries an index typo and is not used. The original is Hilbert, Nachr. Ges. Wiss. Goettingen,
Math.-Phys. Kl. (1915) 395-407.

The locator is in the docstrings of `BHS1.A7.HilbertIntegrated` (`BHS1/Stationary.lean`) and
`BHS1.A6.HilbertVariation` (`BHS1/Variations.lean`).

## Term-by-term comparison with (4.66)

| item | Carroll (4.66) | `HilbertIntegrated` | relation |
|---|---|---|---|
| dimension, measure | int d^n x sqrt(-g) | int over X = R^4 of `Sg (j0 x).G`, with `Sg_j0`: sqrt(-g) = r^2 sin theta | n = 4; same |
| varied variable | delta g^mn | `δ.G m n`, the variation of the inverse-metric slot G^mn | same |
| symmetry | g^mn symmetric, so delta g^mn symmetric | A7: any delta G (extension). A8: `hsym : δ.G a b x = δ.G b a x` | extension removed |
| contraction | (...)_mn delta g^mn | `Ein m n x * δ.G m n x`, summed over m, n | same |
| Ricci convention | R_mn = R^l_mln, with delta R^r_mln as in (4.60) | `Ric b c` = d_a Gam^a_bc - d_c Gam^a_ba + Gam^a_ae Gam^e_bc - Gam^a_ce Gam^e_ba | same (see below) |
| Lambda | not in (4.54)-(4.66) | `Ein` = R_mn - (1/2) R g_mn + Lam g_mn, from -2 Lam sqrt(-g) varied by (4.65) | added through a Lean lemma |
| normalisation | S_H = int sqrt(-g) R | gravity action int sqrt(-g)(R - 2 Lam)/(4K) | both sides times 1/(4K) |
| variations | "vanish at infinity" for (4.61) | smooth (`ContDiff R top`), compact `tsupport` inside the chart domain D6 (`VarOK`) | subclass (premise weaker) |
| meaning of delta S | first-order change of S | `dSgrav δ`, an abstract number. Lean defines no gravity action, so the premise identifies dSgrav with Carroll's delta S | this identification is the cited content |

Ricci convention, in detail:
- Lean's `Ric` is the contraction R^a_bac of R^r_sln = d_l Gam^r_ns - d_n Gam^r_ls + Gam^r_lk Gam^k_ns
  - Gam^r_nk Gam^k_ls. Its variation is (4.60) exactly as printed.
- Sign check: A5's `sds_einstein` gives `Ein` = 0 for f = 1 - 2M/r - Lam r^2/3. That is de Sitter with Lam > 0, so
  the Ricci sign and the Lambda sign agree with the standard convention. A flipped Ricci sign would need Lam < 0
  for de Sitter.

Nothing in the premise is outside (4.56)-(4.67) together with Lean's own (4.65).

## Lean changes

- `HilbertIntegrated` gains the hypothesis `(∀ a b x, δ.G a b x = δ.G b a x) →`.
- `stealth_stationary` and `stealth_action_stationary` gain `hsym`.
- The matter theorems (a)-(d) are unchanged; they hold for any delta G, symmetric or not.
- The docstrings carry the locator.
- The module header of `BHS1/Stationary.lean` replaces the section-level locators.

## Checks

| check | result |
|---|---|
| lakefile.toml | re-read; not edited (the BHS1 lib already exists) |
| `lake build BHS1` (`bhs1_a8_build.out`) | exit 0, 54.5 s; maximum RSS 6.51 GB, peak memory footprint 336 MB |
| axioms (`bhs1_axioms.out`) | 122/122 `[propext, Classical.choice, Quot.sound]`; zero sorry |
| A7 MUTATE twin rerun (`bhs1_a8_mutate_lean.out`) | exit 1, at the same two places |

## Departures

D52-D53 in `DEPARTURES.md`.

## Patch

`BHS1_A8_S18_PATCH.md` (NOT APPLIED).
