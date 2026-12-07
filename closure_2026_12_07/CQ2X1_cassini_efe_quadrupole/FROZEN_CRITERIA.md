# CQ2X1 frozen criteria: the standing law's Cassini EFE quadrupole, Neon's pincer, and the SPARC side on SPD1's grader

Committed alone, before any CQ2X1 number. Opened on the owner's "Both" (relayed 2026-12-07). Not blind: the record
already holds the unscreened standing-law Q2 (ARA3 calibrate 3.114e-26 / 3.480e-26 at 1.778e-10, `RECORD_CHECK.md`),
so the hand guess is FAILS on both footings. kappa = 1/2 FITTED. Footings never pooled: canonical a0 = 9.3603e-11,
alt a0 = 1.1312e-10 m/s^2. GM_sun = 6.67430e-11 x 1.98892e30 (the record's f24 / ARA2 value). Adopts nothing.

## Scope

The **unscreened** standing law read as an AQUAL theory in the Solar System:
div[mu(|grad Phi|/a0) grad Phi] = 4 pi G M_sun delta^3, grad Phi -> -g_ext zhat, mu_1(x) = x/(1+x) (so that
mu(g/a0) g = g^2/(a0+g) = g_N in spherical symmetry). Form B (adopted) is screened inside L* and is NOT graded here;
its G1 row stands as on the record. Nothing here changes a gate word of form B.

## Solvers (both read-only imports, nothing edited)

- **S-A (primary):** ARA2's `closure_2026_12_03/ARA2_bare_law_relativistic_action/q2_aqual_new.py`
  (`Grid`, `solve`, `quadrupole`, `q2_si`), production grid Grid() = (ns 300, nt 96, r 0.01-1000 r_M).
- **S-B (independent second calculation):** the record's `qwen_claude_field_theory/theory_2026/aqual_solver_2026.py`
  as used by f24 (Grid(1e-4, 1e4, 512, 128), q_zz = |2 c2| from `multipoles`).
- Q2 = (3/2) |q_zz| a0^(3/2) / sqrt(G M_sun) [s^-2] (DHF24 Eq. 10; Milgrom's sign: q < 0 is Q2 > 0).

## Fields

- Primary (graded): g_ext = 1.778e-10 m/s^2 (ARA3 G1 field), read as the actual field.
- Information: Neon's e_tot = 2.03 at canonical a0, i.e. g_ext = 1.9001e-10 on both footings (eta = 2.03 canonical,
  1.6797 alt); 2.078e-10; 2.32e-10.

## Bound

Hees et al. 2014 (PRD 89, 102002, Eq. 12): Q2 = (3 +- 3)e-27 s^-2, 1 sigma. Two-sigma upper line **9.0e-27**.
Printed beside it: sigma = (Q2 - 3e-27)/3e-27 (Eq. 12 sign) and (Q2 + 3e-27)/3e-27 (Table 1 sign); Park 2026 two-sigma
ceiling 5.2e-27 (the record's G1 line).

## Controls (any FAIL -> the word for the affected rows is GRADER FAILED)

- **C1 Newton:** mu = 1 on S-A gives |q_zz| <= 1e-6.
- **C2 ARA3 reproduction:** S-A, mu_1 at eta = 1.778e-10/a0 reproduces ARA3's |q_zz| 0.2642 (canonical) and 0.2221
  (alt) to 1e-3 relative.
- **C3 Milgrom 2009 exact AQUAL (Table 1, parentheses), mu_2 = x/sqrt(1+x^2):** S-A gives |q| within 10 % of 0.10,
  0.12, 0.12, 0.12 at eta = 1, 1.5, 2, 3.
- **C4 Milgrom 2009 analytic large-eta limit (Eq. 26) q = -eta^(-7/2)/30** for the limiting mu_inf, approximated by
  mu_n with n = 40: S-A |q| within 25 % of eta^(-3.5)/30 at eta = 3 and eta = 5.
- **C5 deep-MOND direction (Milgrom 2009 Sec. V, no closed formula exists):** S-A, mu_1: |q(0.1)| < |q(0.5)| < |q(1)|.
- **C6 grid ladder (S-A, mu_1, primary field, both footings):** rungs (150, 48), (300, 96), (450, 144); top two rungs
  within 2 %, and the production rung within 2 % of the finest.
- **C7 second calculation:** S-B, mu_1 at the primary field: |q_zz| within 5 % of S-A on each footing.
- **C8 Neon cross-checks (information; REPRODUCED / NOT REPRODUCED, no grading consequence):** at e = 2.03 canonical:
  standing law Q2 = 3.33e-26 within 5 %; mu_3 and mu_4 (mu_n = x/(1+x^n)^(1/n)) at Neon's +1.7 / +0.6 sigma (Q2 = 8.1e-27,
  4.8e-27) within 1.0e-27; Saturn's perihelion rate from a constant inward anomaly of a0 (canonical),
  d varpi/dt = -sqrt(1-e^2) a0 / (n a) (a = 9.5826 AU, e = 0.0565, P = 29.457 yr), within 2 % of -6322 mas/cy.

## Words (per footing, never pooled)

- **STANDING LAW Q2 PASSES CASSINI** if S-A |Q2| <= 9.0e-27 at 1.778e-10 and C1-C7 pass; **FAILS CASSINI** if > 9.0e-27
  and C1-C7 pass; **GRADER FAILED** otherwise.

## Information families (no word for the theory)

- **n family:** mu_n, n in {1, 2, 3, 4, 5, 10}; Q2 at the primary field and at e = 2.03; Cassini-pass = |Q2| <= 9.0e-27.
- **Cutoff family (Neon's formula is not on the record; two PROPOSED readings):** 1 - mu_c(x) = exp(-(x/u_c)^p)/(1+x),
  p = 2 (deep limit kept to first order) and p = 1 (deep normalisation shifted by 1/u_c), u_c in {3, 5, 10}. A member
  whose x mu(x) is not strictly increasing on [1e-6, 1e6] is NOT WELL-POSED and is not solved.
- **SPARC side on the record's grader:** SPD1's `grade_set` logic (`closure_2026_12_07/SPD1_sparc_primary_distances/spd1.py`,
  QX8 loader, `fit_one`, `pooled`, per-galaxy U fit, footing a0 FIXED, all 175 galaxies, catalogue distances, seed
  20261106), generalised only in nu: nu_K(y) = x/y with x mu_K(x) = y solved numerically.
  - **K-S1:** with K = mu_1 the generalised grader reproduces SPD1 / QX11 to 1e-9: t_ex +0.170 / +0.090, S_ex 0.056047 /
    0.055826 (else SPARC side GRADER FAILED).
  - Statistics per kernel: S_law (algebraic, own nu; exact for spherical) and S_ex with the standing law's exact-field
    correction T borrowed from QX8's parts (labelled BORROWED-T; T was solved for mu_1 only). Tilts t_law, t_ex.
  - Shift: Delta S and Delta t vs mu_1 on the same footing; and Neon's metric max |log10 nu_K - log10 nu_1| over
    y in [0.01, 10] (2001 log points).
  - G10a line (GTL1, SPD1): rms <= 0.0660 and median U in [0.50, 0.80].
- **Pincer on the grader (per footing, information):** HOLDS if every family member that passes Cassini at the primary
  field on that footing FAILS G10a on S_law; DOES NOT HOLD on this grader if some Cassini-passing member PASSES G10a on
  S_law. f28's profiled verdict is quoted beside it, not overwritten.

## MUTATE twin

`cq2x1.py --mutate` plants a units defect inside the kernel (mu evaluated at x/2, i.e. a0 doubled inside the solver
and the grader). Pass condition for the twin: C2 and C3 FAIL and K-S1 FAILS (run exit 1).

## Lean

`CQ2X1.lean` certifies the words' arithmetic from the printed numbers (decide on scaled naturals); exit 0.
`CQ2X1_MUTATE.lean` states a flipped word and must fail (exit 1).

## Compute

`nice -n 15`, OMP_NUM_THREADS=1. kappa = 1/2 FITTED. Adopts nothing.
