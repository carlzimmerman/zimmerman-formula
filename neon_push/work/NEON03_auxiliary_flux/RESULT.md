# NEON03 RESULT: is OUT1's zero energy flux a property of Eq. A or of a class? (2026-11-29)

**FLUX FOUND** (under amendment A1, pre-data): K1 K_mn P^m P^n; K2 K Pi; K3 K P^2; K4 K_mn D^m P^n; K5 K_mn P^m A^n;
K6 K P.A; K7 K^2 P^2; K8 K_mn K^mn P^2. Read literally, the criteria give **NO VERDICT**, because their printed
check KA-B3 is a false formula; A1 corrected its sign before any script ran. **Every flux found is NOT AN OUTLET**
(EXIT ZERO, no stress on a static face), on both footings.

Written by Claude (Opus 5.5) on an idea proposed by Gemini's model "Neon". It is not Neon's own work. Criteria
`CRITERIA.md`, sha256 58db0bfe18088f060b47e5ab65800ee7a86ce57d4d4e9511aab8f8f1e039c327, frozen 2026-11-29T22:44:35Z,
before any script or number. A1 (`AMENDMENTS.md`) corrects a sign in one check. It was hashed at 2026-11-29T22:45:59Z,
before any script had run. A2 and A3 are POST HOC and kept apart. Not blind. Cold dark energy is a gravitating field
component, never a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled. Adopts nothing.
It changes no rule and says nothing about the data favouring the framework or LCDM.

## 1. Words

Parts A to C are algebra and do not depend on the footing. Part D is per footing.

| item | canonical | alt |
|---|---|---|
| **Lane, criteria read literally** | **NO VERDICT** (KA-B3 as printed fails, residual 1.76) | **NO VERDICT** |
| **Lane under A1 (pre-data)** | **FLUX FOUND: K1-K8** | **FLUX FOUND: K1-K8** |
| G_I: Eq. A's terms E1-E4, and I1-I7 (any f(Q, A^2, P^2, P.A), any f(Q, P^2, Pi), (DP)^2 both ways, (D.P)^2, R^(3) P^2, P P D A) | ZERO, SHIFT-BLIND | same |
| G_K: K1-K8 (P coupled to the slices' extrinsic curvature) | FLUX, SHIFT-DEPENDENT | same |
| **Outlet reading, every FLUX term of G** | **EXIT ZERO; R_p^face = 0; NOT AN OUTLET** | same |
| G_C, reported beside the word: C1 K^2 (the khronometric lambda term) | FLUX, **EXIT NONZERO**, not sized | same |
| G_C: C2 Q^2 K (f(Q) K) | FLUX, EXIT ZERO | same |
| PC (V_m V^m, V = h n.nabla P, not auxiliary) | FLUX on 3 of 3 configurations | same |
| KA1 (OUT1's L2 from PAPER70's printed tensors), KA2, KA4, KA5, KA-T, KA-B1, KA-B2, KA-B3 (A1), KA-D | all PASS | all PASS |
| MT2 (lambda's gamma piece flipped) / MT3 (n.P = 0 switched off) | BITES / BITES | BITES / BITES |

**Priors and outcomes.** Before any number I gave these priors: FLUX FOUND 94 %, every G_I term zero 97 %, every
FLUX term EXIT ZERO and NOT AN OUTLET 97 %, the coefficient ranges of section 4 70 %, C1 EXIT NONZERO 90 %, C2 EXIT
ZERO 90 %. All came out as estimated. I did not foresee the sign error that A1 corrects.

**Said plainly.**
- OUT1's L2 is not a property of Eq. A's particular terms. It holds for a whole class: every term built from what lives
  on one slice, which is the lapse, the clock's acceleration, P and its spatial derivatives, and the slice's own
  curvature.
- L2 fails as soon as a term depends on how the slices bend in time, that is, on the extrinsic curvature K_mn. That
  dependence can come with P or with the clock alone.
- None of the P-coupled fluxes is an energy outlet. Each one is the slice divergence of a tensor made of P, so it
  vanishes wherever P does, and no energy crosses out of the held region.
- These fluxes exist even on a static face, but there the term exerts no stress. A static spherical held state cannot
  carry such a flux at all, by the clock's own equation, so a term of this kind would make the standing law evolve.
- The one term found whose flux reaches the falling clock is C1, the khronometric K^2 term. It carries no P, sits
  outside the question's class, and is not sized here.

## 2. The identity, and why the flux vanishes or does not

The metric is varied at fixed contravariant P^m with P^t = 0, in unitary gauge tau = t. Varying the shift N^k at fixed
lapse N, spatial metric h_ij and P^i gives dS/dN^k = sqrt(-g) T^t_k, so

    S_k = -n^m h^n_k T_mn = (1/sqrt h) dS/dN^k.

A shift change is a boost of the metric relative to the clock: delta g_mn = -2 n_(m beta_n) with beta spatial. It
leaves unchanged Q, n_m, P^m, h_ij, A_i = d_i ln N, D_i P_j, D_i A_j and R^(3). It changes only the extrinsic
curvature, K_ij = (1/2N)(dh_ij/dt - D_i N_j - D_j N_i). For any L(slice-intrinsic tensors, K_mn) with no derivative of
K:

    S_k = D^b Pi_bk,   Pi^ab = dL/dK_ab.

1. **L2 for the class.** Every term without K has S_k = 0, identically, off the spatial P shell. That includes any
   function of Q, A, P, P.A, Pi, D P, D A and R^(3), with any number of spatial derivatives. L2 is the statement that the
   polarization, W and dust sectors do not know the shift.
2. **The flux of a K-term.** It is the slice divergence of the term's extrinsic-curvature momentum. A K-linear term
   Y^ab K_ab gives S_k = D^b Y_bk. That is zero only when Y is divergence-free on every slice identically, for example
   a constant times h_ab, which makes K a total derivative.
3. **Support.** For every G_K term, Pi^ab is P P, Pi h, P^2 h, D P, P A, (P.A) h, K P^2 h or P^2 K_ab. Each vanishes on
   any open region where P = 0, so S_k = 0 just outside the held region (EXIT ZERO). For C2, S_k = D_k Q^2 = -2 Q^2 A_k,
   which is zero where the clock free-falls (A = 0). For C1, S_k = 2 D_k K, which is nonzero wherever the infall's
   expansion rate varies across the slice (EXIT NONZERO).
4. **lambda and OUT1's L1.** With PAPER70's convention (P_m held fixed), S_k(PAPER70) = S_k(contravariant) + (n^m E_m)
   P_k. Here E_m is the P equation, lambda included, and n.E = gamma n.dF' - (1 + gamma F') n.dl - lambda. This holds for
   any lambda (Part A, residual 0). So L2's zero is exactly "lambda on shell". L1's writing dependence (projected or
   unprojected A) cannot move S_k, because in the contravariant convention the two writings are one functional.
5. **The clock shell** (analytic, from the diffeomorphism Noether identity). On the P shell the clock's equation is the
   energy balance n.d eps + eps K + D.S + 2 A.S + K^mn sigma_mn = 0. For a standing clock it is D.(N^2 S) = 0. In
   spherical symmetry with a regular centre this forces S^r = 0. So a K1-K6 or C2 term makes the static held law fail the
   clock equation by exactly its law-face flux (section 4).
6. **Time reversal.** Every K-term is odd under time reversal. On a static configuration its energy density and stress
   vanish (KA-T: exactly 0), and only the flux survives. So no K-term supplies momentum to a static edge (R_p^face = 0).

## 3. What was computed (`neon03.out`, `neon03.json`; about 19 s)

- **Part A (KA1, MT2).** From PAPER70's T^P, T^W and T^Q as printed in the .tex, in a local frame, with any F, any
  d_m F', any d_m l and arbitrary P1-P3: S_k = 0 for each of the three tensors with PAPER70's lambda, and the
  convention relation of item 4 holds with residual 0. MT2 gives S_k = 2 gamma n.dF' P_k. It bites, and it matches
  OUT1's MT2.
- **Part B (full 3+1, no symmetry, exact rationals).** 3 base draws, 2 shift draws each.
  - Shift-blind exactly (change 0): E1-E4 and I1-I7, and the blocks Q, sqrt(-g), P^2, A^2, P.A, Pi, (DP)^2 both
    contractions, (D.P), R^(3), P P D A. Also the spatial components of h, A, D P and D A.
  - Shift-dependent (relative change 5.3e-4 to 1.2): K1-K8, C1, C2 and PC.
  - KA-B1 (4D K_ij against the ADM form) and KA-B2 (4D-projected D_i P_j against the 3D derivative, and A_i against
    d_i ln N): residual exactly 0.
  - KA-B3: residual 0 with A1's sign and 1.76 as printed.
- **Part C (spherical, t and r, shift and time dependence on, direct Euler-Lagrange variation, 50 digits).**
  - E1-E4 and I1-I5 are ZERO: |S_r|/M at most 3.7e-50.
  - K1-K8, C1 and C2 are FLUX: 0.024 to 4.0. PC is FLUX on 3 of 3 configurations (0.24 to 0.55).
  - KA4 (the energy density of E1-E4 against PAPER70 E5's shares Pi, W, gamma F and (mu^2/2K)(Q^2-1)): at most 1.9e-49.
  - KA5 (the direct S_r against D^b Pi_br): at most 1.1e-50.
  - KA-T: on the static configuration, the energy density and stress of every K and C term are exactly 0.
  - On that static configuration, K1-K6 and C2 still carry flux (0.28 to 1.25 of the scale). K7, K8 and C1 carry none.
  - MT3 (P^t != 0) turns E1, I1 and I3 into FLUX, so the zero needs n.P = 0.
- **On which shell the flux was found.** For K1-K6 the static law background is exactly on the full P shell: K = 0
  removes the term from the P equation, and the law's slaved P solves it. Part D's flux, nonzero in all 12 cells, is
  then an on-shell value. K7 and K8 carry flux only where K != 0, so they are shown on L2's shell only, not on the full
  P shell.

## 4. Size in the record's cells (Part D; OUT1's 12 rows; static law face at R_k; flat slice, N = 1 to O(v^2/c^2))

KA-D: my W(R_k), P_out and R_k reproduce OUT1's T, P_out and R_k to at most 3.8e-15. The need is OUT1's
E_need = P_out = F_T v_k / 2, which is 1.9e34-8.1e36 W canonical and 2.4e34-1.0e37 W alt. For comparison, OUT1's
screening sector reached R_E <= 2.6e-8 / 2.7e-8.

Each coefficient l is a **new constant**, with its sign free. The normalisations are in CRITERIA.md section 4.
R_E^face = 4 pi R_k^2 F_E / P_out is evaluated at l = L* (21.7 / 22.9 pc). l_need is the coefficient for which the
law-face flux carries P_out.

| term | canonical: R_E^face at L*; l_need | alt: R_E^face at L*; l_need | direction for l > 0 |
|---|---|---|---|
| K1 (l1/K) K_mn (KP^m)(KP^n) | 0.022-0.26; **84-1000 pc** (3.9-46 L*) | 0.020-0.24; **96-1150 pc** (4.2-50 L*) | outward |
| K2 l2 K Pi | 6.6e5-1.5e8; **1.5e-7 to 3.3e-5 pc** | 6.0e5-1.4e8; **1.7e-7 to 3.8e-5 pc** | inward |
| K3 (l3/K) K (KP)^2 | 0.39-8.5; **2.5-55 pc** (0.12-2.5 L*) | 0.40-8.6; **2.7-57 pc** (0.12-2.5 L*) | inward |
| K4 l4 K_mn D^m P^n | equal to K2 (K4/K2 = 1.000000 for radial P in a flat slice) | equal to K2 | inward |
| K5 l5 K_mn P^m A^n | 6.4e-4 to 4.3e-3; **5.1-34 kpc** | 5.4e-4 to 3.6e-3; **6.5-43 kpc** | outward |
| K6 l6 K P.A | 0.46-9.3; **2.3-47 pc** (0.11-2.2 L*) | 0.46-9.4; **2.5-50 pc** (0.11-2.2 L*) | inward |

- **The flux is in the wrong place.** In every cell and on both footings it is zero just outside the held region.
  Inside, it only moves energy between the skin and the interior, which OUT1's energy line does not count as removed.
- **What it would do to the standing law.** At l = l_need the flux would move the held field's whole energy E_W(<R_k)
  in **0.35-0.67 Gyr** canonical and **0.33-0.64 Gyr** alt. A coefficient l stretches that time by l_need / l.
  - For K2 and K4 at the screening length (R_E^face 6e5 to 1.5e8), the time would be centuries. A K Pi coupling at any
    natural length is therefore incompatible with a static held law.
  - This last point is my reading, built on the frozen diagnostic. It is not graded.

## 5. POST HOC (AMENDMENTS.md A2, A3; kept apart from the word)

- **A2.** A numerical check of the EXIT reading: Part C rerun on falling-region configurations (P = 0, N = N(t), so
  A = 0), with shift and time dependence (`neon03_A2_exit.out`). K1-K8 and C2 give exactly 0 (at most 1.5e-51). C1 gives
  0.13-3.0. This confirms the frozen analytic reading and changes no word. The flag leaves the main path untouched: a
  rerun reproduces `neon03.out` line for line, timing aside.
- **A3.** On a moving front the clock stops across the skin, so K != 0 there and the K-terms do exert stress there.
  The estimate |Pi^rr| v_k / (c delta) was taken at l_need, with delta = 0.11 pc (ACT2's skin) and P at its law-face
  value (`neon03_A3.out`). Ratios to the edge tension W(R_k):

  | term | canonical | alt |
  |---|---|---|
  | K1 | 0.84-31 | 1.0-38 |
  | K2, K3, K4, K6 | 0.023-1.7 | 0.026-1.9 |
  | K5 | 54-1200 | 72-1500 |

  This is an order of magnitude only. It points at the momentum line (the edge tension, wall 2), not at an outlet, and
  it needs a solved moving skin with the term in place.

## 6. What this does not cover

- **The reduction.** Part C has radial P only, so D_m P_n is symmetric there and I3 = I4, as the identical numbers
  show. It has no tangential P and no curl. A zero there only supports the general claim. The general 3+1 claim rests
  on the identity of section 2 and on Part B, which works pointwise with no symmetry. A nonzero in Part C is a valid 3+1
  counterexample.
- **The grammar.** Terms with derivatives of K, non-local terms and new fields are not covered. Four-dimensional
  curvature couplings (R_mn P^m P^n, f(P^2) R, f(Q) R) were excluded, because they make P or the lapse dynamical. So were
  terms that change c_T at P = 0 (f(Q) K_mn K^mn). The c_T rule was read on the P = 0 background. I6 and the
  (D P)^2 terms change tensor propagation inside a held region by their coefficient times P^2, which was not graded.
- **Shells.** The spatial P equation was imposed only through the static law background (analytic). The clock equation
  was used only analytically (item 5). No moving front was solved with a K-term, and the skin was not modelled with one.
- **Not sized.** C1 (EXIT NONZERO) was not sized. Its flux enters the falling dust's own energy equation at the same
  order, so sizing it needs a solved moving front. Published bounds on the khronometric lambda parameter were not read.
- **Momentum.** R_p was graded only at the static face. A3 is only an estimate.
- **Part D** uses the weak-field, flat-slice law profile (corrections of order v^2/c^2, below 1e-5) and the record's
  Plummer baryons, as OUT1 did.

## 7. Where this leaves the puzzle (my reading, not a lane word)

The record's sentence "the action has nowhere to send energy" survives any added term built from one slice. P-sector
terms that bend L2 (the extrinsic-curvature couplings) do not reopen H8: their energy flux lives where P lives, so it
cannot carry energy out of the held region. They would also make the standing law non-static. Two doors remain in this
family, and neither is opened here:

1. a pure-clock extrinsic-curvature term (C1, the khronometric K^2), whose flux does reach the falling clock;
2. the stress that any K-term puts into a moving skin (A3), which bears on the edge tension rather than on the energy.

## 8. Files and compute

| file | contents |
|---|---|
| `CRITERIA.md`, `CRITERIA_SHA256.txt` | frozen criteria and hashes (criteria, and A1 as first written) |
| `AMENDMENTS.md` | A1 pre-data; A2, A3 POST HOC |
| `neon03.py` | main script |
| `neon03.out`, `.json` | main run |
| `neon03_MT2.out`, `.json`; `neon03_MT3.out`, `.json` | the two wrong twins |
| `neon03_A2_exit.out`, `.json` | the POST HOC exit check (A2) |
| `neon03_A3_skin_posthoc.py`, `neon03_A3.out`, `.json` | the POST HOC skin estimate (A3) |
| `time_main.txt`, `run_commands.txt` | timing and the exact commands |

Inputs were read only: OUT1's `out1_numbers.json` and PAPER70's .tex. The main run took 19 s of CPU; MT2 0.1 s; MT3
2.5 s; A2 1.7 s; A3 under 1 s. Each ran as one process at nice 19; the main run peaked at 0.34 GB resident. Re-runs
give identical output.

## 9. Lead session's check (2026-11-29, after this lane landed)

The lead session re-ran `neon03.py` independently. Every word, ratio and number reproduces. The only differences are
residuals below 1e-49 in the 50-digit Part C checks (for example KA5 8.4e-51 against 9.6e-51) and the timing line. So
"re-runs give identical output" holds once those residuals are masked, not digit for digit. A1's corrected sign of the
contracted Gauss relation, R^(3) = h h Riem - K^2 + K_ab K^ab, was checked against the textbook form and the de Sitter
example. It is right.

kappa = 1/2 and the share 5.41 are FITTED. Rule 5 and rule 6 are rules, not solutions of the action. Not theory closed.
