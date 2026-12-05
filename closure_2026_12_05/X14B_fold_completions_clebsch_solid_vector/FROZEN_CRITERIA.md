# X14B FROZEN CRITERIA: pasted fold completions graded by X14's frozen tests plus F, K, N (2026-12-05)

Committed alone, after INVENTORY.md and before any script or derivation result of this lane. A grading lane: it adopts
nothing, changes no gate word and is not a derivation of rule 6. kappa = 1/2 and 5.41 FITTED. Footings canonical
a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled. Rule 6 and P9 (mu_K = 1e9 per Mpc) stay ADOPTED. Cold dark energy
is a gravitating field component, never a particle; a particle-like class is graded as X14 graded C8 and the lane stops
there. Compute: sympy and small numerics, nice 17, at most 2 processes, < 2 GB each; work/ git-ignored, < 0.2 GB.

## 0. Not blind

I read X14 in full and the files in INVENTORY.md. Hand estimates made before freezing (no script, no verdict weight):
- X14's frozen beta_max formula at mu_K = 1e9 per Mpc gives about 1e-25, against beta_min about 2e-6: empty.
- Natural readings of C1-L give beta from about 1e-33 (rho_DE^2 L*^4 reading) to about 1e-17 (2 K rho_DE L*^2), or
  exactly 2 if alpha = gamma_L / (K L*)^2 (L* drops out).
- A constant-speed pressure needs >= 74.8 km/s at the folds and <= 13 km/s on the z 2 web: empty. A pressure with
  c^2 proportional to rho^(gamma - 1) opens a window only for gamma above about 2.1 (X14's phantom at 156 kpc against
  FLH1's z 2 mean cold density).
- Planar and spherical flows carry no vorticity by symmetry, so a vorticity mechanism cannot act in X14's FT geometries.
- A Clebsch pair advected by a conserved current keeps d alpha ^ d beta = 0 (Lie transport); a neo-Hookean solid's
  acceleration is not a gradient along material loops (vorticity at second order); the unit Maxwell vector has a
  conserved current lambda u (Gauss law in its own frame), and its "electric" part is the frame's acceleration.
- C5' with Q -> |dPhi|^2 / rho_0^2: the amplitude's quadratic gradient coefficient is proportional to the dust charge
  (Qtilde - 1), so it vanishes at zero charge and changes sign below it.
These shaped which numbers section 4 computes. Every line below is structural or taken from X14 or the record.

## 1. The classes and the form of each that is graded

The pasted text is quoted in RESULT.md. Each class keeps the adopted action (RTS1 section 2) except where stated.

| id | graded form |
|---|---|
| **C10** Clebsch clock | n_m = -V_m / sqrt(-V.V), V_m = d_m tau + alpha d_m beta; alpha, beta enter the action only through V (everywhere tau's gradient entered: Q, n, A, h, Pi, lambda n.P); no new constant. Variant reported, not graded: a kinetic term for alpha, beta (adds constants). |
| **C11** comoving-label triplet | n^m = J^m / sqrt(-J.J), J^m = eps^{mnrs} d_n phi^1 d_r phi^2 d_s phi^3 / sqrt(-g); the cold component is the label medium with density b = sqrt(-J.J); graded with a shear stress of constant shear speed c_T ("a tiny elastic shear modulus": mu_s = b c_T^2) on a dust (pressureless) bulk; fluid limit c_T = 0 reported; the law sector on the planes orthogonal to n. |
| **C7'** Maxwell unit vector | u_m dynamical, u.u = -1 (multiplier), L_u = -(c_omega/4) F_mn F^mn, F = du, replacing -d tau / Q in the law sector. Compared with X14's C7 (Einstein-aether c1..c4 / v4). |
| **C5'** Mexican-hat complex clock | Phi = rho e^{i tau}, V = (lambda_Phi/4)(|Phi|^2 - rho_0^2)^2, the dust term mu_K^2 (Qt - 1)^2 / (2K) with Qt = |dPhi|^2 / rho_0^2 = (Y_rho + rho^2 Q^2)/rho_0^2, Y_rho = -g^{mn} d_m rho d_n rho; no other kinetic term for Phi (the canonical one is X14's C5 and the wave_clock lane); n = -d tau / Q from the conserved current. |
| **C1 at P9** | X14's C1 (PN term -(B/(2K))(lap sigma)^2, B = beta c^2/(2 + 3 beta)) at mu_K = 1e9 per Mpc. |
| **C1-free** (coordinator addition) | the same operator, -beta theta^2/(4K), theta = nabla_m n^m, beta free: identical to "C1 at P9"; graded once, plus the pasted claims (i) "no extra degrees of freedom" and (ii) "a smooth virialized core". |
| **C1-L** (coordinator addition) | the term tied to the 25 pc screen. Reading (a): alpha theta^2 with alpha = gamma_L x D, where D is the dimensional partner needed to make alpha an energy density coefficient; graded at D = 1/(K L*)^2 (beta = 2), D = rho_DE / K (beta = 2 K rho_DE L*^2), and the quadratic branch of reading (b) with c = a0/(K c^2) (beta = 2 (L* a0 / c^2)^2) and c = rho_DE L* (beta = (K rho_DE L*^2)^2). Reading (b): gamma_L F(Pi + c theta) with the adopted blend F. L* = 25 pc; floors 21.7 / 22.9 pc reported. rho_DE from a0 = kappa c sqrt(G rho_DE), kappa = 1/2, per footing. |

## 2. Tests (X14's, unchanged) and the three new ones

**P1-P6, FT, SC: X14 FROZEN_CRITERIA.md section 3, verbatim**, on X14's machinery (copied functions, provenance in the
script). Classes outside X14's PN system are graded from their field content as X14 graded C6-C8 (record, literature,
or a stated sympy check). P4 PASS iff 3 (DOF1's count for the adopted action).

**F (slicing).** Compute the twist 3-form n ^ dn (equivalently V ^ dV) for the class's n.
- SLICING: identically zero by construction.
- SLICING WHILE IRROTATIONAL: zero iff a stated condition holds (then K decides whether the condition persists).
- NO SLICING: non-zero for generic data in the class's dynamics.
For NO SLICING (or where the condition fails), state what P, W and gamma_L F(Pi) live on, and test I1's
ill-posedness: (i) the stiffness symbol depends on k only through h^{mn} k_m k_n for any unit timelike n (I1 K1);
(ii) reproduce I1 K4: with s^2 = A p^4 + B p^2 + M^2 in n's frame and a Cauchy slice whose normal moves at w != 0
relative to n, the slice frequency is complex iff kappa^2 > (1 - B w^2)^2 / (4 A w^2) - M^2 w^2 (sympy, residual 0).
If both hold, F reads ILL-POSED WHERE n TWISTS (a change of the action's law sector from slices to a twisting
distribution).

**K (vorticity generation).** In the class's own equations, from irrotational data:
- (K-sym) planar v = v(x, t) e_x and spherical v = v(r, t) e_r have zero curl (sympy), for every class;
- (K-gen) beyond symmetry: a proof that zero vorticity is preserved while the flow (or the conserved current) is a
  regular forward flow, or a counterexample at second order in the class's equations (an exact symbolic computation of
  d/dt of the circulation along a material loop, i.e. curl_q (F^T a) for the Lagrangian map x = q + grad psi(q)).
Words: NEVER BEFORE A FOLD (proved) / GENERATED BEFORE A FOLD (counterexample) / ONLY AT LINEAR ORDER CHECKED.

**N (no new scale).** List every new constant, its dimension, the length or speed it sets. The window, both footings:
- N-gal (galaxy side, X14's FT-COND line): the class's effective speed c_eff >= w at all five fold locations
  r in {11, 33, 73, 91, 156} kpc, w in {68.75, 74.8} km/s, at X14's AQUAL phantom density of a 6e10 Msun point mass;
  a k-dependent speed is read at k = 1/r.
- N-web (growth side, the record's own lines): (i) FLH1's forest line: c_eff <= 13 km/s at the z 2 mean cold density
  rho_web = (17.0 per Mpc x 13 km/s)^2 / (4 pi G) (physical), read at k = 17.0 per Mpc for a k-dependent speed;
  (ii) for C1-type classes, X14's P6(c) IR band at the adopted mu_K (rate <= H0 = 67.2 km/s/Mpc).
- N-SS (Solar System and the 25 pc screen): the class's static contribution inside the screen per P1/P2; where P1 or
  P2 fails, the Cassini, planetary and globular-cluster rows are NOT CHECKED and named as such.
- An empty window is a FAIL at N. A class with no new constant reads N PASS (no constant).
- For a density-dependent speed c^2 = c_ref^2 (rho/rho_ref)^(gamma - 1), report the smallest gamma for which N-gal and
  N-web(i) can both hold (information).

**FT nonlinear (coordinator item for C1-free (ii)).** If a nonlinear planar or spherical run with the C1 term fits the
budget on X14's machinery, run it and read HALTED / DELAYED / REPLACED BY A SHOCK; otherwise NOT DECIDED with what it
would take.

## 3. Words

Per class, X14's grades per column plus F, K, N, and one summary word:
- **CAUSTIC-FREE WITH NO NEW SCALE**: every test passes (P1-P6 PASS or PASS-WITH-BOUND, FT removes the fold, F not
  ILL-POSED, N lists no constant);
- **SURVIVES WITH A NEW CONSTANT**: every test passes and the N window is non-empty (give it);
- **FAILS (first failing test)**: in the column order P1, P2, P3, P4, P5, P6, FT, F, K, N; every failing test listed;
- **NOT DECIDED**: a test needed for the word could not be computed (name it).
K is informative (it decides whether a vorticity mechanism can act before the fold) and fails only as part of FT: a
class whose fold-halting mechanism is vorticity and whose K reads NEVER BEFORE A FOLD has FT FAIL.

## 4. Known answers, twin and MUTATE (all must hold before any new grade is read)

- **KA1** X3 B1-S rebuilt on the copied disp (X14's R0): residual 0 on Theta = 1 and 0.
- **KA2** X14 C1 window: beta_min (M - 1 = x) canonical 1.9935467e-06, alt 2.1975542e-06; beta_max at 0.1 and 0.03 per
  Mpc 1.0049251e-05, 1.1167536e-04 (relative agreement <= 1e-6 with x14_caustic_completion_results.json).
- **KA3** X14 C3 row: grades P1, P2, P4, P5, P6 PASS, FT FAIL; Mach_min 311.4 / 280.0; q_K at 0.1 per Mpc 0.016574 /
  0.016484 (relative <= 1e-4).
- **KA4** X14 C5 row: omega^2 = rho0 (k^2/chi - K) + nu^2 k^4 / 4 (residual 0); n = 4, coefficient nu^2/4 both signs;
  Q_nu = nu^2/(8 z^2); grades P4 FAIL (4), P6 FAIL, FT PASS-LIT.
- **KA5** X14 C7 row: P4 FAIL (5), P5 PASS-WITH-BOUND with c_T^2 = 1/(1 - c13) re-derived (sympy, TT perturbation of the
  aether terms c1, c3 about u = dt), P6 FAIL, FT FAIL.
- **Twin T1**: a planted isothermal pressure with c_s = 100 km/s (Jeans length galaxy-scale) must read FT COND with
  N-gal met (halts the fold) and N FAIL (N-web).
- **MUTATE M1**: give C10's alpha a source (alpha_t + v.grad alpha = s(x)); K-gen must then read GENERATED. **M2**: C1
  at mu_K = 0.1 per Mpc must reproduce X14's non-empty window (and so differ from C1 at P9).
The script exits 0 iff every known answer, the twin and both mutations read as required.

## 5. Outputs and order

INVENTORY.md (committed); this file alone; then the script x14b_grade.py with its known answers; then graded outputs
(x14b_grade.out, x14b_results.json); then RESULT.md with the extended class table. Changes after this commit go in an
append-only DEPARTURES.md, each entry committed alone before use. Never pushed.
