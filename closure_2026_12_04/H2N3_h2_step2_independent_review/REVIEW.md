# H2N3 REVIEW: does H2N2's "STEP 2 MET" for G8b (H2) stand?

Criteria `FROZEN_CRITERIA.md` (3a8b8fdf5b), committed alone first; departures D1-D3 in `DEPARTURES.md`.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. This lane adopts nothing and changes no
word in any table. Cold dark energy is a gravitating field component, never a particle.

## Word, per footing

| footing | word |
|---|---|
| **canonical** (a0 = 9.36e-11) | **STEP 2 MET STANDS WITH LIMITS** |
| **alt** (a0 = 1.13e-10) | **STEP 2 MET STANDS WITH LIMITS** |

No error was found that removes the bound or changes the sign of any graded quantity. No MUST FIX. The limits below
travel with the word on each footing; they are the same on both, with different numbers.

**Limits (each footing):**
- L1 **Bounded domain.** The positive floor c > 0 in the plain L2 norm holds only on the truncated graded domains,
  B4 [1e-2, 1e4] L* and B5 [1, 1e6] L*. There c is 2.727e-12 / 6.817e-7 (canonical) and 5.691e-13 / 1.423e-7 (alt), and
  c falls as R^-8 beyond. On the unbounded static MOND background the operator is positive at every finite point but
  not uniformly elliptic: the gradient coefficient rho_tau gamma_L Theta tends to 0 at large radius.
- L2 **Measure.** The Theta-weighted norm (c_w = 1) was chosen after H2N1's numbers were seen, as H2N2 discloses. In it
  the constant 1 is the bound V >= G itself, not an extra test. The word does not need that norm: strict positivity
  and the L2 floor on the bounded domains follow from V >= G and Theta > 0. Under H2N1's frozen ladder line as written
  (20 -> 24 change < 5 %) the row would still read NOT DECIDED (CONVERGENCE), and no practical grid can meet that line
  (S3).
- L3 **What the P9 word rests on.** No operator-level line at mu_K = 1e9 / Mpc is graded. The P9 word is made of:
  - the mu_K = 0 operator bound;
  - H2N1's pointwise P9 lines, carried, not re-run;
  - the principal coefficient at P9, which is positive.

  The P9 per-l operator is negative on every mode of every practical grid on B4 / B5. That is the Jeans branch, bounded
  below by -K rho_max, so it is not a gradient instability (S5). H2N1's frozen P9 cut |xi| >= 10 mu_K sits only a
  factor 1.3 in k above the Jeans wavenumber at the alt B4 edge, and below it just outside the graded domain (S4).
- L4 **Minkowski is degenerate, not positive.** On B1, Theta = 0 and rho_tau = 0, so V = 0: zero gradient energy, not
  positive. The word reads the H2 wording "positive gradient energy on Minkowski" as "never negative", which is
  H2N1's frozen reading (B1 graded only by G1-G3), inherited, and not the literal word.
- L5 **Scope.** It is the linear test only. BL3's nonlinear sense (the crossing of a non-spherical switch surface) is
  untested, and nothing on disk can run it without new code (section 6). The Jeans branch is not graded by H2 (section 6).

## Findings

### MUST FIX
None.

### SHOULD FIX
- **S1** `H2N2.lean` lines 26-45 and `RESULT.md` lines 111-116: T1 and T2 take the operator inequality as a hypothesis
  (`hQ : 0 <= Q`, with m Q standing for <u, (A_H^-1 - K L^-1) u>). T2 is the one-line fact 1*x <= mQ + x given
  mQ >= 0. RESULT lists "T2 (weighted norm, constant 1)" as certified. It should say the certified content is
  finite-sum algebra once V - G >= 0 is assumed; Lean certifies no operator statement. The "Not certified" list on
  line 123 is accurate. `DERIVATION.md` line 4 ("The pointwise core is certified in Lean") is accurate only with that
  reading.
- **S2** `DERIVATION.md` lines 113-114, `RESULT.md` lines 123-125 and `FROZEN_CRITERIA.md` line 160 file I4 (H >= K) under
  "not certified ... rests on the numerical routes". On B4 / B5, I4 is structural:
  - W'(Y) = Y / (1 - |Y|) (LSB1 `lsb1_core.py` line 3) gives M_T = 1/(1 - |Y|) >= 1 and M_L = 1/(1 - |Y|)^2 >= 1
    identically, wherever |Y| < 1, which the action itself requires.
  - On B3, M_T = 1 + |v| >= 1 (`h2n1_numeric.py` `domain_profiles`).
  - What has to be checked on a background is only |Y| < 1. This lane checked it on every raw node of the graded
    domains: max |Y| is 3.16e-6 / 2.41e-6 on B4 and 0.902 / 0.885 on B5 (canonical / alt).
  - The note should say this. It removes a sampled hypothesis.
- **S3** `RESULT.md` lines 11-16: the P9 row's word should say what it rests on (L3). As printed, "P9 (graded) STEP 2
  MET" invites the reading that an operator positivity was shown at P9. It was not: H2N2's P9 content is information
  (c9). H2N1 (`RESULT.md`, "P9 per-l") found every mode negative on B4 / B5 at P9 (the Jeans branch).
- **S4** H2N1 `FROZEN_CRITERIA.md` line 51, the G5 line at P9 ("for every |xi| >= 10 mu_K at P9"), carried by H2N2.
  - Evaluated on B4 (`h2n3_p9_jeans_edge.out`), the root at |xi| = 10 mu_K is +0.116 / +0.019 at the graded edge
    1e4 L* (canonical / alt).
  - It turns negative at about 1.15e4 L* (alt) and 1.38e4 L* (canonical). Those radii lie inside the solved
    background (4.6e4 / 4.4e4 L*) but outside the graded domain.
  - The negative root is bounded below by -K at every k, so it is the Jeans branch, not a gradient instability.
  - The frozen cut therefore separates the two only on the chosen domain. The text should say the cut is
    domain-dependent and that the boundedness of the growth rate (S5) is the criterion that separates them.
  - Also: H2N1's pointwise scales (1e2, 1e4, 1e6 times 1/r) never reach 10 mu_K = 2.2e5 / L* at r > 4.6 L*. So its P9
    full-root line was evaluated only at small radius on B4 / B5, and vacuously elsewhere. The P9 principal coefficient
    c^2 was evaluated everywhere and is positive.
- **S5** `DERIVATION.md` section 5, D5. The operator statement that settles "Jeans, not gradient" at P9 is short and is
  not written:
  - V9 >= G K/(K + G mu^2) - K L^-1 >= -K L^-1.
  - A = -div rho_tau grad <= rho_max L, hence A^-1 >= L^-1 / rho_max.
  - So omega^2 = <x, V9 x> / <x, A^-1 x> >= -K rho_max for every mode at every k: the growth rate is at most
    sqrt(K rho_max), independent of wavenumber.

  It should be stated; it is what makes the P9 word defensible. H2N1's numbers sit on this floor (-5.84e-4 against
  -6.03e-4 on B4).
- **S6** `DERIVATION.md` line 53, step b ("the theorem is standard"). It should state its conditions.
  - The statement: for non-negative self-adjoint operators A <= B in the form sense, (B + t)^-1 <= (A + t)^-1 (Kato,
    Perturbation Theory, VI section 2.6).
  - Here the form domains of A_H and L/K coincide (H^1 with the same boundary conditions) because H is bounded and
    bounded below on the closed domain (|Y| <= Ymax < 1). The outer Dirichlet face makes both strictly positive, so
    t = 0 is allowed and 0 is not in either spectrum, for every l including l = 0.
  - On an unbounded domain, L^-1 and A_H^-1 are unbounded. V >= G then holds only as a form inequality on a core, and
    "V - G compact" (section 4) fails. That is consistent with L1, but it should be said.

### NOTE
- **N1** Algebra: H2N2's elimination and signs agree with an independent derivation from V3X's L2s (`h2n3_algebra.out`).
  - The 5-field plane-wave determinant, built term by term, is even in omega. Its one non-zero root is
    rho (k^2/chi - K), in 4 of 4 trials (mu^2 = 0 and 5/3).
  - Eliminating dP and then dphi on random rational instances leaves (1/2) s^T V^-1 s with
    V = A_H^-1 + G - K L^-1, in 6 of 6.
  - V - G is PSD when H >= K in 6 of 6 (exact root count). With one eigenvalue of H at K/4, V - G is not PSD in 6 of 6.
  - The per-l identity K (M - 1) L^-1 + G holds in 6 of 6.
  - Note that V is the inverse kinetic coefficient of the reduced khronon (L_eff = <s, V^-1 s>/2 - <sig, A sig>/2), so
    its positivity is also the reduced no-ghost condition. The gradient energy in the frozen sense is rho_tau V
    (Omega^2 = rho k^2 V). The sign requirement is the same under either reading.
- **N2** H2N2's numerics use only the constant-M brackets (H = K M_lo or K M_hi). They never build the true anisotropic,
  position-dependent A_H, even though the analytic bound covers it. This lane's check does build it (section 3).
- **N3** "For every l" is covered. V >= G is a 3-D form inequality, the per-l statements are its restrictions, and the
  Weyl / compactness argument (DERIVATION section 4) is correct on the bounded domain.
- **N4** Physically, the soft directions far out (c(R) -> 0) mean slow propagation (vanishing sound speed), not growth.
  For a gradient-instability gate they are marginal, not failing. Whether a vanishing sound speed signals strong
  coupling (a breakdown of the perturbative treatment far out) is a different health question that H2's wording does
  not grade.
- **N5** `h2n3_check.out` carries RuntimeWarnings ("divide by zero / overflow in matmul"). This NumPy is linked to
  Apple Accelerate, which raises spurious floating-point flags on matmul. No value in the output is NaN or inf; every
  eigenvalue is finite and R5 reproduces H2N1 to 1.7e-9.

## 1. Re-derivation (Q1-Q4)

- **Q1 Elimination and signs: correct.** The dP sector -<dP, H dP>/2 - <D dP, G D dP>/2 - <Xi, D dP> is strictly
  concave, and its stationary value is +<Xi, T Xi>/2 with T = D (H + D* G D)^-1 D*. Push-through / Woodbury gives
  T^-1 = A_H^-1 + G (A_H invertible because the outer Dirichlet face makes grad injective). The dphi sector
  -<phi, L phi>/2K combines in series with T into (1/2)<s, (T^-1 - K L^-1)^-1 s>, s = -d_t dsig. So
  V x = omega^2 A^-1 x with V = A_H^-1 - K L^-1 + G. Checked exactly (N1).
- **Q2 I4: structural, not only sampled** (S2). H is bounded on the closed graded domains because max |Y| < 1 there,
  which also gives equal form domains.
- **Q3 Monotonicity: legitimate on the bounded domain** under the conditions in S6. Both operators are positive
  self-adjoint with the same form domain; the boundary conditions are regular / Neumann inside and Dirichlet outside;
  0 is not in either spectrum, for any l. The bound is independent of which common boundary condition is chosen, as
  long as both operators stay positive.
- **Q4 Sharpness: correct.** c = gamma_L inf Theta is the bottom of the essential spectrum and not an eigenvalue in
  general. A grid reaches it only with cells far finer than any cells-per-decade ladder.

## 2. The constants

My c_edge, from my own f'' on AC21's pieces at 50 digits, against H2N2's `RESULT.md` table:

| background | canonical (mine / H2N2) | alt (mine / H2N2) |
|---|---|---|
| B4 outer edge 1e4 L* | 2.72694e-12 / 2.727e-12 (rel 2.2e-5) | 5.69078e-13 / 5.691e-13 (rel 3.9e-5) |
| B5 outer edge 1e6 L* | 6.81735e-7 / 6.817e-7 (rel 5.1e-5) | 1.42269e-7 / 1.423e-7 (rel 2.1e-4) |

The edge q is 5.0739e-4 / 3.4294e-4 (B4) and 1.13456e-2 / 7.6683e-3 (B5); R4 passes. Every background file matched
H2N2's listed sha256.

## 3. Own numerical check (`h2n3_check.py`, `.out`, `.json`; 1.7 s; one process, nice 17)

Own finite-volume code, with the TRUE anisotropic, position-dependent H (radial 1/M_L, angular 1/M_T). Cases:
l = 1, 2, 3, 4, 8; nd = 16, 32, 64; B4 and B5; each footing. 60 cases in all.

| line | canonical | alt |
|---|---|---|
| R1 \|Y\| < 1 on every face, cell and raw node | PASS (max 3.2e-6 B4, 0.902 B5) | PASS (2.4e-6, 0.885) |
| R2 lambda_w >= 1 - max(1e-9, 10 delta_w) | PASS 30 / 30 (weak, see D2) | PASS 30 / 30 (weak) |
| R3 lambda_2 > 0 and >= c_grid - 10 delta_2 | PASS 30 / 30 | PASS 30 / 30 |
| R4 c_edge vs H2N2 within 1 % | PASS | PASS |
| R5 bracket-lo vs H2N1's stored V_min (nd 16, 24; 20 cases) | PASS, max rel 1.7e-9 (both footings, 40 cases) | PASS |

**Plain L2, true H, l = 1, nd 16 / 32 / 64, beside H2N2:**

| case | lambda_2 (mine) | c_grid | H2N2 (bracket, from RESULT.md / D1) |
|---|---|---|---|
| B4 canonical | 2.033e-2, 5.160e-3, 1.438e-3 | 4.8e-12 -> 3.1e-12 | lo l 1, nd 192: 2.27e-5; c 2.727e-12 |
| B4 alt | 1.502e-2, 3.803e-3, 1.059e-3 | 1.0e-12 -> 6.6e-13 | c 5.691e-13 |
| B5 canonical | 0.50444, 0.50081, 0.50017 | 1.2e-6 -> 7.9e-7 | lo plateau 0.5; c 6.817e-7 |
| B5 alt | 0.50405, 0.50074, 0.50015 | 2.5e-7 -> 1.6e-7 | lo plateau 0.5; c 1.423e-7 |

- The true-H lambda_2 lies above the lo bracket: on B4 it is about 10x the bracket (1.36e-4 at nd 64, canonical), as
  the sandwich K(M_lo - 1)L^-1 + G <= V <= K(M_hi - 1)L^-1 + G requires.
- On B4 it falls by a factor of about 3.6 per doubling of nd: pre-asymptotic, as H2N2 says. It is still nine orders
  above c at nd 64, so R3 holds with a huge margin and says little.
- **Weighted, 40-digit spot check** (`h2n3_mp_spot.out`, nd 16, l 1): lambda_w - 1 = +1.23e-11 (B4 canonical),
  +9.16e-12 (B4 alt), +8.88e-3 (B5 canonical), +8.10e-3 (B5 alt). So lambda_w >= 1 holds there to 40 digits. The
  float64 values below 1 in `h2n3_check.out` (down to 0.99765) are within its rounding scale delta_w (up to 2.2).
  Discretely, lambda_w >= 1 holds exactly on every grid, because Dmat = Lmat - Amat has non-negative coefficients
  (R1).
- **Twins (both bite, every background x footing):**
  - TW-H (H = K/M <= K): lambda_w between -2.0e10 and -2.8e13; lambda_2 < 0 in 60 of 60 cases (largest -0.149 on B4
    alt, -3.3e6 on B5 alt).
  - TW-G (G -> -G): lambda_2 < 0 in 60 of 60 cases (largest -3.10 on B4, -0.496 on B5).

## 4. Lean (Q5; `lean_run.txt`)

- `H2N2.lean` compiles (exit 0); `H2N2_MUTATE.lean` fails (exit 1), with a linarith error in each of its 3 theorems.
  sha256 c8af7eaa22... and 9642dcc521.... Nothing in the Lean project was edited.
- **What the 22 theorems certify:**
  - T1_plain, T2_weighted and T2_to_T1 are finite-sum algebra, with the operator inequality assumed (Q >= 0).
  - qH_pos, K_qH_le_k2, T3_core and T3_symbol are the Fourier-symbol inequality for diagonal H. This is the one
    genuine pointwise statement: G + 1/qH - K/k^2 >= G when every h_i >= K.
  - T4a_p9_monotone, T4b_chi9 and T5_omega2 are scalar inequalities.
  - TW_wrong_sign, M1_counter and M2_counter are numeric counter-instances.
  - cEdge_mono is a monotonicity lemma.
  - The four inst_* theorems and the four inst_*_T1 theorems are rational arithmetic on quoted edge q values, then T1.
- **What they do not certify:** any operator statement (the elimination, A_H <= L/K, inverse monotonicity,
  compactness and Weyl); that the quoted q values are the infimum on the background; and I3-I5 on the backgrounds.
  RESULT.md's "Not certified" list says this. Only the phrasing of T2 overstates (S1).

## 5. The reading (Q6), at equal strength

- **For "met".**
  - ARA2 line 60 asks that the operator be "elliptic / has positive gradient energy". Ellipticity is a pointwise
    principal-symbol property: the symbol rho_tau gamma_L Theta |xi|^2 is > 0 at every graded point of every finite
    domain, on both footings.
  - Positive gradient energy is <u, V u> > 0 for every u != 0. It follows from V >= G with G > 0 at every finite
    point, on any domain, without choosing a norm. No gap is asked for by the wording.
  - H2N1's frozen per-l lines (lambda_min > 0 and >= gamma_L min Theta) held on every rung. The only miss was a
    convergence line on a quantity whose limit is the bottom of the essential spectrum, which the analytic bound now
    gives exactly.
  - What matters for a gradient instability is a sign change in the UV, and there is none.
  - At P9 the negative branch has a k-independent floor (S5): a mass / Jeans branch, which H2's wording does not grade
    (FBR1 A5).
- **Against.**
  - "Elliptic on the static MOND background": that background is unbounded, and on it the operator is not uniformly
    elliptic. The coefficient falls as R^-10 (rho ~ R^-2, Theta ~ R^-8), so the floor c is set by where the lane chose
    to cut the domain.
  - The Theta-weighted norm turns the bound into the definition. It was chosen after H2N1's numbers were seen, and its
    numerical lines (N2, N3) can only pass when I4 holds.
  - Under H2N1's measure as frozen (plain L2 and the 20 -> 24 ladder), the word was and would remain NOT DECIDED
    (CONVERGENCE). The replacement of a frozen numerical line by an analytic bound is a change of measure made by a
    later lane.
  - At P9, the graded word rests on mu_K = 0 operator positivity. The actual P9 operator is negative on every mode
    that any grid resolves on B4 / B5, and the frozen 10 mu_K cut stops separating Jeans from gradient modes just
    outside the graded domain (S4).
  - Minkowski has zero, not positive, gradient energy (L4).
- **My reading.**
  - The mathematics stands. The plain-L2 statement (C-2) on the bounded domains carries strict positivity without the
    weighted norm.
  - The soft directions far out are marginal (slow), not unstable, and do not fail a gradient-instability gate.
  - The word survives H2N1's measure in substance (positivity in L2 on its domains, every rung, now with the exact
    continuum floor), but not its convergence line as written.
  - Hence "with limits", not "stands".

## 6. What is not covered (Q7)

- **BL3's nonlinear sense.**
  - What it needs: the PN charge-velocity system (AC20 / AC21) evolved through a switch surface that is not a sphere,
    with an l >= 1 deformation of the r = 1 interface (or a moving Sun's distorted layer). That means at least a 2-D
    (r, theta) Lagrangian charge-velocity solver with the blend's f, run on the same C1-C3 ladder with the m5 / m6
    count controls and a MUTATE twin.
  - What is on disk: `AC22_curved_ladder/ac22.py` (a circle r = 1, axisymmetric, a 1-D normal profile with curvature)
    and `BL3_blend_3d/bl3.py` (a sphere, the same harness with the measure X^d / d). Both evolve only the normal
    profile, so neither can carry an l >= 1 interface.
  - So it cannot run on files on disk without new code. The blend's form.json and the B4 / B5 backgrounds could seed
    it. Scope: a new 2-D solver plus its own criteria; not run here.
- **The Jeans branch (FBR1 A5).**
  - In my reading of ARA2 line 60, it is not graded by H2. The wording grades the operator's ellipticity and the sign
    of the gradient energy, and the branch comes from + mu_K^2 dXi1^2 / 2K, a term with no gradient.
  - Its growth rate is bounded independently of k (S5), so it is not a gradient instability either.
  - Whether a Jeans instability of the cold dark energy component inside the Solar System counts against "health" is
    outside H2. It stays the owner's question (FBR1 `G8C_DECISION_MEMO.md`).

## 7. Proposed text for the G8b sub-row (for the owner to accept or not; this lane changes nothing)

- **If "STEP 2 MET STANDS WITH LIMITS" is accepted (this lane's word):**
  > G8b | H2 | both | PASSES (with limits) | step 1 met at P9 (FBR1 A5); step 2 met: V >= gamma_L Theta as forms
  > (H2N2), independently re-derived and checked on the true anisotropic H (H2N3); positive at every finite point of
  > the static MOND backgrounds, L2 floor gamma_L inf Theta > 0 on the graded domains only (B4 2.7e-12 / 5.7e-13, B5
  > 6.8e-7 / 1.4e-7, falling as R^-8 beyond); P9 graded through the mu_K = 0 operator bound and the P9 principal
  > symbol; the P9 Jeans branch is bounded (omega^2 >= -K rho_max) and not graded by H2; Minkowski degenerate (zero
  > gradient energy); BL3's nonlinear non-spherical crossing untested | H2N2 RESULT.md; H2N3 REVIEW.md | open: BL3's
  > nonlinear test; the Jeans branch (owner); G8 stays FAILS through G8c
- **If the owner wants the unqualified word ("STEP 2 MET STANDS"):** first fix S1-S6 in a dated note, and decide two
  readings: Minkowski as degenerate, and positivity on bounded graded domains. Then:
  > G8b | H2 | both | PASSES | step 1 met at P9 (FBR1 A5); step 2 met: V >= gamma_L Theta as forms on every graded
  > background (H2N2; H2N3 review) | ... | open: BL3's nonlinear test; G8 stays FAILS through G8c
- **If the owner holds to H2N1's frozen measure ("STEP 2 MET DOES NOT STAND" as a reading, not a mathematical error):**
  > G8b | H2 | both | NOT DECIDED | step 1 met; step 2: no negative direction, V >= gamma_L Theta shown analytically
  > (H2N2, reviewed H2N3), but H2N1's frozen ladder line cannot converge (the L2 bottom is the essential-spectrum edge)
  > | ... | open: a frozen definition of step 2 that grades the analytic bound; BL3's nonlinear test

## Files

- `FROZEN_CRITERIA.md` and `DEPARTURES.md` (D1-D3).
- `h2n3_algebra.py` / `.out` / `.json`.
- `h2n3_check.py` / `.out` / `.json`. The twins are inside it: fields `twins` and `twin_bite`, and lines TW_H / TW_G.
- `h2n3_mp_spot.py` / `.out` / `.json`.
- `h2n3_p9_jeans_edge.py` / `.out`.
- `lean_run.txt`.
