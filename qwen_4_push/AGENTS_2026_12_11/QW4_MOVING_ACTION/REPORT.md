# QW4_MOVING_ACTION — REPORT

Lane QW4_MOVING_ACTION, qwen_4_push wave 2026-12-11. FROZEN_CRITERIA.md commit 6d219c5136
(frozen, not edited). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled: canonical a0 = 9.3603e-11 m/s^2,
alt a0 = 1.1312e-10 m/s^2. P14 and P16 are postulates pending screen selection.

## 0. What this lane established, in the frozen words

- **PROVED (scope).** (i) The moving spherical weak-action identities A0 and B1-B8 of
  qw4_covariant_lift.py, under the hypotheses printed beside each check, exact symbolic
  algebra (control 16/16, exit 0). (ii) The six-row exact rational certificate of
  FROZEN_CRITERIA.md section 3: 158/158 exact rational inequalities with strictly positive
  slack, both footings and all three variants separately (never pooled). (iii) The Lean
  build: QW4_Defs, QW4_SphAction, QW4_Witness, QW4_WitnessInstantiation compile from source;
  every theorem under QW4, QW4Witness, Astra63.Unheld and Astra63.Moving uses only
  [propext, Classical.choice, Quot.sound]; zero sorry; twins T1-T3 fail on content; controls
  compile; record anchors unchanged. (iv) The **witness instantiation of
  Astra63.Moving.actionToInfall** from Astra's exact rationals b = 200, x = 112, T = 120,
  p = 1/(b^2 x^2 + 1), concluding 99/100 <= f (QW4Witness.witness_actionToInfall).
  Qualification on (iv): this is the DIRECT instantiation route. The frozen H1-H6 bridge
  lemmas (Q_hat/C_hat/p smooth, signed law, the s-form radial equation, order/monotonicity,
  endpoint data, f-definition) are not themselves formalized in Lean in this lane; the
  frozen step-4 word for that bridge is therefore NOT claimed (see section 7 item 6).
- **PROVED MODULO named step.** The covariant-to-slice dictionary B9 (structure only; the
  exact constant matching is not pinned by the record). The interior Poisson variant of the
  witness (qw4_witness_check.py section 4, symbolic only, not Lean).
- **OPEN (step).** The covariant first variation with P live; the EL_P identification of the
  first-order signed law; epsilon-expansion remainder estimates; CHAIN step 5. Named in
  section 7.
- **REFUTED / STATEMENT FALSE / NOT EVALUATED.** None fired. Every frozen target passed on
  an honest rerun.

## 1. Restart verification of the prior work

The continuation note said qw4_covariant_lift.py fails to start at line 66 with a symbol
unpacking error. Checked on disk at restart: line 66 is
`G, K, mu, Lam, a0, M = sp.symbols("G K mu Lam a0 M", positive=True)` (six names; sha256
3ce01d49e3056efca9385ffe9dde636fe5671b96a03dd8b03782cab6ba96b9e0). The script runs. All four
original modes were rerun and reproduce the four prior captures line-for-line on every
PASS/FAIL, checks-passed and failed-check line:

| run | checks | failed checks | exit |
|---|---|---|---|
| control | 16/16 | none | 0 |
| --mutate-sign | 14/16 | B2, B4 | 1 |
| --mutate-2over | 14/16 | B2, B4 | 1 |
| --mutate-flux | 15/16 | B8d | 1 |
| --mutate-measure (new, frozen script twin) | 13/16 | B2, B3, B4 | 1 |

All five modes were re-captured after adding `--mutate-measure`; the four original key-line
sets are unchanged (see DEPARTURES D2, D3). qw4_witness_check.py reruns to 34/34 exact Fraction
checks, exit 0.

**Material correction.** QW4_Witness.lean did not compile as left by the prior session: 20
errors (abs_of_pos applied to a nonneg proof, `HasDerivAt.sub` dot-notation resolving through
`HasFDerivAtFilter`, `bV` not unfolded in `norm_num`, `field_simp` side condition on `bV`
rather than `bV^2`, and several `ring` calls after `simp` had already closed the goal). All
were fixed without weakening a statement; the file now compiles and is axiom-audited. Nothing
below cites any Lean claim that was not compiled in this run.

## 2. The moving spherical action and the symbolic identities

Object (QW4_SphAction.lean, `LdensS`; qw4_covariant_lift.py, `L`): the weak spherical density
per dr after the angular reduction, with the radial volume factor r^2 kept in every term,

    L = -r^2 rho S - K r^2 rho^2/(2 mu^2)            (dust + cold sector)
        - (r^2 P_rr + 2 r P_r) S                     (charge coupling, ibp form)
        - r^2 W(P) - r^2 Phi_r^2/(8 pi G)
        - r^2 rho_b Phi - Lam r^2 Phi/(2 K),         (SRA1's cosmological piece, kept)

S = theta_t + theta_r^2/2 + Phi. The gamma-suppressed terms -gamma_L F(Pi) are omitted under
the P14 postulate; the omission is a named departure, not a proof. The charge coupling's
dropped boundary term [(r^2 P_r) S] is carried explicitly (B1). J (radial equation) and J_g
(potential gradient) are retained until regularity removes them.

Verified, with exact sympy algebra (check numbers as printed in qw4_covariant_control.out):

- **A0** (DJN1 planar control, 4 checks): EL_rho = -S - K rho/mu^2; EL_P = S_x - W'(P);
  EL_Phi = Phi_xx/(4 pi G) - (rho_b + N); EL_theta = d_t N + d_x(v N).
- **B1** product rule: d_r[(r^2 P_r) S] = (r^2 P_r)_r S + r^2 P_r S_r, boundary term kept.
- **B2** continuity with the r^2 measure: EL_theta = d_t(r^2 N) + d_r(r^2 N v) with
  N = rho + (r^2 P_r)_r/r^2 = rho + P_rr + 2 P_r/r. This is the equation whose rho-part is
  `continuity_source_form` in Lean (pdS .tht = -r^2 N, pdS .thr = -r^2 N v).
- **B3** moving lock: EL_rho = -r^2 (S + K rho/mu^2), so S = -K rho/mu^2 on shell
  (Lean `lock_iff`).
- **B4** potential equation: EL_Phi = (r^2 Phi_r)_r/(4 pi G) - r^2 (rho_b + N) - Lam r^2/(2K).
  Lambda SURVIVES: no cancellation is proved here (Lean `poisson_source_raw`,
  `poisson_source_form`, `lam_term_noncancelable`). At K = 4 pi G this is
  (r^2 Phi_r)_r = 4 pi G r^2 (rho_b + N) + Lam r^2/2.
- **B5** EL_P is third order. The exact expression contains theta_rrr, theta_{rrt},
  (theta_rr)^2, theta_r theta_rrr, Phi_rr, Phi_r, theta_r theta_rr and theta_rt (the
  inventory is printed in the capture). The first-order signed law is therefore NOT read off
  from EL_P at this order; its identification is the named OPEN step (section 7).
- **B6** THEORY.md's internal chain: C_rr - 2 C_r/r = -mu^2 (Q-C)/(1-|p|) follows from
  C_r = 4 pi r^2 rho/M, the signed law and p x^2 = Q-C, at K = 4 pi G.
- **B7** centre flux: r^2 (C_r/r^2)_r = C_rr - 2 C_r/r, so J integrates in once and is
  retained; Lean `center_flux_retention`.
- **B8** moving-surface law: dQ/dt - 4 pi R^2 N (Rdot - v)/M = J0(eps) exactly, with
  J0 = 4 pi eps^2 (N v)(eps)/M. The zero-centre-current hypothesis isolates
  dQ/dt = 4 pi R^2 N (Rdot - v)/M (Lean `surface_law_boundary_algebra`,
  `surface_law_zero_center_current`).

Each mutation swaps one frozen claim and is caught by content: the sign-flip and the
planar-divergence claim both break B2 and B4; the nonzero-inner-flux claim breaks B8d; the
dropped-r^2-measure twin breaks B2, B3, B4. The mutation is never applied to the action for
the sign/2over/flux modes; the measure twin is the frozen action-level twin.

Truthfulness note: the Lean slot partials certify the algebraic slot identities, not the
field equations. Differentiation under the integral, localisation and the moving-boundary
Leibniz/FTC machinery are not formalised (named OPEN, section 7); the two standard calculus
facts (Leibniz, FTC) are cited where used.

## 3. Six-row exact rational certificate (FROZEN_CRITERIA.md section 3)

qw4_enclose.py. Inputs: rgk1_layout.npz at the frozen node log10 M_b = 10.75, z = 0.3
(indices i = 75, j = 6; mode 1 exactly; xset < (4/5) x exactly). Grid floats enter as exact
bit-pattern rationals (float.as_integer_ratio); MPC = 30857 * 10^18 m exact; mu = 198/Mpc
enters as the factor 198 on R. Every transcendental is enclosed by an exact rational series
with a proven truncation bound (ln via dyadic reduction + artanh with rational tail; cosh by
power series with geometric tail, qw4_rational.py). Every target is an exact Fraction
inequality; no floating point enters a checked comparison. A second pass with the grid inputs
rounded to 12 significant digits is reported as ROBUSTNESS only, never part of the proof.

Result: **158/158 checks PASS**, all six rows, all targets, strictly positive slack. The
canonical footing has R = 1.02615594 Mpc, b = 203.178876, x = 112.124741687, T = 119.972247347;
the alt footing has R = 1.02625211 Mpc, b = 203.197918, x = 123.272717361, T = 120.005700419.
All rows separately (footings never pooled):

| row | b = 198R | q = B-1 | T-B | h | f_enc (exact enclosure) | slack over 99/100 |
|---|---|---|---|---|---|---|
| c / canonical | 203.178876 | 117.954969 | 1.017278333 | 1.089871605 | 0.990914848 | 9.148e-4 |
| m / canonical | 203.178876 | 117.965002 | 1.007245375 | 1.079844822 | 0.990998438 | 9.984e-4 |
| p / canonical | 203.178876 | 117.944402 | 1.027845721 | 1.100432490 | 0.990826805 | 8.268e-4 |
| c / alt | 203.197918 | 118.004394 | 1.001306428 | 1.073874824 | 0.991050836 | 1.051e-3 |
| m / alt | 203.197918 | 118.011656 | 0.994043937 | 1.066616799 | 0.991111325 | 1.111e-3 |
| p / alt | 203.197918 | 117.997258 | 1.008442261 | 1.081006269 | 0.990991401 | 9.914e-4 |

All entries are exact-arithmetic enclosures on the exact float inputs (the table prints their
decimal projections). Additional exact checks per row: mode = 1, xset < (24/25) x, min(X, xs,
mt, t) > 0, b >= 200, x >= 112, T >= 119, q <= 120, 0 <= T-B <= 104/100, h >= 0, h < x^2,
f_enc >= 99/100. Verification-only cross-checks: enclosure centres agree with unheld.py's
floats within 1e-9; A and T agree with compensated_results.json rows[key]['static']['T']
within 1e-10 (largest observed |d| = 2.842e-14). Baseline replay of astra_63_push/unheld.py
exits 0 and reproduces THEORY.md's range 0.990827 to 0.991111 (exact-certificate span
0.990826805 to 0.991111325; the low endpoint differs only in the 7th decimal because the
exact certificate uses the exact float inputs rather than the printed 6-digit range).

The tightest margin is p|canonical: f_enc >= 99/100 with slack 8.268e-4. No row was dropped,
no q re-picked, no footing pooled.

## 4. Lean build (FROZEN_CRITERIA.md section 5)

build_qw4.py, adapted from closure_2026_12_11/SLP1_radial_slip/build_slp1.py with REPO depth
three levels (LANE/../../..). Compiled from source into an EMPTY folder OUTSIDE the repository
(the folder is empty at the start; recorded only as `<out>`), one Lean process at a time,
nice -n 10, LEAN_NUM_THREADS = 2; the record's own lake build folder is OFF the search path
(only Mathlib and its dependencies are pre-compiled). Toolchain Lean 4.34.0-rc2
(6a10ac8c22beadecabdbb0919c2b50214762f91d); Mathlib revision 85e3a25e00... (lake-manifest.json).

| module | exit | wall | errors | sorry warnings |
|---|---|---|---|---|
| astra_63_push/Unheld.lean (record, from source) | 0 | 4s | 0 | 0 |
| astra_63_push/Moving.lean (record, from source) | 0 | 9s | 0 | 0 |
| QW4_Defs | 0 | 2s | 0 | 0 |
| QW4_SphAction | 0 | 8s | 0 | 0 |
| QW4_Witness | 0 | 8s | 0 | 0 |
| QW4_WitnessInstantiation | 0 | 7s | 0 | 0 |
| QW4_AxAll (audit) | 0 | — | 0 | 0 |

Axiom audit (a Lean command that walks the environment over every theorem under the
namespaces): QW4 52 theorems, non-standard 0; QW4Witness 67 theorems, non-standard 0;
Astra63.Unheld 5 theorems, non-standard 0; Astra63.Moving 12 theorems, non-standard 0. The
witness theorem reads
`QW4Witness.witness_actionToInfall : [propext, Classical.choice, Quot.sound]`.
No sorryAx anywhere. Source scan over the lane modules: 0 code lines containing
sorry / admit / axiom / native_decide / unsafe / implemented_by.

Twins and controls (twins/QW4_TWIN*.lean, twins/controls/QW4_Control*.lean):

- twin T1 polarisation sign reversed: exit 1, error in the twin file at 24:63 (unsolved goals).
- twin T2 spherical factor removed: exit 1, error in the twin file at 25:55 (unsolved goals).
- twin T3 nonzero inner flux: exit 1, error in the twin file at 23:58 (unsolved goals).
- controls C1, C2, C3: exit 0, no error (3/3 compile).

Record anchors: SHA-256 of both record sources unchanged before = after
(Unheld.lean 56e6c24643d4e35b0c9d58b77db8e933b396577f1c3f82864226285288743120,
Moving.lean de0af8973c5880aef0a4464b63ae465c02b6a8b50c783d0920125789c371ebac).
Peak resident memory (maximum over child processes, ru_maxrss): 3,513,745,408 bytes in the
committed run (3,513,778,176 bytes on the preceding run; the figure varies with the OS page
cache and is reported per run).

The run ends **QW4 BUILD OK** (qw4_build.out), qw4_twins.out ends 3/3 twins failing and
3/3 controls compiling.

## 5. Witness instantiation (Astra's exact rationals)

Astra's explicit witness (qwen_4_push/instructions_from_astra/02_EXPLICIT_WITNESS.md,
d8af70267a), exact rational data:

    b = 200, x = 112, T = 120, delta = 1,
    p = 1/(b^2 x^2 + 1) = 1/501760001, q = T - 1 - 3/4 - x^2 p,
    h = 3 - u, S = -h/b^2, D = -1/b^2, z = -u^2 + u^3/4, v = 2u - 3u^2/4,
    a = -2 + 3u/2, C = q - u z, Q = C + x^2 u^2 p, U = 0, Phi = -T s, A = S + T s,
    At = T - 1/b^2, Ur = 0, f = 1 - 1/(b^2 T) = 4799999/4800000,   u = 1 - s.

QW4_Witness.lean certifies, in Lean and exactly: both Euler residuals vanish identically
(`H_vanishes`, `Pdir_vanishes`, hence `rate_vanishes`); |p| < 1; h >= 2; p > 0; v = z',
a = v'; the couplings uv - z = u^2 h and Q - (q - u z) = x^2 u^2 p; Q(0) = T-1; C and Q above q;
inner C > 0; 200 <= b, 112 <= x, 119 <= T, q <= 120, T-1-q <= 104/100 (indeed < 0.751); the
outer force relation At + U(0)Ur = fT; and the sign test (p -> -p alone gives residual exactly
-2/b^2 and a strictly positive rate 4x^2(1-s)^2/b^2, so stationarity fails even though f stays
above 99%). In addition `Wcan` = the integral of w(y) = y/(1-|y|) supplies the W premise class
with `Wcan_hasDeriv : |y| < 1 -> HasDerivAt Wcan (y/(1-|y|)) y` (fundamental theorem of
calculus), and `Wcan 0 = 0`.

QW4_WitnessInstantiation.lean then instantiates **every hypothesis** of
Astra63.Moving.actionToInfall (astra_63_push/Moving.lean, d8af70267a) with these data and
reads off

    theorem witness_actionToInfall : (99 : R)/100 <= fV
    #print axioms: [propext, Classical.choice, Quot.sound]

Astra's theorem is not reproved or duplicated; it is consumed exactly as handed off. The
conclusion f >= 99/100 here is the fixed-time slice certificate on the exact rational witness
(a local example of the premises), not a cosmological solution and not a claim about the
grid; the grid certificate is section 3.

Scope of the example (the handoff's own limits): the affine potential only supplies the
required gradient at s = 0; the interior Poisson variant is checked symbolically only (section
4 of qw4_witness_check.py); no time evolution is given and no physical grid solution is
certified. The composition slice -> Astra63.Unheld.snapshot is inside Astra's theorem.

## 6. Connection to Astra's fixed-time slice (B9) and what is not pinned

B9 prints the dictionary: inward s = 1 - r/R; u = 1-s; b = mu R; x = R/r_M;
h = 4 pi R^3 rho/M; p = K P_r/a0 positive outward; S = theta_t + theta_s^2/2 + Phi;
D = d_s S; potentials in GM/R; time in sqrt(R^3/(GM)). B9a checks W'(p) = p/(1-|p|) reduces to
p/(1-p) on the p > 0 branch; B9b prints H - mu^2 R^2 x (lock span) = (4 pi R - K M) R^2 rho/M,
which vanishes only in the geometrized normalisation R/M = G. That constant matching is NOT
pinned by the record: it is the named PROVED MODULO step of the dictionary. B9c notes that
Astra's P-direction D + x^2 w(p) is affine in (d_s S, W'(p)) while this lane's EL_P is affine
in the clock/potential jets plus higher-order mixed slots, so the fixed-time restriction plus
the cited static P-elimination identifies them up to scale; B9d records that Astra's hc
identity is the slice form of charge conservation (B2) and hP the slice form of the signed law
(B6 chain).

## 7. Remaining open steps (named, no closure claimed)

1. **Covariant first variation with P live.** The slot identities are certified; the passage
   to field equations (differentiation under the integral, localisation, moving-boundary
   Leibniz/FTC machinery in the FEQ1-class dominated-convergence setting with the P slot
   active, plus the symmetric-criticality link cited from SRA1/TPS1) is OPEN. This is the
   first missing implication of the CHAIN.md first job.
2. **EL_P identification.** EL_P is third order (B5); identifying its first-order truncation
   with the signed law p x^2 = Q - C (the moving analogue of SRA1's static P-elimination)
   is OPEN.
3. **Epsilon-expansion remainder estimates.** Relativistic corrections (v^2/c^2, Phi^2/c^2),
   the stress sector beyond W(P), expansion terms and baryon pressure are omitted at the
   weak order; no remainder estimates are proved.
4. **CHAIN step 5.** Existence over a time interval and a formation history (nonvacuity of the
   full theory) are OPEN; the witness here is a fixed-time local example.
5. **B9 scale matching.** The exact constant matching of the covariant lift to Astra's slice
   normalisation is not pinned (B9b zero condition R/M = G); OPEN.
6. **H1-H6 bridge lemmas.** The frozen premise family H1-H6 of FROZEN_CRITERIA.md section 2
   (smoothness; signed law; the s-form radial equation C'' + 2C'/u = -b^2 (Q-C)/(1-|p|);
   order/monotonicity; endpoint data; f-definition) is not formalized in Lean in this lane.
   The lane's Lean result is the direct instantiation of Astra63.Moving.actionToInfall on the
   explicit witness (section 5), which consumes Astra63.Unheld.snapshot internally; the
   frozen step-4 word for the H1-H6 -> snapshot bridge is NOT claimed. OPEN.

## 8. Files and rerun commands (repo-relative)

- qw4_covariant_lift.py — `python3 -B qw4_covariant_lift.py` (control; exit 0, 16/16);
  mutations `--mutate-sign`, `--mutate-2over`, `--mutate-flux`, `--mutate-measure` (each
  exit 1, failing the frozen checks listed in section 1).
- qw4_rational.py — exact rational enclosure library (`--selftest` for verification only).
- qw4_enclose.py — `python3 -B qw4_enclose.py` (six-row certificate; exit 0, 158/158;
  writes qw4_enclose_rows.json).
- qw4_witness_check.py — `python3 -B qw4_witness_check.py` (34/34 exact Fraction checks).
- build_qw4.py — `python3 -B build_qw4.py <empty folder outside the repository>`.
- parse_results.py — assembles QW4_MOVING_ACTION_results.json from the captures.
- Captures: qw4_covariant_control.out, qw4_covariant_mutate_{sign,2over,flux,measure}.out,
  qw4_witness.out, qw4_enclose.out, qw4_build.out, qw4_axioms.out, qw4_twins.out,
  qw4_anchors.out. Each ends with the mandated wave termination line as a lane note appended
  after the run (the run's own verdict line stays immediately above it).
- Lean: QW4_Defs.lean, QW4_SphAction.lean, QW4_Witness.lean, QW4_WitnessInstantiation.lean,
  twins/QW4_TWIN{1,2,3}*.lean, twins/controls/QW4_Control{1,2,3}*.lean.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
