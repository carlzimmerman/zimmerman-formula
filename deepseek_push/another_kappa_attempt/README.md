# another_kappa_attempt

> **Corrected 26 December 2026.** One classical draw of a0 per galaxy is **not** excluded by the scatter of the radial-acceleration relation (W1 falls). The 0.056 dex is what is left after each galaxy's
> star masses were fitted, and that fit hides a galaxy's own a0: a planted draw leaves 0.034 / 0.038 dex (canonical / alt). The measured kappa used here, 0.530146 +- 0.037425, is superseded;
> in force is 0.417 +- 0.095 canonical / 0.345 +- 0.078 alt (CFG493), 1/2 lying 0.80 / 1.63 errors **above** it. [K19](K19_DATA_SIDE.md) governs; the text below is left as written.

> **Final status (2026-12-17, flagship paper v1.2).** TVP COMPLETION: **κ = 1/2 DERIVED given
> TVP-1, TVP-T and the TVP-3 reading** (two postulates + one physical reading; no fitted number
> on the algebra side). Frozen v3s: **κ = 1/2 FITTED, unchanged**; no v3s gate word moves;
> footings never pooled. The sections below are the chronological lane record; where earlier
> paragraphs say "adopts nothing", "zero free numbers", "TVP-3 derived", "Unruh matching fixes
> a_T", or quote the pre-audit anisotropy numbers (0.3167/0.2365, 3.2e-11), the final statements
> are the ones in this block and in the addenda of K5/K7/K8 and the frozen criteria (TVP-T
> correction, R4 c₂=1/15 and 1/20, CMB shift ≤6.7e-12, EFE O(μ⁴)). Independent audit findings
> and corrections are recorded in `paper/README.md` and the notes' addenda.
>
> **Note added 26 December 2026 by the audit [WRD1](../../closure_2026_12_26/WRD1_words_against_their_own_rules/RESULT.md).**
> "DERIVED given" means: grant the three inputs, and 1/2 follows. None of the three has itself been
> derived. TVP-T alone, with a₀ put equal to its scale, already gives κ = 0.4607, and the TVP-3 reading
> was written down when the answer was known; the paper says both. The hunts of 22 and 24 December found
> nothing from which the three would follow ([MGK2](../../muse_glimmer_push/KAPPA_PUSH/MGK2_hunt_census/RESULT.md),
> [kappa_1000](../../kappa_1000/README.md)). The record as a whole counts κ = 1/2 as **fitted, not derived**.

Lane `deepseek_push/another_kappa_attempt` (2026-12-16). Information only; adopts nothing;
changes no gate word; **kappa = 1/2, 5.41, L\* FITTED**; footings never pooled.

**Headline (as pre-registered): `CONDITIONAL-NEW-PRINCIPLE, OBSTRUCTION CERTIFIED, kappa = 1/2
still FITTED`.**

- FROZEN_CRITERIA.md (commit `4f0d5f963a`, alone) pre-registers ONE new class not on the closed
  list (horizon geometry, action zero-mode, channel count, formation/fold/capacity, GF one-integer):
  the **statistical-moment class P-G** — the vacuum acceleration field is an isotropic 3D Gaussian
  (max-entropy) whose mean magnitude is the de Sitter thermal acceleration a_T = k_B T_dS c/hbar,
  and whose rms a0 is the MOND scale. Exact landing: a0 = a_T sqrt(3 pi/8) = (1/2)c sqrt(G rho)
  exactly, i.e. kappa = 1/2 with no chosen constant. Only d = 3 spatial dimensions lands on 1/2
  among d-dimensional Gaussians (d=1 0.5774, d=2 0.5198, d=3 0.5, d=4 0.4901, ...).
- New obstruction G4: no rational count N has N sqrt(8 pi/3) = 1/2 (would make pi rational);
  more generally N = alpha pi^m with alpha algebraic forces m = -1/2, alpha = sqrt(6)/8, i.e.
  N = sqrt(3/(32 pi)) = sqrt(6)/(8 sqrt(pi)). Every successful algebraic-factor derivation must
  carry a 1/sqrt(pi).
- Honest status: P-G is a named statistical principle, NOT derived from the v3s action. The lane
  does not claim kappa is derived. kappa = 1/2 stays FITTED.
- Script `kappa3_checks.py`: 15/15 checks PASS (exit 0); `KAPPA3_MUTATE=1`: 14/15, C6b fails as
  declared (exit 1). Lean: `AnotherKappa.lean` (12 theorems, zero sorry, axioms subset
  {propext, Classical.choice, Quot.sound}); installed as the lake library `AnotherKappa`.

Files:
- `FROZEN_CRITERIA.md` — charter (committed alone before any script, Lean file or number).
- `RESULT.md` — the note: answer first, exact tables, why new, status, falsifiers, Lean list.
- `kappa3_checks.py`, `kappa3_checks.out`, `kappa3_checks_MUTATE.out`, `kappa3_results.json`,
  `kappa3_results_MUTATE.json` — the checks and outputs (C1–C11).
- `AnotherKappa.lean` — canonical Lean certificate source.
- `build.sh` — reproduction (python normal + MUTATE, lake build, axioms, sorry check).

Follow-up (`FOLLOWUP.md`, `FROZEN_CRITERIA_FOLLOWUP.md`, `kappa4_pg_uniformity.py`): the literal
classical single-draw reading of P-G is excluded by the record's SPARC RAR scatter (predicted
0.104975 dex vs observed total 0.056047 dex; W1 `SINGLE-DRAW-EXCLUDED`; sample-averaged
refinement 0.075831 dex still above observed total); it survives only as an ensemble/quantum
statement (or N_cells >= 3.5, ell_c/R <= 0.30 for a <=30% contribution). Rival max-entropy-at-
fixed-mean principle P-ME gives kappa_ME = 0.531923 != 1/2 exactly (W2 `ME-NOT-HALF`), so 1/2 is
selected by the Gaussian (fixed-variance) premise, not by a_T alone. Flux weighting v^p maps
chi_3 to chi_{3+p}; only p = 0 hits 1/2 (W3 `ONLY-P0`). kappa = 1/2 still FITTED. Lean for the
rival inequality: `AnotherKappaFollowup.lean` (2 theorems, `laplace_rival_not_half`, axioms
`{propext, Classical.choice, Quot.sound}`).

K5 thermal-vector derivation (`K5_DERIVATION.md`, `FROZEN_CRITERIA_THERMAL.md`,
`kappa5_thermal_derivation.py`, `ThermalKappa.lean`): the user asked for kappa to be **derived**,
not left conditional. New structure TVP (stated in full, no adjustable number): the vacuum
acceleration field is a 3-component canonical degree of freedom in the de Sitter Gibbs state at
T_dS = hbar H/(2 pi k_B); its one-point law is the max-entropy law at fixed mean energy (the
Gaussian is now DERIVED, not posited -- sympy Euler-Lagrange + finite Gibbs/KL; Lean
`maxent_finset`, `maxent_finset_eq`, `kl_nonneg`, `kl_eq_zero_iff`); mean magnitude = a_T =
c k_B T_dS/hbar; MOND scale = rms. Result: a0 = a_T sqrt(3 pi/8) = (1/2) c sqrt(G rho)
exactly, kappa = 1/2 with 0 free numerical constants (all from d=3, GH 2pi, Einstein 8pi,
Friedmann 3). Script 20/20 PASS exit 0; MUTATE d=2 14/20 exit 1 (V4 landing fails);
`ThermalKappa` lake build exit 0, 8 theorems, axioms [propext, Classical.choice, Quot.sound],
sorryAx 0. Verdict: **DERIVED-IN-TV COMPLETION**; **CONDITIONAL for frozen v3s** (k01 K2,
CFG891 N_half=0 stand; kappa = 1/2 stays FITTED there). Rivals: fixed-mean P-ME 0.531923 is not
a stationary thermal law; Unruh 2 pi reading gives kappa = pi; only d=3 hits 1/2; |Delta z| =
0.853 between 0.5 and 0.5319 at the record's combined kappa -- not decided today. Open step: J_x
cubic/quartic are O(1) at the rms (2/3, 1/2); nonlinear one-point law not computed. Adopts
nothing; changes no gate word; footings never pooled.

K6 closure theorem (`K6_CLOSURE.md`, `FROZEN_CRITERIA_K6.md`, `kappa6_closure.py`,
`ClosureKappa.lean`): mathematical closure of the derivation question. (i) Among isotropic
max-entropy energies |A|^p in d dimensions with integer d,p in 1..6, ONLY (d,p)=(3,2) [3 spatial
dimensions + quadratic energy = Gaussian] gives kappa=1/2 exactly (near misses d=2,p=4 0.500476,
d=3,p=1 0.531923, d=4,p=2 0.490070, d=1,p=2 0.577350). (ii) For the 3D Gaussian, ONLY the
dictionary (a_T=mean magnitude, a0=rms) hits 1/2; exact alternatives are different numbers
(rms-time sqrt(2/(3pi))=0.460659; mode-time 1/sqrt(pi)=0.564190; component-time sqrt(2/pi)=
0.797885; swapped 4/(3pi)=0.424413); equality forces pi=8/3,4,8 (irrational_pi; Lean
ClosureKappa 3 theorems, build exit 0, axioms standard, sorryAx 0). The dictionary is
irreducible: both moments scale with sigma and the frozen v3s action has no T_dS/a_T.
(iii) Mechanisms closed: log-branch monodromy n=S_dS/16~2e121 (dense grid); Euler identity
a0^2 V4/G=kappa^2 S_dS (rewriting; 1/2 <-> S_dS/4); six-conversion horizon menu pi-parity.
Verdict: CLASSIFICATION-UNIQUE (3,2), DICTIONARY-UNIQUE IRREDUCIBLE, MECHANISMS-CLOSED;
kappa=1/2 is a theorem of the Thermal-Vector Completion (K5) and UNDERIVABLE in frozen v3s
(modulus; k01 K2, CFG891 N_half=0, KPE1/D4F1/SGL1); kappa=1/2 FITTED in v3s; adopts nothing;
changes no gate word; footings never pooled.

K7 TVP dictionary derivation + TVP completion (`K7_DICTIONARY.md`,
`FROZEN_CRITERIA_K7.md`, `kappa7_dictionary.py`, `DictionaryKappa.lean`,
`OWNER_DECISION_2026-12-16_TVP_COMPLETION.md`): owner direction 2026-12-16 ("okay do it then";
"i want it derived bro"). The last missing input TVP-3 is DERIVED from the degree of the two
relations that define the scales: de Sitter temperature is Unruh-linear in acceleration
magnitude (degree 1) -> first moment a_T = M1 = mean = sqrt(8/pi) sigma; the vacuum relation
a0^2 = G rho c^2/4 and the a0-line LHS are quadratic (degree 2) -> second moment a0 = M2 = rms =
sqrt3 sigma. Then a0/a_T = sqrt(3pi/8), kappa = (M2/M1) kappa_PT = 1/2 exactly, zero free numbers.
Degree-selection table (q_T,q_v) in {1,2}^2: (1,1)/(2,2) kappa_PT=0.460659; (1,2) 1/2;
(2,1) 4/(3pi)=0.424413; only (1,2) hits. Script 11/11 PASS exit 0; MUTATE ((2,1) rms-as-thermal)
9/11 exit 1, D2/D3 fail as declared. Lean DictionaryKappa 3 theorems (kappa_dictionary_landing,
kappa_PT_ne_half, degree_selection_only_one_two), build exit 0, axioms standard, sorryAx 0.
TVP-1 (3-component canonical acceleration field, quadratic energy, de Sitter Gibbs state at T_dS)
is the completion's one structural postulate; TVP-2 Gaussian is K5 max-entropy; TVP-3 dictionary
is derived here. GATE: TVP COMPLETION: kappa = 1/2 DERIVED (adopted by owner decision). Frozen
v3s: kappa = 1/2 FITTED unchanged; no v3s equation or gate word moves; footings never pooled.

K8 robustness audit (`K8_ROBUSTNESS.md`, `FROZEN_CRITERIA_K8.md`, `kappa8_robustness.py`,
`RobustKappa.lean`): owner direction "keep going.. make it more robust". Info only relative to
frozen v3s: TVP COMPLETION kappa=1/2 DERIVED unchanged; v3s kappa=1/2 FITTED unchanged.
R1 exact microphysical invariance: 3D Gaussian ratio sqrt(3pi/8) independent of sigma and of
quantum coth; 5 stiffness/T/coth sets kappa=0.5 to 1e-15. R2 a_T=alpha cH/(2pi) -> kappa=alpha/2,
equality iff alpha=1; alpha=1 is TVP-T (postulate), GH fixes T_dS, Unruh matching alpha=2pi gives
kappa=pi (Lean kappa_alpha, kappa_alpha_half_iff, TVPTKappa); empirical alpha=1.060292+-0.074850
z +0.806. R3 d=1..6 only d=3 exact; dkappa/dd(3)=-0.0132403. R4 anisotropy exact angular
quadrature: kappa(0)=1/2, symmetric derivative 0, c2 1/15 sym / 1/20 trace-fixed; CMB
epsilon 1e-5 shift <=6.7e-12. R5 noncentral chi3 coherent mean/EFE: total-rms kappa even in mu,
mu^2 cancels, leading -mu^4/180 relative, absolute shifts -4.36/-154.6/-1807 ppm (relative
-8.72/-309.2/-3615 ppm) at 0.2/0.5/1.0 sigma; central-rms reading separate
and NOT the dictionary. R6 non-Gaussianity: generalized p dkappa/dp(2)=-0.0151862 (1% shift ~6e-4 relative, ~3e-4 absolute), p=2.1/1.9
0.4985583/0.5016039, p=4 0.4854918, p=1 0.5319230; quartic anharmonic dkappa/deps(0)=-1/2
exact -> exact 1/2 requires quadratic free energy (TVP-1). R7 finite-sample bias b=-0.0780434/N
(relative -7.1903%/N), MC 100/1000/10000 within 4 se; single-draw W1 excluded. R8 Lean
RobustKappa 3 theorems, build exit 0, axioms standard, sorryAx 0 (kappa_d1_ne_half 1/sqrt3 !=
1/2). R9 gates unchanged; footings never pooled.

## K9 — exact nonlinear J_x one-point law (2026-12-17)

Charter `FROZEN_CRITERIA_K9.md` (committed alone `50aa6d0e95`; mutation amendment alone
`6796d53b85`); `kappa9_full_jx.py` normal **8/8 PASS** (exit 0), MUTATE wrong-sign cubic
**6/8** (exit 1, J1/J2 fail as declared); `FullJxKappa.lean` 3 theorems, third installed
library addition after TVPTKappa, build exit 0, axioms standard, sorryAx 0. Opening K5 V9 /
K8 R6's open step: the normalizable branch V=-J_x+Lambda = 2 a0^2[y-ln(1+y)] with TVP
quadratic matching beta=3/(2a0^2) gives p(y) ∝ y^2(1+y)^3 e^{-3y}, exact Z=184/243,
m1=145/92, m2=214/69, ratio=4 sqrt(14766)/435, kappa_Jx=8 sqrt(2461)/(435 sqrt(pi)) =
0.5147325121477365, +29465 ppm relative above 1/2; equality would force pi=630016/189225
rational. Temperature family p_c ∝ y^2(1+y)^c e^{-cy}: kappa(c)>1/2 at all 161 log points
c∈[1e-4,1e4], decreasing from P-ME 0.531923 to Gaussian 0.5, no finite root; large-c slope
-0.4994 ~ -1/2. Wrong-sign +J_x branch does not normalise. Record comparison
kappa_meas=0.530146±0.037425: z(1/2)=+0.806, z(Jx)=+0.412, both consistent. Verdict
FULL-JX-NONGAUSSIAN-NE-HALF; TVP-1 free quadratic load-bearing; frozen v3s kappa=1/2
FITTED unchanged; no gate word moves; footings never pooled.

## K10 — tail dominance and Taylor truncations (2026-12-17)

Charter `FROZEN_CRITERIA_K10.md` (`6f482e9d43`); `kappa10_tail.py` normal **7/7 PASS**, MUTATE
**3/7** exit 1 (T1/T3 declared). K9's V_ex=3(y-ln(1+y)) has Taylor 3(-1)^n/n; every even
truncation T4..T12 gives kappa<0.491 (T4=0.490581258, T6=0.486876584, T8=0.485017431,
T10=0.483935961, T12=0.483242572), opposite to exact Jx 0.514732512, because T4 grows as
(3/4)y^4 while V_ex grows as 3y (T4(10)/Vex(10)=291.6). Interpolation V_lambda=T4+lambda(Vex-T4)
shares Taylor through y^4 for all lambda and hits 1/2 at lambda*=0.937348254 (dkappa/dlambda
~0.0686); exact 1/2 is codimension-1 in shape space, not Gaussian-unique; K9 stands. Verdict
TAIL-DOMINATED.

## K11 — falsifier ladder and a0 precision forecast (2026-12-17)

Charter `FROZEN_CRITERIA_K11.md` (`53f839d0b4`); `kappa11_forecast.py` normal **7/7 PASS**,
MUTATE **5/7** exit 1 (P2/P4 declared). Candidates (sympy exact): Gaussian 0.5; d4 0.4900701
(1.986%); p4 0.4854918 (2.902%); Jx 0.5147325 (2.947%); d2 0.5197979 (3.960%); P-ME 0.5319230
(6.385%); rms-time 0.4606589; mode-time 0.5641896; swapped 0.4244132; d1 0.5773503;
component-time 0.7978846. f2s=alpha0 precision for 2sigma separation from 1/2: p4 1.451%, Jx
1.473%, d4 0.993%, P-ME 3.192%. Record kappa_meas=0.530146+-0.037425: P-ME best central
(chi2=0.0023,z=-0.047), Jx z=+0.412 (chi2=0.170), Gaussian z=+0.806 (chi2=0.649); 9/11 within
2sigma; swapped/component excluded. Old 'nearest rival 0.531923' wording corrected (p4/Jx tied
at ~1.5%); no gate word moves; frozen v3s unchanged; footings never pooled.

## K12 — temperature-family asymptotics and exact integer c (2026-12-17)

Charter `FROZEN_CRITERIA_K12.md` (`ba9cb2d98d`); `kappa12_temperature.py` normal **7/7 PASS**
(exit 0), MUTATE (cubic omitted) **3/7** exit 1. Exact integer c=1..6: 8sqrt3/(15sqrtpi),
sqrt21/(5sqrtpi), 8sqrt2461/(435sqrtpi), 4sqrt258267/(2235sqrtpi), 8sqrt4977943/(19669sqrtpi),
32sqrt312747/(19755sqrtpi). Large-c series kappa=1/2+sum a_n eps^n (eps=1/sqrtc):
a1=sqrt2(16-5pi)/(8sqrtpi)=0.029126449961, a2=(225pi^2-666pi-128)/(144pi)=0.000796400182,
a3=-0.016589694923, a4=0.002933832511, a5=0.013813862233. Sign a1>0, a2>0, a3<0. Lean
`TemperatureKappa` (9th library, 9 theorems): temp_c1_sq/c2_sq, temp_c1/c2_gt_half,
temp_c1/c2_ne_half, asymp_A_sq/pos/ne_zero; build exit 0, axioms [propext, Classical.choice,
Quot.sound], sorryAx 0. Totals 46 theorems / 9 libraries.

## K13 — counterterm budget (2026-12-17)

Charter `FROZEN_CRITERIA_K13.md` (`186c206844`); `kappa13_counterterm.py` normal **7/7 PASS**
(exit 0), MUTATE (delta->-delta) **4/7** exit 1. V_ex+delta*y^p hits kappa=1/2 at delta* for
p=3 (0.180722011750, 18.0722% of |c3|), p=4 (0.036517389272, 4.8690%), p=5 (0.009755945194,
1.6260%), p=6 (0.002917900368, 0.5836%); mpmath30 checks. Negative delta non-normalizable
(L=10,20,40 log growth); quadratic delta*y^2 no finite root (kappa 0.5147325 -> 0.500023 at
delta=100). No new Lean claim; totals unchanged 46/9. No gate word moves; frozen v3s unchanged.

## K14 — derivation-logic closure (2026-12-17)

Charter `FROZEN_CRITERIA_K14.md` (`0c4d3e56fa`); `kappa14_logic_audit.py` normal **6/6 PASS**
(exit 0), MUTATE (TVP-1 relabelled derived) **3/6** exit 1. New Lean library `TVPCompletion`
(10th, 4 theorems): `tvp_completion_landing`, `tvp_completion_kappa_half`,
`tvp_completion_alpha`, `tvp_completion_alpha_half_iff`; explicit hFriedmann, hTVPT, hTVP3.
TemperatureKappa extended with c=4,5,6 squares/above-half/non-hits -> 18 theorems. Acyclic DAG:
TVP-1 (postulate), TVP-2_maxent (derived), Gaussian_moments (derived), TVP-T (postulate),
Friedmann (standard-GR), TVP-3_reading (reading), Landing (derived); 59 theorems / 10 libraries,
clean axioms, sorryAx 0. Wording audit passes; no gate word moves; frozen v3s unchanged.

## K15 — Lean closure of the K11 falsifier ladder (2026-12-17)

Charter `FROZEN_CRITERIA_K15.md` (`a1463df954`); `kappa15_ladder_lean.py` normal **6/6 PASS**
(exit 0), MUTATE **4/6** exit 1. New Lean library `LadderKappa` (11th, 9 theorems):
d4_sq/p4_sq/d2_sq; d4_lt_half/d4_ne_half; p4_lt_half/p4_ne_half; d2_gt_half/d2_ne_half.
All 11 K11 rows mapped to reference or Lean non-hit theorem; totals 68 theorems / 11 libraries,
clean axioms, sorryAx 0. K11 numbers unchanged; no gate word moves; frozen v3s unchanged.

## K16 — scalar-gradient realization of TVP-1 one-point law (2026-12-17)

Charter `FROZEN_CRITERIA_K16.md` (`7bf6da6e03`); `kappa16_scalar_gradient.py` normal **7/7 PASS**
(exit 0), MUTATE **4/7** exit 1. One real scalar φ in an isotropic centred Gaussian state gives
A = ∇φ a centred 3D Gaussian with covariance σ²δ_ij; |A| chi-3; M2/M1 = √(3π/8); κ = 1/2 exact.
Exact lattice covariance 18/18 <1e-12; MC 100k ratio relerr 1.3e-4; new 12th Lean library
`ScalarGradientKappa` (9 theorems: cubic_cov_eq_scalar, cubic_cov_offdiag_zero,
cubic_cov_diag_eq, gauss_radial_moment_one_scaled, gauss_radial_moment_two_scaled,
gauss_mean_abs_scaled, gauss_mean_sq_scaled, gauss_rms_over_mean_scaled,
scalar_gradient_landing_scaled). Totals 77 theorems / 12 libraries, clean axioms, sorryAx 0.
Realization only; no gate word moves; frozen v3s unchanged.

## K17 — full Lean certification of the K9 exact J_x moment integrals (2026-12-17)

Charter `FROZEN_CRITERIA_K17.md` (committed alone `4e0687015c`); `kappa17_full_jx_moments.py`
normal **6/6 PASS** exit 0, MUTATE (`KAPPA17_MUTATE=1`, (1+y)^3 -> (1+y)^2) **1/6** exit 1
(S5 survives; S1-S4/S6 fail naturally). New 13th library `FullJxMomentsKappa.lean` proves the
K9 integrals in Lean: `full_jx_Z_eq` (Z=184/243), `full_jx_m1_raw_eq` (I1=290/243),
`full_jx_m2_raw_eq` (I2=1712/729), `full_jx_m1_eq` (m1=145/92), `full_jx_m2_eq` (m2=214/69);
`lake build` exit 0, axioms `[propext, Classical.choice, Quot.sound]`, `sorryAx` 0. Totals
**82 captured theorems / 13 libraries**. Verdict `FULL-JX-MOMENTS-LEAN-CERTIFIED`; K9 kappa
0.5147325 unchanged and never 1/2; TVP COMPLETION kappa=1/2 DERIVED given TVP-1, TVP-T and
the TVP-3 reading; frozen v3s kappa=1/2 FITTED unchanged; no gate word moves; footings never
pooled.

## K18 — the two exact routes to kappa = 1/2 are the same coefficient (2026-12-18)

Charter `FROZEN_CRITERIA_K18.md` alone (`ff8af1def4`); `kappa18_two_routes.py` normal **6/6
PASS** exit 0, MUTATE (`KAPPA18_MUTATE=1`, thermal 2*pi -> 4*pi) **2/6** exit 1 (S2/S5 only).
New 14th library `TwoRoutesKappa.lean` proves `tvp_moment_to_sphere`,
`gaussian_ratio_eq_pi_over_Z`, `tvp_kappa_half`, `sphere_kappa_half`,
`two_routes_kappa_equal`: (1/(2pi))*sqrt(3pi/8) = 1/(2 sqrt(8pi/3)) (the same a0 = 0.1727 cH on
both routes), the TVP product (sqrt(8pi/3)/(2pi))*sqrt(3pi/8) equals the critical-sphere
factor (4pi/3)(3/(8pi)) = 1/2, and sqrt(3pi/8)=pi/Z. This is an algebraic consistency check,
not independent support: each route reaches 1/2 through its own normalisation choice. Build exit 0, axioms
`[propext, Classical.choice, Quot.sound]`, `sorryAx` 0. Totals **87 captured theorems / 14
libraries**. Verdict `TWO-ROUTES-SAME-COEFFICIENT`; GHY 0.460659 != 1/2; one physical choice
(TVP-T vs Unruh; Z footing) remains named; frozen v3s kappa=1/2 FITTED unchanged; no gate
word moves; footings never pooled.

## K20: the only pair of whole numbers, of any size (2026-12-27)

Rules alone (`fff5dd8ea0`), then [K20_UNIQUE.md](K20_UNIQUE.md) (`3a0f876332`). Among the laws exp(-lambda |A|^p) in d dimensions, with whole numbers d and p of any size, only (3, 2) gives kappa = 1/2. K6 had shown it for 1 to 6.
`UniqueKappa.lean` proves it from the integrals themselves (8 theorems, standard axioms only, the false twin fails); `kappa20_unique.py` reads 5/5, sabotaged 2/5. Among real numbers 1/2 lies on a curve through (3, 2), so the
bare fact that one member of the family hits it says little. Totals **95 captured theorems / 15 libraries, seventeen scripts** (K19's program reads data and is not one of them). Not blind; adopts nothing; no gate word moves;
frozen v3s kappa = 1/2 FITTED; footings never pooled.
