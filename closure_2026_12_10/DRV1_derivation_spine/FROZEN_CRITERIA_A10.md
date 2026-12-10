# DRV1 addendum A10: frozen criteria (S10c-disc via a variational solver; S13d third check; S2b / S14b / S12d texts)

Carl's decision (2026-12-10). Written and committed alone before any solver is run on a graded row and before the
third CMB check is run. Information only: adopts nothing; kappa = 1/2, X = 5.41 and L* stay FITTED; footings never
pooled. A9's words and rules (FROZEN_CRITERIA_A9.md section 1) apply unchanged. R3n and R3n2 stay FAILS.

## 1. S10c-disc: the variational solver

**Functional (fixed here).** On HLZ1's grids (`hlz1_core.Grid`, half space z >= 0, symmetric plane, axis mirror),
every face f carries the 2-vector g_f = (n_f, t_f), exactly HLZ1's default face field (normal difference, transverse
component interpolated from `cell_grad`; outer Dirichlet faces use the boundary values; Neumann sides have no face):
g_f = B_f phi + b_f, linear in phi. The energy is

  E(phi) = sum_f w_f (a0^2 / 8 pi G) F(|g_f|^2 / a0^2) + sum_c M_c phi_c,   w_f = (1/2) A_f d_f,

(A_f face area, d_f the centre-to-centre or centre-to-boundary distance; the factor 1/2 because R faces and z faces
each tile the volume once). This is A8's `latE fB` with d = 2, weights w_f a0^2 / 8 pi G > 0, Gm_f = B_f / a0,
offsets b_f / a0, c = M (fB(t) = F(t^2), `fB_eq_Fabs`). Poinc: the normal rows alone are injective (every cell is
joined by normal differences to a Dirichlet face); Lean `DRV1.VAR.poinc_of_comp` (new module DRV1/Variational.lean)
transfers Poinc from the normal rows to the full face field. Checked per grid: B_n^T B_n factorises (splu) with
no zero pivot. Then A8's `formB_lattice_existsUnique` and `formB_lattice_EL` apply: exactly one minimiser, and it is
the unique zero of grad E.

**Solver.** Newton on grad E with the exact Hessian B^T D B (D the 2x2 face blocks mu I + mu'(x) g g^T / (a0 |g|),
x = |g| / a0), Armijo backtracking on E, started from HLZ1's QUMOND field. Stop: scaled gradient <= tol below.

**V1 regression (tolerance frozen from conditioning).** Scaled gradient r_c = |dE/dphi_c| / s_c, with
s_c = sum over the faces touching c of |w_f mu g_f . dg_f/dphi_c| / 4 pi G + |M_c|. Floor estimate, stated now:
eps (2.2e-16) times the number of terms per row (<= 14) times the ratio |phi| / |Delta phi| over the grid, i.e.
floor_c = 2.2e-16 * 14 * max_faces(|phi_a| + |phi_b|) / |phi_a - phi_b|, evaluated at the solution. Line:
max_c r_c <= 10 * max(floor_c, 2.87e-13). Reported per solve; a solve that misses is listed and its row is not used.
**V2 identity (mpmath, 1e-12, blind).** On A8's 16 x 12 grid, 5 seeded states: the solver's grad E equals the
per-face derivative of E computed in mpmath (dps 40), scaled as above, <= 1e-12. Twin V2-M: HLZ1's default
Picard residual map in place of grad E must FAIL (> 1e-12).
**V3 uniqueness.** One HUD row and K0a solved from two starts (QUMOND field; QUMOND x 0.8): max |dphi| / |phi| <= 1e-9.
**V4 consistency controls.** K0a, K0b, K0c (HLZ1's controls, same grids) with the variational solver: line 1e-3
as HLZ1's. Reported; a FAIL means the lattice is not a consistent AQUAL discretisation and S10c-disc stays OPEN.

**Rerun of the graded rows.** HLZ1's stages sparc (K3, 12 galaxies x 2 footings), hud (91 rows x 5 variants x 2
footings), agc, mw, with `hlz1_core.solve_aqual` replaced by the variational solver, everything else HLZ1's (inputs,
grids, QUMOND, boundary potentials), into `a10_rerun/` (separate outputs). Words recomputed by HLZ1's own
`hlz1_words.py` logic on the rerun JSONs. Reported: per stage the shift of the graded number against HLZ1 (median
S_A for HUD, S_A at 9.9 kpc for AGC, K_z band for MW, median |T - T_QX8| and median T shift for SPARC).
**Grading.** S10c-disc = PROVED-DISCRETE iff V1 passes on every solve used, V2 and V3 pass, V4 passes, and no
HLZ1 word changes (SPARC: K3 against QX8 still <= 0.01 dex and the G10a rms carried plus the median T shift keeps its
word; HUD, AGC, MW: `word_shift` / band words unchanged). If a word changes, S10c-disc is still PROVED-DISCRETE for
the lattice but the changed row is reported for regrading (a gate word changes only by Carl's decision). Otherwise
OPEN with the failure named. Residual for COMPLETE in every case: the continuum limit (Gamma-convergence of the
lattice energy to AQUAL).

## 2. S13d: third check R3n3

CAMB 1.6.6, F1A's canonical B2 cold fit, as R3n2 but with the approximations off or late: `DoLateRadTruncation =
False` (no radiation-streaming truncation), `Accuracy.AccuracyBoost = 3`, `lAccuracyBoost = 3` (longer
hierarchies), `IntTolBoost = 4`, `TimeStepBoost = 4`. Variables as R3n2 (make_frame_invariant(..., 'Newtonian')).
k in {0.001, 0.01, 0.05, 0.2, 0.5} /Mpc (the graded range to l ~ 7000); eta in [50, 500] step 0.25 and
[500, 14000] step 0.5 Mpc, each segment scaled by its own max term; 4th-order differences. Line: max scaled
residual <= 1e-3 over all k and both segments. Twin R3n3-M: theta = -k v must FAIL.
**C_l check.** Lensed TT, EE, TE (l 2 to 2500) of the production settings (F1A's camb_theory) against R3n3's
settings: max_l |dC_l| / (C_l sqrt(2 / (2l + 1))) <= 0.1 for TT and EE, and |dC_l^TE| / sqrt((C_l^TT C_l^EE +
(C_l^TE)^2) / (2l + 1)) <= 0.1 (a tenth of cosmic variance per multipole).
**Grading.** R3n3 and the C_l check both pass: S13d = COMPLETE-WITH-NUMERICS with P17 named (standard
photon-baryon-neutrino Boltzmann physics and recombination as integrated by CAMB 1.6.6, its approximations bounded
by the C_l check). Otherwise OPEN, reported plainly.

## 3. Texts only

S2b and S14b stay OPEN; SPINE.md names the Mathlib definitions that would close each. S12d stays OPEN; SPINE.md
states the candidate held-clock postulate in one sentence and what it would close, for Carl to accept or reject.

## 4. MUTATE

Lean (DRV1/Variational.lean): M1 the converse transfer (Poinc of the full field -> Poinc of the normal rows) put in
place of `poinc_of_comp` must fail. Python twins V2-M and R3n3-M as above (predictions in the scripts).

## 5. Hygiene

LEAN_NUM_THREADS=2; peak RSS under 6 GB (rerun one process, OMP 1); no sorry; standard axioms; ELV1 and HLZ1 files
read-only; never ChainCert; lakefile.toml not committed; explicit-path commits; push by replay.
