# DRV1 addendum A9: frozen criteria (closure pass: status words, R1, the PARTIAL rows, the final table)

Carl's decision (2026-12-10). Written and committed alone before any row is touched. Information only: adopts
nothing, changes no gate word. kappa = 1/2, X = 5.41 and L* stay FITTED. Footings never pooled.

## 1. Status words (complete set) and their rules

- **PROVED**: every cited theorem is Lean with only propext / Classical.choice / Quot.sound, in the continuum, and
  every hypothesis is a named postulate (POSTULATES.md) or a stated scope that is the whole of the step's use.
- **PROVED-DISCRETE**: Lean proves existence, uniqueness and the EL equations of a lattice functional, AND the code
  that produced the row's scorecard numbers computes exactly that functional's EL (equation-identity regression
  <= 1e-12, plus a fixed-point regression).
- **COMPLETE-WITH-NUMERICS**: the code that produced the row's scorecard numbers integrates exactly the Lean-stated
  equations (regression at a tolerance stated here before the run); any other physics it integrates is a named
  postulate.
- **POSTULATE**: a named physical input the action does not derive (P14, P16, and any input named below).
- **FITTED**: kappa, X, L* (and the P16 numbers v*(0), the R_3 fraction).
- **OPEN (residual named)**: none of the above.
SPINE CLOSED = no OPEN row. SPINE COMPLETE = every row PROVED, POSTULATE or FITTED (reported separately).
Every row is graded once, in the final table, by these rules. Rows now PROVED are re-read against the rule; a
row whose content is a CAS (sympy) step with no named postulate behind it is OPEN.

## 2. R1 (A8)

- **R1 as frozen stays FAIL** (1.05e-12 against 1e-12). The line is not moved.
- **R1n-a (float64 conditioning tolerance).** Condition estimate, stated before running: the row round-off floor
  eps * sum_f |T mu| (|u_nb| + |u_c|) / scale_c at HLZ1's no_transverse fixed point on A8's grid = 2.87e-13
  (A8 post-hoc, deterministic). Tolerance = 10 x 2.87e-13 = 2.9e-12. Disclosed: A8's value 1.05e-12 is known, so
  this check is not blind.
- **R1n-b (mpmath, 1e-12, blind).** Equation identity: at 5 seeded random states u (HLZ1's fixed point times
  (1 + 1e-2 noise)), HLZ1's own residual map (its `face_fields(transverse=False)`, `assemble`, `rhs_dir`; float64)
  equals -4 pi G times the lattice energy's gradient computed in mpmath (dps 40, analytic per face):
  max_c |diff| / (4 pi G scale_c) <= 1e-12. Twin R1n-b-M: the same with HLZ1's default transverse mode must FAIL.

## 3. S10c-disc

PROVED-DISCRETE needs the scorecard's code. Reading before grading: the scorecard's AQUAL rows come from QX4 /
QX8, PSR1 and HLZ1's default transverse mode, which A8 found non-variational; HLZ1's no_transverse mode is
variational but, in 2-D / 3-D, its face-difference energy sum_f F(n_f^2) tends to integral sum_i F((d_i phi)^2), not
integral F(|grad phi|^2) (HLZ1's own frozen M2: K0a 10 % off). So: **S10c-disc is PROVED-DISCRETE only if a
scorecard AQUAL row was computed by a variational, consistent lattice whose EL passes R1n-b; otherwise OPEN** with
residuals (i) a consistent variational solver (cell-gradient energy, injective lattice gradient, e.g. P1 elements;
covered by A8's Lean for any d) and the regrade of the AQUAL rows, (ii) the continuum limit (Gamma-convergence).
- **Radial check (R2n, mpmath dps 30, 1e-12).** Radial face lattice for a Plummer sphere: Newton-solve its EL;
  face field equals the law nu(g_N/a0) g_N with the exact enclosed cell mass, rel <= 1e-12. Lean: the discrete
  radial rows telescope to the discrete Gauss law and the law (`radial_lattice_law`, new module DRV1/Closure.lean).

## 4. Other PARTIAL rows

- **S13d.** The primary-CMB row was computed by F1A's `camb_theory` (CAMB 1.6.6; CO1 replays it). Test R3n:
  CAMB 1.6.6 with F1A's stored canonical B2 cold best fit; `get_time_evolution` of the Newtonian-gauge
  delta_c, v_c, Psi_N, Phi_N (camb.symbolic.newtonian_gauge; metric a^2[(1+2 Psi)dt^2 - (1-2 Phi)dx^2], so psi = Psi_N,
  phi = Phi_N, theta = k v_c) at k = 0.01, 0.05, 0.2 /Mpc on a dense eta grid; residuals of `Perturb.cdm_reduction`'s
  delta' = -theta + 3 phi', theta' = -H theta + k^2 psi by 4th-order differences, scaled by the max term:
  <= 1e-3 (CAMB's ODE tolerance and the differencing). Twin R3n-M: theta = -k v_c must FAIL. If R3n passes:
  S13d = COMPLETE-WITH-NUMERICS with a new named input **P17 (standard photon-baryon-neutrino Boltzmann physics and
  recombination, as integrated by CAMB 1.6.6)**; else OPEN.
- **S2b, S12d, S14b.** Re-read against section 1; each closes or keeps an exact named residual.

## 5. Lean and MUTATE

DRV1/Closure.lean: `radial_lattice_flux` (telescoping), `radial_lattice_law`. MUTATE M1: drop the centre condition
(zero flux through the centre) -> both fail. Python twins R1n-b-M and R3n-M as above.

## 6. Hygiene

LEAN_NUM_THREADS=2, peak RSS under 6 GB; no sorry; standard axioms; ELV1 read-only; never ChainCert; lakefile.toml
not committed; explicit-path commits; push by replay.
