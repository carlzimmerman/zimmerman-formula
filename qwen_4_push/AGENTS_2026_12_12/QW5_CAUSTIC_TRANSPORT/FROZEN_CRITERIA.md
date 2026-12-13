# QW5_CAUSTIC_TRANSPORT — frozen criteria (the caustic-adapted transport identity)

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_CAUSTIC_TRANSPORT`, wave 2026-12-12. Committed
ALONE first, before any script, number, run output, Lean file or JSON exists in this
folder. Read with `../../AGENTS_2026_12_11/BRIEF.md`,
`../WAVE5.md` and `../WAVE5_STATUS.md`.

Lane question (QW5_G0B_SURFACE REPORT.md section 10, open step 5; QW5_G0B_POST REPORT.md
section 9; QW4_G0B_FLUX REPORT.md section 9 step 5): **formulate and prove the
caustic-adapted (distributional / shell-sum) transport identity whose exact discrete
content is the count ledger, and state precisely what fails in the smooth-band limit.**

The smooth-band form is QW4's identity `dQ/dt = 4 pi R^2 (N Rdot - J) + S` evaluated with
the device's band statistics (`N_out`, `v_out`) at a prescribed moving surface. At the
caustic surface QW5_G0B_SURFACE measured its ratios `I/Delta Q` at 4788.6, -14314.8,
-2659.3, 5775.9, -3511.2, -21768.7 (band `w = 0.05`, six graded cells) while the exact
count ledger closed at 2.1e-15..1.4e-14. This lane explains and proves that split; it
does not re-measure either number as its own result (both are read-only inputs).

Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Footings canonical (`a0 = 9.3603e-11 m s^-2`) and alt (`1.1312e-10`) are never pooled. No
network. No fabricated numbers: every number in the REPORT is produced by a committed
script of this lane or read from a committed file named inline.

## 1. The object: the shell measure and its pairings (definitions, frozen)

**D1 (shell configuration).** At a time `t` the device state is a finite index set `I`
(the device: `N = 2400` labels) with

- masses `m_i > 0` (Msun), constant in `t` (the label charge `dM_i`; Rule 2 / CSD1's
  independent-shell bookkeeping), and
- radii `r_i(t) > 0` (kpc), with velocities `v_i(t) = dr_i/dt` (kpc/Gyr).

**D2 (shell measure).** `mu_t := sum_i m_i delta_{r_i(t)}`, a finite positive measure on
`(0, inf)`. This — not a density — is the object the device carries: at a fold the
label map is critical and the Eulerian density is a sum of atoms.

**D3 (pairing / test).** For `psi : (0,inf) -> R`,
`<mu_t, psi> := sum_i m_i psi(r_i(t))`. This is the distributional pairing of `mu_t` with
the test `psi`, and it is the only object this lane needs.

**D4 (indicator test and enclosed charge).** `chi_R(r) := 1 if r <= R else 0`;
`Q(t; R) := <mu_t, chi_R> = sum_{r_i(t) <= R} m_i`. The convention is **inclusive**
(`r_i = R` counts as inside; QW5_G0B_SURFACE section 3, unchanged): a fold point is a
shell on the surface, and the strict convention returns zero by construction there.

**D5 (moving surface).** `R : [t0,t1] -> (0,inf)`, arbitrary (no regularity assumed for
the exact statement S3a; `C^1` for the jump statement S3c).

**D6 (count ledger, per consecutive output pair k -> k+1).**
`q_in,k := sum of m_i over crossing events outside -> inside`;
`q_out,k := sum of m_i over crossing events inside -> outside`; events are counted with
multiplicity inside the output interval (a shell that leaves and returns contributes
both). `nout`, `nin` are the event counts.

**D7 (fold; the caustic).** With the fixed label grid `X_i` and `J_i = (r_{i+1} - r_i)/(
X_{i+1} - X_i)`, a fold point is a label `i` with `J_{i-1} J_i < 0`; its radius is `r_i`
(QW5_G0B_SURFACE section 2, unchanged). The **fold shell** is the shell at that radius.
At a fold `dr/dlambda = 0` while the shell keeps its mass: `Delta r -> 0` with
`Delta m` fixed.

**D8 (band statistics, the record's, unchanged).** At radius `R` and relative width `w`:
`B_w(R) = {i : R <= r_i < (1+w)R}`; `V(w) = (4 pi/3) R^3 ((1+w)^3 - 1)`;
`N_out = (sum_{i in B_w} m_i)/V`; `v_out = (sum m_i v_i)/(sum m_i)` over `B_w`;
`I_w = int 4 pi R^2 N_out (Rdot - v_out KMS) dt`, `KMS = 1.022712165` kpc/Gyr per km/s,
`Rdot` from CSD1's `+-0.25 Gyr` local linear fit. This is `qw5_surf_lib.band_of` /
`qw5_surf_lib.identity` reimplemented from its printed formulas, not imported.

**D9 (smooth / absolutely continuous density).** A density `rho(r,t)` with
`Q(t) = int_0^{R(t)} 4 pi r^2 rho dr` and the continuity equation
`d_t rho + (1/r^2) d_r (r^2 rho v) = 0` (no source).

## 2. The statements to be proved (frozen here, before any proof exists)

**S1 (pairing transport, smooth tests).** Let `m_i` be constant in `t` and
`r_i in C^1([t0,t1])`, `psi in C^1`. Then for all `t in [t0,t1]`

    d/dt <mu_t, psi> = <mu_t, v psi'> = sum_i m_i v_i(t) psi'(r_i(t)),

and, exactly (no remainder), for some `xi_i` between `r_i(t0)` and `r_i(t1)`,

    <mu_{t1}, psi> - <mu_{t0}, psi> = sum_i m_i psi'(xi_i) (r_i(t1) - r_i(t0)).

**S2 (distributional form).** For every `zeta in C_c^inf((t0,t1))` and
`psi in C_c^inf((0,inf))`

    - int zeta'(t) <mu_t, psi> dt = int zeta(t) <mu_t, v psi'> dt,

i.e. `d_t mu + d_r (v mu) = 0` in `D'((0,inf) x (0,T))`, with `(v mu)_t =
sum_i m_i v_i(t) delta_{r_i(t)}`. No smoothness of the spatial distribution is used.

**S3 (indicator / moving surface / count ledger).** (a) For arbitrary `R_k` and
arbitrary shell trajectories, `Q_K(R_K) - Q_0(R_0) = sum_k (q_in,k - q_out,k)` **exactly**
— the count ledger. Equivalently: the ledger is S3a, the pairing transport identity
evaluated on the indicator tests `chi_{R_k}`. (b) Each single crossing contributes
exactly `+m` (entering) or `-m` (leaving): the moving-surface derivative of a shell
measure is a pure sum of atoms in time. (c) If `r_i, R in C^1` with finitely many
crossing instants and `r_i'(t_i) != R'(t_i)` there, then as distributions
`dQ/dt = sum_i m_i sigma_i delta(t - t_i)`, `sigma_i = sign(R'(t_i) - r_i'(t_i))`; if
`r_i'(t_i) = R'(t_i)` (the fold shell, tangent to the surface) the shell contributes
**no jump**.

**S4 (the fold shell is an atom; no smooth density at a caustic).** (a) `mu_t` has an
atom of weight `m_i` at every shell radius; at a fold the fold shell is an atom **on**
the surface. (b) If `J = Delta r / Delta lambda = 0` and `Delta m != 0`, no finite `N`
satisfies `N (J Delta lambda) = Delta m`: the density read at a fold does not exist.
(c) For the band `[R,(1+w)R]` holding exactly the fold shell of mass `m`,
`N_out = m/V(w)` and `N_out w <= m/(4 pi R^3)`, so `N_out -> inf` like `1/w`.
(d) Continuum limit: for a non-degenerate quadratic fold
`r(lambda) = r_* + A (lambda - lambda_*)^2 (1 + O(|lambda-lambda_*|))`, `A != 0`, and a
smooth label density `w(lambda)` with `w(lambda_*) > 0`, the Eulerian density

    rho(r) = (w(lambda_*)/(4 pi r_*^2 sqrt(|A|))) (r - r_*)^(-1/2) (1 + O((r-r_*)^(1/2)))

as `r -> r_*+`, hence `rho` is unbounded at the fold, `M(r) - M(r_*) = O((r-r_*)^(1/2))`,
and the band density `Nbar(w) ~ w^(-1/2)`.

**S5 (what the smooth-band formula assumes, and where it fails).** The formula
`dQ/dt = 4 pi R^2 rho(R) (Rdot - v(R)) + S` is the a.c. part of the mixed statement
`dQ/dt = 4 pi R^2 rho(R)(Rdot - v(R)) + sum_j a_j sigma_j delta(t - t_j) + S`. At a
caustic the first term is absent (there is no `rho(R)`) and the second is the whole
content; the band estimator `I_w` substitutes `m_band/V(w)` for the nonexistent `rho(R)`
and `v_out` for `v(R)`, so it carries an `O(1/w)` factor of the band volume.

## 3. Checks and thresholds (fixed here, before any number exists)

Every check prints `[name] measured: <value>` / `threshold: <rule>` / `PASS|FAIL`.

- **P1 — S1 witness (smooth tests, exact flow).** On the analytic fold flow
  `r(lambda,t) = lambda + A(t) lambda^2`, `A(t) = -t/(2 lambda_0)`, with `N = 2400`
  shells and three tests `psi in {exp(-r^2/2), 1/(1+r^2), r^3}`: the derivative identity
  by central differences (order `>= 1.8`), the integrated identity by quadrature, and the
  mean-value form by locating each `xi_i`. Worst relative residual `<= 1e-8`.
- **P2 — S3a exact, rational arithmetic.** Twelve random configurations (`N = 9`, masses
  and radii drawn as exact rationals, including at least one exact tie `r_i = R` per
  draw and one shell crossing out and back): the residual
  `(Q_1 - Q_0) - (q_in - q_out)` is **exactly 0** in `Fraction` arithmetic on every
  draw; included draws with an empty crossing set and with a shell sitting exactly on
  the surface at both times.
- **P3 — S3a/S3c record replay.** The committed `QW5_G0B_SURFACE_results.json` `P7_rows`
  (six graded cells): `|Delta Q - (q_in - q_out)|/|Delta Q| <= 1e-12`, and
  `Q <= q_total`. The committed values are 5.0e-15..8.8e-15; the check re-derives the
  identity from the committed numbers, not from the device.
- **P4 — S4b/S4c exact algebra.** (a) the no-density statement: an exhaustive scan over
  all finite `N` candidates with `J = 0`, `Delta m != 0` leaves the residual
  `-Delta m != 0` — reported; (b) the one-shell band: `N_out(w)` fitted over
  `w in [1e-3, 1e-1]` has exponent `-1 +- 0.02`, and `N_out w 4 pi R^3/m in [1/3, 1]`
  for every `w in (0,1]` (the exact inequality `(1+w)^3 - 1 >= 3w`).
- **P5 — S4d continuum fold exponent.** The exact cusp density
  `rho(r) = (1/4 pi r^2) sum_{roots} w(lambda)/|r'(lambda)|` on the analytic fold:
  the log-log slope over four decades is `-0.5 +- 0.01`, and the measured coefficient
  divided by the predicted `w(lambda_*)/(4 pi r_*^2 sqrt(|A|))` lies in `[0.99, 1.01]`
  at the smallest `delta`. Two weight functions (`w = 1`, `w = 1 + lambda`) and two
  fold curvatures (`A = -1`, `A = -3/2`).
- **P6 — the smooth-band failure on the synthetic fold.** At the fold surface of a
  synthetic configuration carrying both the fold shell and one exterior ("passing")
  shell in the band: (a) `I_w` fitted over `w in [0.02, 0.2]` has exponent
  `-1 +- 0.1` (it diverges as the band narrows); (b) `|I_w/Delta Q| >= 10` at `w = 0.05`;
  (c) the same configuration with the exterior shell removed gives `|I_w| <= 1e-12`
  (the estimator reads the exterior shell, not the surface) — the mechanism, printed.
- **P7 — the record's own band ladder is non-convergent.** From the committed
  `QW5_G0B_SURFACE_results.json` `P10_rows` (three widths x six cells):
  `|ratio(0.05)|/|ratio(0.20)| >= 3` in every cell, and the per-cell local exponent
  `log(|ratio(0.05)|/|ratio(0.20)|)/log(4)` in `[0.8, 1.3]`. The measured exponents are
  printed per cell; they are the fingerprint of the discrete `1/w` law, not the
  continuum `w^(-1/2)` law.
- **P8 — positive control: the estimator is right off the caustic.** QW4's K4 identity
  at the record's `R_3` recomputed from the committed CSD1 S-cos runs (`A = 11.3`, six
  runs) with this lane's own implementation of D8: corrected `I/Delta Q in [0.75,1.25]`
  on all six runs, and the reproduction of QW4's stored ratios to `<= 5e-3` absolute.
  This shows the estimator is not broken; it fails only where the surface sits on a
  caustic.
- **P9 — smooth witness control (D9).** The exact a.c. solution
  `rho(r,t) = f(r e^{a t}) e^{3 a t}`, `v = -a r`, `f(s) = e^{-s^2}`: the Reynolds
  identity holds with finest relative residual `<= 1e-9` and convergence order
  `>= 1.9`; the shell discretisation of the same `Q` converges at order `>= 1.9` in `N`.
- **P10 — Lean.** Build from source into an empty folder outside the repository with the
  record lake build folder off `LEAN_PATH`; zero errors; zero sorry; every theorem's
  axioms exactly `[propext, Classical.choice, Quot.sound]`; twins 4/4 fail on content;
  controls 4/4 compile; anchors unchanged; peak resident memory printed; the run ends
  with `QW5_CAUSTIC_TRANSPORT BUILD OK` only if all of that holds.

## 4. The Lean core (frozen statements; names fixed here)

Namespace `QW5.CausticTransport`, one module `QW5CT_Core.lean`:

1. `pairing_const` — `<mu, 1> = sum_i m_i` (mass conservation with the constant test).
2. `pairing_linear` — the pairing is linear in the test.
3. `pairing_mono` — `m_i >= 0`, `psi <= chi` pointwise implies `<mu,psi> <= <mu,chi>`.
4. `enclosed_eq_pairing` — `Q(R) = <mu, chi_R>` (D4 is the pairing).
5. `enclosed_le_total`, `enclosed_nonneg`.
6. `ledger_exact` — S3a: `Q_1 - Q_0 = q_in - q_out`, no remainder.
7. `ledger_telescope` — the integrated form over a partition of the time axis.
8. `single_crossing_in`, `single_crossing_out` — S3b: one crossing moves `Q` by `+-m`.
9. `no_density_at_fold` — S4b: `J = 0`, `Delta m != 0` admits no finite density.
10. `band_density_divergence` — S4c: `N_out w <= m/(4 pi R^3)`.
11. `pairing_change_mvt` — S1 (mean-value form), per shell, by
    `exists_deriv_eq_slope`.
12. `pairing_transport` — S1 assembled: the exact change of a smooth pairing equals the
    sum of the per-shell mean-value terms.

Witnesses: `QW5CT_Witness.lean` instantiates every hypothesis set (a 3-shell
configuration with explicit rational masses and radii, a tie `r_i = R`, a crossing, and
`J = 0` with `Delta m != 0`).

## 5. Twins and controls

Twins — each must FAIL on content (Python: exit 1 with the catching numbers; Lean: a
compile error inside the twin file, not an import error):

- **T1 — drop the Jacobian measure.** Read the fold density as
  `N = Delta m/(J Delta lambda)` with `J = 0`; must be non-finite (inf/NaN) and must be
  caught by the finiteness gate, while the exact ledger still closes.
- **T2 — use the smooth formula at the fold.** Read `I_w/Delta Q` from the band
  estimator at the fold; must exceed the frozen `>= 10` error factor (caught), against
  the exact ledger's `1`.
- **T3 — strict-inside convention.** `Q_strict = sum_{r_i < R} m_i` drops the atom on
  the surface; must miss the ledger by exactly the surface shell's mass (relative error
  `>= 0.5` at a configuration with the fold shell on the surface).
- **T4 — the indicator treated as continuous in R.** Claim `Q(R + eps) = Q(R)` for all
  `eps > 0`; must miss by the atom mass `m` (`>= 1e-6` absolute and `>= 0.5` relative).

Controls — each must compile/pass (exit 0):

- **CT1 — smooth witness** (P9): the a.c. Reynolds identity and its convergence.
- **CT2 — exact rational ledger** (P2).
- **CT3 — record ledger replay** (P3).
- **CT4 — QW4 K4 reproduction** (P8).

Lean twins `twins/T1_*.lean .. T4_*.lean` and Lean controls
`twins/controls/CT1_*.lean .. CT4_*.lean`, one for one.

## 6. Verdict rule (frozen words)

- **CAUSTIC TRANSPORT PROVED (scope)** iff P1-P9 PASS and P10 PASS, with the scope
  stated exactly as: *finite shell measure (D1/D2), C^1 and indicator tests, per-shell
  mass conservation; the refinement limit of the device measure (D2 with N -> infinity)
  is named OPEN below and is not used by any statement or number of this lane.*
- **PROVED MODULO one structure (exact)** iff every check passes except that exactly one
  named statement of S1-S4 is carried by an exact symbolic/numeric certificate and not
  by Lean (the Lean file then leaves it as a `def : Prop` that nothing depends on, or
  the statement is scoped to a hypothesized regularity); the one structure is named in
  the REPORT and in DEPARTURES.
- **OPEN (exact step)** iff any of P1-P9 FAILs, or P10 fails in a way that leaves more
  than one statement uncarried. The failing check and the exact step are printed.
- The lane never writes a gate word for the record, never adopts anything, never regrades
  QW4, QW5 or CSD1.

A negative result is a deliverable: if the distributional identity cannot be closed, the
REPORT says which statement fails and what it costs. An invented PASS is the one fatal
error.

## 7. What this lane does not claim (scope, frozen before the fact)

1. **It does not identify the refinement limit.** The statement that the `N -> infinity`
   limit of the device's shell measures exists and equals a continuum multi-stream
   (phase-space) measure is QW5_G0B_SURFACE's open step 1 and is named OPEN here. No
   number of this lane depends on it. Every statement S1-S4 is about the finite measure.
2. **It does not re-measure `D_3`, does not move G0b, and does not re-run the 2400-shell
   device.** The record numbers (count ledger, band ratios, QW4 ratios) are read from
   committed files and re-checked, never replaced.
3. **It does not prove that the device's fold is exactly quadratic.** S4d is stated as a
   hypothesis (`A != 0`, `w(lambda_*) > 0`); the synthetic model verifies the formula on
   the exact quadratic map, and the device's own fold measure (`J_min -> 0`, single
   argmin cell) is cited, not upgraded to a proof of non-degeneracy.
4. **It does not touch the fitted numbers.** 5.41 and L* stay FITTED; kappa = 1/2.

## 8. Deliverables and commit discipline

`FROZEN_CRITERIA.md` (this file, alone first); `REPORT.md`; `DEPARTURES.md`;
`SOURCES.md`; `qw5_ct_lib.py`, `qw5_ct_theory.py`, `qw5_ct_record.py`,
`qw5_ct_twins.py`, `qw5_ct_merge.py` with their `.out` captures;
`QW5_CAUSTIC_TRANSPORT_results.json`; `QW5CT_Core.lean`, `QW5CT_Witness.lean`,
`build_qw5ct.py` with `qw5_ct_build.out`, `qw5_ct_axioms.out`, `qw5_ct_twins.out`,
`qw5_ct_anchors.out`; `twins/` and `twins/controls/`. `_scratch/` is untracked.

Pathspec commits only; `git diff --cached --name-status` before every commit; unstaged
foreign files left alone; no absolute repo paths in committed outputs; every committed
file ends with the termination line; footings never pooled; no network.

## 9. Doors closed (carried; not reopened)

- QW4_G0B_FLUX: the corrected sign `J = -N grad xi` is verified at the record's `R_3`
  (0.9123-1.0068); the failure is the integrated flux magnitude; donor and energy books
  pass. This lane does not re-read those numbers as its own.
- QW5_G0B_POST: device reproduced bit-for-bit; the continuation moves `D_3` by
  `<= 1.168 %`; the target FAILs 11.5-12.8x; the band identity holds 0.935-1.002 where
  the arms complete and fails where the wall is off. The count ledger is the device's
  and is cited, not re-derived.
- QW5_G0B_SURFACE: the derived surface is a single oscillating caustic shell; `D_3` at it
  is 0.09353 canonical / 0.00419 alt (FAIL); the band identity FAILs there with ratios
  4788.6..-21768.7; conservation is exact; open step 5 is this lane's question.
- QW5_FORMATION_CONT: fold caustic at the inner material edge (`J_min -> 0`, pair (0,1));
  multi-stream continuation exists modulo the energy gate.
- CSD1/FLD1/COL1: the S-cos histories, `A = 11.3`, the device caveats (label charge
  behind the fold; central reflection not from the action).
- `CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md`: 5.41 free; changing rules 5 or 6 is
  a new candidate and out of scope.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
