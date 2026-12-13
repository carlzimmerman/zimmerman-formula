# QW6_G3_PHANTOM_BRAID — FROZEN CRITERIA (committed ALONE, before any script, number, Lean file or capture)

Lane QW6_G3_PHANTOM_BRAID, qwen_4_push wave 2026-12-12. Neon suggestion #2
(`qwen_4_push/neon_suggestions/05_BEST_NEXT_LANES.md` lane 2; `04_TWENTY_LANES_FOR_QWEN4.md` lanes 6
and 14; `01_BREAK_THE_14_OF_17_CEILING.md` N4), read against `QW6_PHANTOM_HEALTH` (NO-GO: no UV
cut-off bounds `c_s^2 < 0` for `w < -1` in the barotropic/`K(X)` class), `QW5_QCD_DE_JOIN`
(`w(0) = -0.95473`, `w(3) = -2.04792`, crossing `z = 0.630542` on arm A1) and `QW5_ACTION_TERM`
(the six exact static zeros; `Q_req = 3.558300 / 4.489800 M_b`; released energy
`9.1373e51 / 1.2727e52 J`). This file is written and committed before the lane holds any script,
number, result, Lean file or capture. It is not edited after the run; corrections go to
`DEPARTURES.md` append-only.

Standing: kappa = 1/2, the share 5.41 and L* are FITTED, never derived; footings never pooled
(canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2 — every collapse quantity is printed per
footing and never combined); the two join arms A1/A2 are printed separately and never averaged;
adopts nothing; changes no gate word. No network. No fabricated number: every figure in the lane is
printed by a committed script and its capture.

---

## 0. The two questions, frozen

**Q-A (the cosmology question).** In the Horndeski kinetic-gravity-braiding (KGB) class

    L = M_Pl^2 R / 2 + G2(X, theta) + G3(X, rho_b) Box theta,     X = -(1/2) g^{mu nu} d_mu theta d_nu theta,

does there exist an explicit `(G2, G3)` in the enumerated class of section 2 that (i) reproduces the
join's dark-energy equation of state `w_DE(z)` with its phantom regime `w < -1` across `z in [0,3]`
(the crossing at `z = 0.630542`, `w(3) = -2.04792` on arm A1), (ii) has strictly positive kinetic
coefficient `A > 0` (no ghost), (iii) has sound speed `0 < c_s^2 <= 1` (no gradient instability,
subluminal), and (iv) has `c_T = c` identically from the `G4 = M_Pl^2/2` structure (no `G5`)?

**Q-B (the collapse question).** In a 1D spherical collapse from turnaround with the shift-symmetric
braid current

    S_braid = int d^4x sqrt(-g) beta_tr rho_b (Theta_clock - Theta_b) w^mu d_mu theta,
    w^mu = h^{mu nu} u_{b,nu},  h^{mu nu} = g^{mu nu} + u^mu u^nu,  u_mu = d_mu theta / sqrt(X),

coupled to the N1 hyperbolic carrier wave mode (the `(d_t rho_c)^2/(4 c_c^2 rho_c)` kinetic term of
`01_BREAK_THE_14_OF_17_CEILING.md` N1.3), does the braid current deliver `Q_deliv >= Q_req` across
`R_3` before shell-crossing, and does more than 80% of the released binding energy
(`9.1373e51 J` canonical / `1.2727e52 J` alt) leave the halo through the carrier waves?

**Frozen verdicts (exactly one of each).**
- Q-A: **HEALTHY** — an explicit `(G2, G3)` in the enumerated class passes (i)-(iv) with every
  number printed; **NO-GO** — no `(G2, G3)` in the enumerated class passes (the obstruction named);
  **OPEN** — the question cannot be decided without a named computation that is not in this lane.
- Q-B: **OUTLET** — `Q_deliv >= Q_req` (both footings separately) **and** radiated fraction `> 0.80`
  of the released energy; **FAIL** — the failing clause named exactly (charge short, shell-crossing
  first, radiative fraction, or sign).
- Q-A and Q-B are reported separately. No verdict of one moves the other.

## 1. The action, the conventions, frozen

Signature `(-,+,+,+)`; `M_Pl^2 = 1/(8 pi G)`; units for the collapse are the record's
`x = r/r_M`, `tau = t sqrt(a0/r_M)`, mass in `M_b`; `r_M^2 = G M_b / a0`. The scalar is `theta`
(the record's clock phase, dimensionless in the record's units); `X = 1/2 theta_dot^2` on FRW.
`Box theta = -(theta_ddot + 3 H theta_dot)` on flat FRW; on a spherical collapse background it is
the 3+1 divergence written out in section 6. `G3` is taken linear in the baryon density,

    G3(X, rho_b) = rho_b * f(X),

so that `G3, rho_b = f(X)` and the braid sector is a two-function model `(G2, f)`. `G4 = M_Pl^2/2`
constant and `G5 = 0` are part of the class, not consequences of it.

**Frozen dictionary.** `rho_theta = 3 M_Pl^2 H^2 - rho_b`, `p_theta = -M_Pl^2 (2 Hdot + 3 H^2)`
(baryons dust, `p_b = 0`), and `w_eff(z) = p_theta / rho_theta` is the quantity compared with the
join's `w_DE(z)`. The join's arms and numbers are imported read-only from
`qwen_4_push/AGENTS_2026_12_12/QW5_QCD_DE_JOIN/qcd_de_join.py` (commit `e2cdbab8de`, criteria
`5f9dc38863`); its `w`, `H`, `rho_DE` are the target background, not this lane's fit.

## 2. The enumerated class of `(G2, G3)` — frozen

With `Lambda = rho_DE(0)^(1/4)` of join arm A1 (`2.253276e-03 eV`) and `Xhat = X / Lambda^4`,
`thetahat = theta / M_Pl`:

    G2(X, theta) = Lambda^4 [ -1 + k1 Xhat + k2 Xhat^2 + k3 Xhat^3 + k4 Xhat^4 ]
                   + Lambda^4 [ v1 thetahat + v2 thetahat^2 ],
    G3(X, rho_b) = rho_b / Lambda^4 * [ g1 X + g2 X^2 / Lambda^4 ],

with `k1..k4, v1, v2, g1, g2` real constants (dimensionless), `G4 = M_Pl^2/2`, `G5 = 0`. This is the
enumerated class. The class is closed: a NO-GO is a statement about these eight coefficients and
these four powers only, and the report says so. The reconstruction route of section 4 is the method
by which the coefficients are found; it is not an enlargement of the class. Any coefficient set
outside `{k_i, v_i, g_i}` — a spline, a piecewise function, a new field — is a departure and is
reported as one, not as a pass.

**Frozen elimination rule.** `G2 = 0` (pure `K(X)`, `G3 = 0`) is the `QW6_PHANTOM_HEALTH` class and
is excluded by that lane's NO-GO; this lane's construction must use the `G3` braiding. `G3 = 0`
with `G2 != 0` is computed anyway as the reduction control (C3).

## 3. The background equations — to be derived, with their frozen checks

The lane derives, symbolically (`sympy`, exact rational coefficients, residuals printed), from the
minisuperspace action `S/V = int dt a^3 [ 3 M_Pl^2 (2H^2 + Hdot) + G2 - G3 (theta_ddot + 3 H theta_dot) ]`:

- the Friedmann constraint `3 M_Pl^2 H^2 = rho_b + rho_theta(G2, G3)`;
- the pressure equation `M_Pl^2 (2 Hdot + 3 H^2) = -p_theta(G2, G3)`;
- the scalar equation (the `theta` Euler-Lagrange equation), which must be identical to the
  conservation of the theta sector up to the `rho_b` exchange term implied by `G3, rho_b != 0`.

**Frozen checks (must pass, residual exact or printed tolerance):**
- **C3a the `K(X)` reduction.** With `G3 = 0`, the derived `rho_theta`, `p_theta` reduce to
  `2 X K,X - K` and `K`; with `K = X` they give `rho = X`, `p = X`, `w = +1`; with `K = -Lambda`
  they give `rho = Lambda`, `p = -Lambda`, `w = -1`.
- **C3b the canonical limit.** `G2 = X - V`, `G3 = 0` gives `c_s^2 = 1` exactly (section 5).
- **C3c the conservation identity.** On the reconstructed background, `rho_theta_dot + 3H(rho_theta +
  p_theta) = -Q_exchange` with `Q_exchange` the `G3, rho_b` term; the identity is checked
  symbolically and must close to residual 0. The baryon sector is dust with its own `rho_b_dot =
  -3H rho_b`; the exchange is reported, not assumed zero. The construction must state the size of
  the exchange; if it exceeds 1% of `3H rho_b`, the join's own `rho_b(z)` is modified and the
  construction is reported as not faithful to the join (a departure).

## 4. The construction — frozen procedure and frozen thresholds

**Target.** The join's arm A1 `w_DE(z)` on the frozen grid `z = 0, 0.25, 0.5, 0.63, 0.75, 1, 1.25,
1.5, 2, 2.5, 3` (11 nodes), and arm A2 in parallel. The crossing is `0.630542` (A1) / `0.743323`
(A2); `w(3) = -2.04792` (A1) / `-2.04564` (A2).

**Frozen w-fit bar.** `max_z |w_model(z) - w_join(z)| <= 0.02` on the 11 nodes of both arms,
`|z_cross,model - 0.630542| <= 0.02` (A1) (`0.743323` A2), and `w_model(3) < -1`. The phantom band
is `z in (z_cross, 3]`; on it the model must have `w_model < -1`. Below the crossing the sign must
follow the join (no second crossing in `[0,3]`).

**Frozen health bar.** On the same 11 nodes of both arms, computed from the exact quadratic action
of section 5:
- `A > 0` at every node (no ghost);
- `0 < c_s^2 <= 1` at every node (no gradient instability, subluminal);
- `c_T^2 = 1` identically (symbolic identity, section 5), reported as `max |c_T^2 - 1| = 0`.

**Frozen construction procedure (reported as such).** Fix `G3` in the two-parameter form of section
2; reconstruct `(G2)` along the join background by the standard KGB inverse route: the two
background equations are solved algebraically for `(G2, G2,X)` along a chosen `X(t)` trajectory;
integrability `dG2/dt = G2,X Xdot + G2,theta thetadot` is then imposed, which fixes the trajectory
`X(t)`; `G2(X, theta)` is recovered from the resulting table. The recovered table is then fitted by
the section-2 polynomial, and the fit residual in `w` is included in the frozen `0.02` bar (no
separate budget). If no `(g1, g2)` and no polynomial fit pass, the Q-A word is NO-GO (class) with
the obstruction printed, and the wider-function question is reported as OPEN with the exact missing
step named.

**Frozen scanning set.** `g1/Lambda^4 in {0}` (control), and `g1/Lambda^4` scanned over the
positive/negative decades `10^{-2}, 10^{-1}, 1, 10, 10^2` with `g2 = 0` first; then the
two-parameter grid `g1, g2 in {0, +-1, +-10} x Lambda^4`. The first passing point is reported with
all coefficients; the set is printed. No point may be added after the run.

## 5. The scalar quadratic action, `A`, `c_s^2`, and `c_T^2` — definitions frozen

**The quadratic action.** On flat FRW in unitary gauge (`delta theta = 0`), with the scalar mode
`zeta`, the lane derives the quadratic action

    S_2 = int dt d^3k a^3 [ (A/2) zeta_dot^2 - (B/2) (k^2/a^2) zeta^2 ],

after eliminating the lapse and shift constraints, with `A`, `B` exact functions of
`(X, H, theta_dot, theta_ddot, G2,X, G2,XX, G3,X, G3,XX, M_Pl^2)`. `A` is the kinetic coefficient
(the no-ghost quantity); `B` is the gradient coefficient; `c_s^2 = B/A` exactly. The derivation is
validated by the two limits C3a/C3b (with `G3 = 0`, `A` and `B` must reproduce the k-essence
`A prop. K,X + 2 X K,XX`, `B prop. K,X`, `c_s^2 = K,X/(K,X + 2 X K,XX)`; with `K = X`, `c_s^2 = 1`).

**Frozen health inequalities.**
- `A > 0`: no ghost.
- `B > 0`, equivalently `c_s^2 > 0`: no gradient instability.
- `c_s^2 <= 1`: subluminal scalar.
These are the exact inequalities the `QW6_PHANTOM_HEALTH` lane proved cannot hold with `w < -1` in
the `K(X)` class (its `cs2_neg_of_product_neg`, `health_excludes_phantom`); the KGB braiding terms
in `A` and `B` are what this lane tests as the escape.

**`c_T^2`.** For `L = M_Pl^2 R/2 + G2 + G3 Box theta` the tensor quadratic action is

    S_T = int dt d^3k a^3 (M_Pl^2/8) [ (G_T/M_Pl^2) h_dot^2 - (F_T/M_Pl^2) (k^2/a^2) h^2 ]

with `F_T = G4 = M_Pl^2/2`, `G_T = G4 - 2 X G4,X - X G5,phi = G4` (G5 = 0, G4 constant), hence
`c_T^2 = G_T/F_T = 1` identically on every background (FRW and spherical). The identity is proved
algebraically (sympy, residual 0) and in Lean (`QW6PhantomBraid.lean`, standard axioms, the module
containing `cT2_eq_GT_div_FT` and `cT2_eq_one`); the Lean module also contains the `G4 = const`
twin's false statement. **The G4 clause is: `c_T^2 = G_T/F_T` with `G_T = F_T = G4`, and
`c_T/c = 1` to machine zero on every numbered background of the run.**

## 6. The collapse test — the device, frozen

This is the lane's own 1D device, stated exactly; it is not the record's 2400-shell S-cos run and
does not claim to be. All quantities below are dimensionless in the record's units.

**6.1 Two Lagrangian fluids, `N_s = 480` shells each.**
- *Baryon shells* carry the baryon mass `M_b` (total `5.41 M_b`, the record's share `X`), initially
  distributed with the law profile shape and co-located with the charge shells; they feel gravity
  only.
- *Charge shells* carry the charge `Q` (total available `59.5 M_b` = the record's patch `P_patch`);
  they feel gravity plus the record's carrier force `W'(p)`, `p = (Q - C)/x^2`,
  `W'(p) = p/(1-|p|)`, with `C` the carrier enclosed mass from the record's own equation
  `C_xx - 2 C_x/x = -eta^2 (Q - C)/(1-|p|)`, `eta = mu r_M`, `mu = 198/Mpc` (the record's benchmark).
- Initial state `tau = 0`: both fluids at rest (turnaround), radii from the law profile with
  `M(<R_3) = C_law(R_3) M_b` and `M(<x_ta) = 59.5 M_b` (the record's two anchors; the power-law
  index is computed from them and printed); the charge is the donor population placed outside
  `R_3` (zero charge inside `R_3` at `tau = 0`, the record's `QW4_G0B_FLUX` fact).
- Equation per shell: `x'' = -(m_b(<x) + Q(<x))/x^2 + W'(p)` for charge shells;
  `x'' = -(m_b(<x) + Q(<x))/x^2` for baryon shells. (The braid's momentum back-reaction is
  neglected at the stated order; the neglected force is bounded and printed, and if it exceeds 1%
  of gravity the run is reported as a departure.)

**6.2 The braid current.**
    J(x,tau) = beta_tr rho_b(x,tau) (Theta_clock - Theta_b) (u_b - u_clock) u_clock,
    Theta = (1/x^2) d_x (x^2 u),   u_clock = d_x theta = the charge-fluid velocity.
`beta_tr` is dimensionless in these units; its natural (gravitational-strength) value is
`beta_tr = 1`. The frozen test runs `beta_tr = 1` first; the required value
`beta_tr,req = Q_req / Q_deliv(1)` is reported beside it, with the perturbative ceiling
`|beta_tr| <= 4 pi` (beyond that the operator is outside the perturbative KGB expansion and the
result is EFT-uncontrolled; the word is FAIL (EFT-uncontrolled coefficient)).

**6.3 The charge bookkeeping.**
`Q_deliv` is the charge transported across `R_3` **by the braid current alone**:
    Q_deliv(tau) = - int_0^tau 4 pi R_3^2 J(R_3, tau') d tau',
positive inward. The total charge inside `R_3` (including the infall of charge shells) is printed
separately; it is not `Q_deliv`. The no-braid run (`beta_tr = 0`) is the control C1.

**6.4 Shell-crossing.** The run stops at the first `tau_x` at which any adjacent shell pair
inverts (`x_{i+1} < x_i`) or any shell reaches `x < 0.02`; if `Q_deliv(tau_x) < Q_req` the word is
FAIL (shell-crossing first), with `tau_x` and the shortfall printed.

**6.5 The N1 wave and the radiative fraction.**
The carrier perturbation `delta C(x,tau)` obeys the hyperbolic 1D radial equation
    delta C_tt - c_c^2 (1/x^2) d_x (x^2 d_x delta C) + m_c^2 delta C = S,
with `c_c = 1` (the natural velocity unit `sqrt(G M_b/r_M)`), `m_c = 0`, absorbing outer boundary
at `x_out = 1.5 x_ta`, and the source
    S(x,tau) = (dE/dtau) / (4 pi x^2) * Gauss(x; R_3, R_3/4),   int 4 pi x^2 S dx = dE/dtau,
where `dE/dtau = (DeltaE_record / Q_req) dQ_deliv/dtau` is the gravitational energy released by the
braid-delivered charge (the record's `DeltaE = G M(<R_3) Q_req (1/R_3 - 1/x_ta)` =
`9.1372904310e51 J` canonical / `1.2726878524e52 J` alt, `QW5_ACTION_TERM`). Energy density
`e = (1/2)[(delta C_t)^2 + c_c^2 (d_x delta C)^2 + m_c^2 delta C^2]`, radial flux
`F = -c_c^2 delta C_t d_x delta C * 4 pi x^2`; the **radiated fraction** is
`int_0^{tau_end} F(x_out) dtau / DeltaE_deliv`, with `DeltaE_deliv = (DeltaE_record/Q_req) Q_deliv`.
The run continues for `2 x_out / c_c` after the collapse stops, so that the escaping wave is
counted; that extra time is printed. The bar is `> 0.80`. A scan over `c_c in {0.5, 1, 2, 4}` is
printed beside the `c_c = 1` verdict and does not replace it.

**6.6 The six exact static zeros.** Each is computed with its own witness:
- **G0a (static limit):** with every velocity set to zero, `J = 0` identically (all factors carry a
  velocity); the collapse run's static initialization must return `|J| <= 1e-12` at every shell.
- **G1 (Cassini quadrupole):** `int (3 cos^2 - 1)/2 dOmega = 0` for a radial current, sympy exact.
- **G3 (gamma-1, beta-1):** the braid term contains no derivative of the metric (only
  `sqrt(-g)`, `rho_b`, `Theta`, `w`, `d theta`), so the PPN coefficients are the record's; the
  symbolic `d(metric)` coefficient set is empty.
- **G4 (`c_T = c`):** section 5's identity, Lean-proved and numerically `max |c_T^2-1| = 0`.
- **G5 (slip):** the braid stress is `T_{mu nu} prop. J_(mu d_nu) theta` (a pure trace plus a
  radial vector piece); its transverse-traceless projection is zero identically (sympy), so
  anisotropic stress is exactly 0.
- **G9 (preferred frame):** `int n_i dOmega = 0` (l = 1 moment of a radial current), sympy exact.
A zero that is not exact (residual above `1e-12`) is a FAIL of that zero and is named.

## 7. Twins (each must FAIL on content; each numeric run exits 1; each Lean twin fails to compile)

- **T1 `A_neg` — the ghost twin.** Asserts the constructed model has `A <= 0` (or that a model
  with `A < 0` is healthy). Must fail: the construction's `A > 0` at every node is a computed
  number; the twin's health check returns FAIL on its own `A`. Lean: a file asserting `A <= 0`
  for the constructed coefficients fails to compile (the constructed theorem is `0 < A`).
- **T2 `cs2_out` — the sound-speed twin.** Asserts `c_s^2 > 1` or `c_s^2 < 0` is acceptable. Must
  fail: the frozen band is `0 < c_s^2 <= 1`, checked at every node.
- **T3 `G4_broken` — the tensor twin.** Asserts `c_T != c` (a `G4(theta)` or `G5 != 0` variant).
  Must fail: the `c_T^2 = G_T/F_T` identity gives 1 for the class's `G4`; the twin's `G_T != F_T`
  gives `c_T^2 != 1` and fails the G4 clause. Lean twin fails to compile against `cT2_eq_one`.
- **T4 `shift_broken` — the static-zero twin.** Asserts the braid current is nonzero on a static
  configuration (`u = 0`). Must fail: `J = 0` by construction; the static witness returns zero.

If a twin PASSES, the criteria are wrong and `DEPARTURES.md` must say so.

## 8. Controls (each must PASS / compile)

- **C1 — the canonical `w = -1` collapse (the ΛCDM control).** With `beta_tr = 0` and a pure
  cosmological-constant equation of state (`w = -1` exactly) the collapse device must run to
  completion, return a finite `Q_deliv = 0` (no braid), finite shell trajectories, and the record's
  baseline delivery order (the total charge inside `R_3` is reported; the record's own
  `D_3 = 0.08570 / 0.07770` value is quoted for comparison, not required as an equality). Lean:
  the `w = -1` marginal control `c_s^2 = 0 => omega^2 = 0` compiles.
- **C2 — the record's numbers.** `Q_req`, `R_3`, `r_M`, `DeltaE`, `C_law(R_3)` are re-read from the
  committed JSONs of `QW5_G11A_WITNESS`, `QW5_FORMATION_NORM`, `QW5_ACTION_TERM` and reproduced
  to the printed digits; a mismatch stops the lane.
- **C3 — the `K(X)` and canonical reductions.** Section 3 C3a/C3b; sympy residuals 0.
- **C4 — the `c_T` identity.** Numeric `G_T/F_T - 1` over the run's backgrounds `= 0` to
  `1e-15`; the Lean module compiles.
- **C5 — convergence.** The collapse's `Q_deliv` with the time step halved agrees to `1e-3`
  relative; the wave's radiated fraction to `1e-2` absolute.
- **C6 — the dipole / conservation.** The braid current's total charge is conserved:
  `Q(<R_3) + Q_donor + Q_out = const` to `1e-6` relative (the shift-symmetric dipole); the
  outward flux at `x_ta` equals the inward flux at `R_3` up to the accumulation term, printed.

## 9. Words (exactly these; nothing else)

`PROVED (scope)` / `PROVED MODULO <named step>` / `OPEN (step)` / `REFUTED` / `NOT EVALUATED` /
`STATEMENT FALSE`, plus the two lane outcomes of section 0. A failing clause carries the exact
number that fails it. The absence of a construction is a result; it is not reported as a failure
of the lane.

## 10. Files this lane will produce (nothing outside its own folder)

`FROZEN_CRITERIA.md` (this file, committed alone), `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`,
`scripts/kgb_derive.py`, `scripts/kgb_construct.py`, `scripts/collapse.py`, `scripts/assemble.py`,
`scripts/check.py`, `scripts/run_all.sh`, their `.out` captures and the merged
`QW6_G3_PHANTOM_BRAID_results.json`; `QW6PhantomBraid.lean`, `build_qw6.py` and its captures
(`qwb_build.out`, `qwb_axioms.out`, `qwb_twins.out`, `qwb_anchors.out`); `twins/` (numeric twin
captures and the Lean twins), `twins/controls/`. `_scratch/` stays untracked and is not committed.
No absolute repo path in any committed output.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
