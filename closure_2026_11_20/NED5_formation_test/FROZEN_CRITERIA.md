# NED5 frozen criteria: does a falling clock come to stand under the key No^3 / rb?

kappa = 1/2 FITTED; not theory closed. Adopts nothing. A formation test of a candidate, not a construction.
Untracked lane (commit freeze until Gaia DR4); nothing committed. Cold dark energy is a gravitating field component,
never a particle. Footings canonical / alt, never pooled. Written 2026-11-20 before any script of this lane exists
and before any number of this lane.

A formation that works here is still a candidate's. Nothing here can say the data favour the framework.

## 0. Inputs and what was read

- NED4 (`../NED4_overdensity_reaudit/`): the key No^3 / rb (STEP) passed every native layout, with windows for
  log10 X_c of [-1.261, -1.121] / [-1.091, -0.951] in N2 (self-gravitating dust) and [-1.708, -1.358] /
  [-1.522, -1.172] in N1 (canonical / alt). NED3's and NED4's shell codes (copies of GCR1's and FLD1's loops).
- GCR1 (`../GCR1_gated_collapse_run/`): the self-gravitating collapse; its stage S1 reads a held clock by |A|/g ~ 1.
- PAY1 (`../PAY1_conversion_energy_ledger/`): held charge at rest feels the Newtonian field of everything plus the
  support A = g_h / (1 - g_h / a0), g_h = G M_held(<r) / r^2 (equation (E2) of action (A) with K P = g_h); its static
  balance is the law; held charge does not bind itself; its energy closed forms E_H(X), D_vir(X) in units of
  M_b v_f^2 = G M_b^2 / r_M; its finding that the inner held charge reaches g_h = a0 quickly and shells cross. PAY2:
  the Gauss field beyond the edge is forced.
- FLD1 (`fable52_push/FLD1_fold_reach/`): the law-dominated shells, their wall (reflection at
  max(1.2 sqrt(G m / a0), 0.3 kpc)) and the finding that a free-falling clock carries no law. COL1 (breaks down behind
  the fold). SLR1's walls W1-W3. CJ1's six rules (rule 4: the standing clock gives the law, the halo is the charge;
  rule 5: counted once).
- Numbers seen before freezing: those of NED2-NED4, PAY1 (D_vir(59.5) = +27.27 M_b v_f^2, X_0 = 2.37, X_ta 7.6-26),
  GCR1 (delivery Y_60 = 2.5-8.3 per baryon), FLD1 (about 1.06 per baryon turned around). Hand reasoning of mine
  before any script: the shell dynamics below has no dissipation, so a shell that switches to the held state keeps
  its infall energy and cannot come to rest unless something removes it. I expect the kinematic row to fail. That is
  why it is frozen first.

## 1. The dynamics (frozen)

Spherical shells, GCR1's units (kpc, km/s, Msun) and cosmology (`gcr1_lib.Cosmo`, the framework's CMB fit per
footing), GCR1's set-up: point baryon mass M_b switched on at the start (instant seed), Plummer softening 1 kpc,
shells from 180 (M_b / 1e11)^(1/3) to 8000 (M_b / 1e11)^(1/3) kpc comoving, Hubble flow at z_i. Each of GCR1's 2,000
shells is split in two that start together: a dust shell (the clock's charge, fraction f_d of the matter) and a gas
shell (diffuse baryons). The core sphere inside the innermost shell is kept as GCR1 has it.

- **Everyone feels** the Newtonian field of all mass inside its radius (point mass, core, every dust and gas shell,
  sorted, GCR1's softening rule) plus the homogeneous term (Lambda, radiation). Gas is collisionless and unshocked, as
  in NED3 / NED4.
- **A dust shell in the STIFF state** (gate open; mu_K at the BBN line; the CMB's cold dust) feels nothing else.
- **A dust shell in the SOFT state** (gate shut: the law's sector holds it) feels in addition PAY1's support
  A = g_h / (1 - g_h / a0), g_h = G M_soft(<r) / r^2, the Newtonian field of the soft charge alone (sorted). g_h is
  clipped at 0.999999 a0 as FLD1 does, and a soft shell is reflected (position and velocity) at FLD1's wall
  r_w = max(1.2 sqrt(G M_soft(<r) / a0), 0.3 kpc); there g_h = a0 / 1.44. No energy correction at the wall (FLD1's
  ECORR is not copied); the energy drift is reported.
- **The gate** (the key, evaluated every step from the run's own shells): a dust shell is SOFT iff
  log10(N_orb^3 / r_b) >= log10 X_c, STIFF otherwise. N_orb is that shell's orbits since its own first turnaround,
  Int sqrt(|g| / r) dt / (2 pi) with g its total acceleration (NED3 / NED4's definition). r_b is the local diffuse
  baryon (gas shell) density in units of rho_DE = 4 a0^2 / (G c^2): gas masses binned on 400 log radii from 0.01 kpc
  to 30 Mpc, smoothed with a Gaussian of width 0.1 in ln r, rho = (dM / d ln r) / (4 pi r^3). The point mass is not in
  r_b (as in NED3 / NED4). A shell before its turnaround has N_orb = 0 and is STIFF. The gate can open again.
- Step: GCR1's rule, eta 0.05, largest step 1 Myr, the acceleration including the support. The only fixed stop is the
  end (z = 0); snapshots are taken at the first step after each snapshot time (at most 1 Myr late), so taking them
  does not change the step sequence. Snapshots: z 2.8, 2.5, 2.29, 2.2, 1.0, 0.3, 0.

## 2. Runs

log M_b 10.0, 10.5, 11.0; start z 10 and 30; both footings. Thresholds log10 X_c:
- **graded:** the centre of NED4's N2 window: -1.191 canonical, -1.021 alt (the dynamics before the switch is N2's);
- **reported brackets:** the N2 window's edges (-1.261, -1.121 / -1.091, -0.951); the N1 window's centre and edges
  (-1.533, -1.708, -1.358 / -1.347, -1.522, -1.172);
- **wrong constants (check):** the N2 centre minus 1 dex and plus 1 dex;
- **key off** (X_c infinite, never soft) and **key on everywhere** (every dust shell soft from the start).
The graded configuration is the centre at start z 10. A word is ROBUST if every bracket (edges, N1 window, start
z 30) gives the same word, otherwise FRAGILE.

## 3. What is read at each snapshot

- **Standing region R_set:** the largest radius R >= 3 kpc such that at least 90 % of the dust mass inside R is SOFT.
  None if there is no such radius. Reported beside it: the outermost soft shell, and the soft fraction of the dust.
- **Held (kinematics):** the mass-weighted rms of v_r / v_c over the dust inside R_set, v_c = sqrt(G M_tot(<r) / r).
  A held clock has 0; virialised dust about 0.5 to 0.6. Also |A| / g, the support against the total field, mass-
  weighted over the soft dust (a held clock has 1, falling dust 0).
- **Amount:** Q(r) = M_dust(<r) / M_ph(<r) on 30 log radii from max(3 kpc, r_M) to R_set, with the law's layout
  computed from the baryons inside r (point mass plus gas): g_N = G M_bar(<r) / r^2, g = [g_N + sqrt(g_N^2 + 4 g_N a0)] / 2,
  M_ph(<r) = r^2 (g - g_N) / G. Also Y_60 = M_dust(< 60 r_M) / M_b (SLR1's W2: 59.5).
- **Flicker:** the fraction of the dust mass inside R_set whose shells changed state 3 or more times in the last Gyr
  before the snapshot.
- **Turnaround:** R_ta of the run (largest radius of a dust shell with v_r <= 0).
- **Placement (NED4's lines, borrowed, FLD1's R_fold as the unit):** z 0.3, log M_b 11.0: R_set / R_fold >= E4
  (1.004 / 1.050); z 2.2, 2.5, 2.8, log M_b 10.0: R_set / R_fold <= E1 (0.722 / 0.725); z 2.29, log M_b 10.0:
  R_set / R_fold >= 0.391 (RC100, proxy mass); every mass at z 0.3: R_set <= R_ta.

## 4. Outcome words (frozen; per footing and mass, from the graded configuration)

- **DOES NOT FORM** if at z 0.3 any of: no standing region; rms v_r / v_c > 0.2 (the clock is still falling or
  orbiting, not held); flicker > 10 %; R_set > R_ta.
- **FORMS** if none of those, |log10 Q(r)| <= 0.1 at every graded radius, and every placement line that applies to
  that mass is met.
- **FORMS PARTLY** if none of the DOES NOT FORM conditions, but the amount or a placement line misses. The amount
  shortfall is reported as Q at R_set and Y_60 against 59.5 (W2).
- **NOT EVALUABLE** if a check of section 6 that certifies the dynamics fails (C-OFF or C-STATIC), or a run does not
  reach z 0.3; what is missing is stated.
The time question does not arise (No^3 / rb has no time factor).

## 5. Energy ledger (PAY1's convention; reported, no line)

At z 0.3, units M_b v_f^2 = G M_b^2 / r_M, v_f^4 = G M_b a0:
- X_need = M_ph(< R_set) / M_b and PAY1's D_vir(X_need) (the cost of the held halo to R_set over the same profile as
  virialised matter), with PAY1's closed forms (copied, not imported);
- X_have = M_dust(< R_set) / M_b and D_vir(X_have);
- T_soft: the kinetic energy of the soft dust inside R_set, the energy a held state would have to shed;
- the run's own energy drift (kinetic plus potential plus the support's energy, PAY1's E_W form) over the last Gyr.
If no standing region exists, the same is reported at 60 r_M.

## 6. Checks (each reported; a failed check is reported as failed)

- **C-OFF (key off):** the run must match NED4's level-L0 N2 run of the same mass and footing (same step rule, no
  stops) in M_tot(< r) at z 0 between 30 and 1000 kpc within NED4's measured level noise: max 5.4 %, median 1 %; and
  R_ta within 1 %. A failure makes the label NOT EVALUABLE.
- **C-STATIC (the key on everywhere reproduces the law's static layout):** dust shells only, all soft, started AT REST
  in the law's layout around a point mass (log M_b 10.5; charge on 500 shells from 1 r_M to 30 r_M, M_dust(<r) =
  M_ph(<r)), no expansion and no Lambda: over 1 Gyr every shell stays within 1 % of its radius and the rms v_r / v_c
  stays below 0.01. Twin: the support with the wrong sign of its nonlinear term, A = g_h / (1 + g_h / a0) (PAY1's
  M1), must fail the same line. A failure of the main run makes the label NOT EVALUABLE.
- **C-WRONG:** the constants 1 dex outside must change the outcome (the word, or R_set by more than 10 %) for at
  least one mass on each footing.
- **C-CONV:** the graded configurations rerun at half the step (eta 0.025, largest step 0.5 Myr): the same word on
  every footing and mass; the differences in R_set, rms v_r / v_c and Q(R_set) are reported as noise.
- Parallel (8 processes) equals serial on one run.
- Reported (no line): the key-on-everywhere run in the cosmological set-up.

## 7. Out of scope, restated

Health; the forest and KiDS lines themselves (borrowed); non-spherical and merger histories; shocks in the gas; any
dissipation; W3 except as the wall above; every T row.

## 8. Compute

Up to 8 processes, one thread each; under 200 MB written; nothing downloaded; relative paths only. No Lean.

## 9. Expectation before numbers

C-OFF and C-STATIC pass (75 %). The kinematic row fails: DOES NOT FORM on every mass and footing (80 %), because no
term removes the infall energy (the rms v_r / v_c of soft dust stays at about 0.4 to 0.7). If a region does hold, its
amount is short of the law by the W2 factor (Q at R_set well below 1, Y_60 below 10).
