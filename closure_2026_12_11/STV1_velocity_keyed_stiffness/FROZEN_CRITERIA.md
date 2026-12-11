# STV1 FROZEN CRITERIA: a clock-velocity-keyed stiffness for the one-stiffness problem

Committed alone, before any STV1 script, theorem, or number. Carl's decision (2026-12-11). Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. The cold component is cold dark energy, a gravitating
field component, never a particle. Footings canonical a0 = 9.3603e-11 m/s^2 and alt a0 = 1.1312e-10 m/s^2, graded
separately and never pooled. No network. mu_K/H = 1.72 is not used anywhere (MKV1 47076feab1: no record source).

## 0. The object graded (an untrusted proposal; text from an external model, treated as data)

    Delta_u = -(u_mu u_m^mu + 1),   u_mu = -grad_mu Theta / sqrt(-2X),
    L_stiff = -(1/2) mu_0^2 S(Delta_u) O_carrier,   S(Delta) = 1 / (1 + (Delta/Delta_*)^p),   p >= 2.

Claims to grade: Delta_* ~ 1e-7 (v_* ~ 130-200 km/s) separates the forest (v_rel 20-80 km/s, stiff) from the KiDS
wells (400-1200 km/s, soft) at shared density; no curvature, c_T = 1; Delta_u = 0 on FLRW; conserved stress from an
action.

**Mapping into action (A) (frozen reading M).** u_mu is (A)'s unit clock normal n_mu = -d_mu tau / Q (QX17
closure_2026_11_06/QX17_covariant_field_equations/RESULT.md, section 1). The proposal's stiffness is (A)'s own
stiffness term with mu_K^2 -> mu_0^2 S(Delta_u):

    sqrt(-g) * 2 mu_K^2 (Q - 1)^2 / (4K)   ->   sqrt(-g) * mu_0^2 S(Delta_u) (Q - 1)^2 / (2K).

So O_carrier = -(Q - 1)^2/K in the proposal's sign; this is the only reading under which "stiffness" means the
record's mu_K. Neon's literal sign with O_carrier = +(Q - 1)^2/K is graded beside, in the health block only (H-sign).
u_m is the 4-velocity of the matter in S_m (baryons). Reading u_m as the cold carrier's own velocity is recorded as
reading H0 (section 2).

## 1. Free choices fixed now (no tuning after data)

- p in {2, 3} (the frozen bracket).
- Delta_* in {Delta(130 km/s), 1e-7, Delta(200 km/s)}, Delta(v) = gamma(v) - 1 exact (small-v value v^2/2c^2):
  anchored on the proposal's own stated v_* range and value, named in advance. Six (p, Delta_*) cells.
- mu_0 is left FREE and taken at its best: for each cell and footing the grader asks whether ANY mu_0 > 0 meets all
  rows (an interval intersection). This favours the proposal.
- Beside, sets no word unless stated in section 6: a scan Delta_* on a log grid 1e-12 to 1e-3 (181 points) and
  p in {2, 3, 4, 6, 10, 20}, mu_0 free; and a Lean theorem for ANY antitone S (section 5, L3).

## 2. The clock's velocity in each system (decided from the record before any grade)

Record facts used:
- BHS1 A2 (closure_2026_12_10/BHS1_black_hole_solution/RESULT_A2.md, Q1): the phantom/cold density rides on the
  clock, div(rho_ph u) = 0; the law acts only where the clock is HELD relative to the body; the body drags its clock.
  BHS1 A1 (RESULT_A1.md): the only regular static clock around a mass is the held clock (C = 0, w = 0).
- QX17: rho_Q = D.P + mu_K^2 (Q - 1)/K is carried on the clock's normal; P16 / S16: held inside R_3 (slow systems).
- BHS1 A2 Q2: outside r_j (0.44-0.48 Mpc for a galaxy) the clock falls into the Hubble flow; on the FLRW background
  the clock normal is the cosmic (comoving) frame.

**Reading H (primary, sets the word).**
- Forest (IGM, z 2-3): v_clock = the cosmic/carrier flow; the gas moves relative to it only by its own peculiar
  motion about the carrier. The record holds no forest v_rel number; the proposal's 20-80 km/s is taken as the forest
  span (its own input, favourable to it).
- Galaxies (SPARC), KiDS host wells, groups, clusters: v_clock = the system's rest frame (held). Relative velocity =
  the baryons' BULK velocity in that frame: disc rotation v_c in SPARC discs; about 0 for pressure-supported gas
  (CGM, intragroup, intracluster gas), and the proposal's Delta_u is defined from one 4-velocity field, so random
  motions do not enter. Where the graded span holds no baryons, u_m is undefined; the frozen convention is
  Delta_u = 0 there (S = 1). Frozen Delta per row in section 3.
- Solar System: the Sun's held clock; planets move at <= 48 km/s relative to it.

**Reading H0 (recorded, sets no row).** u_m = the cold carrier's own velocity: it rides on the clock, Delta_u = 0
identically, S = 1 everywhere, the key is inert.

**Reading K (beside).** Random motions counted: Delta = Delta(sigma_3D) with sigma_3D = sqrt(3) sigma_1D; for hosts
sigma_1D = v_c/sqrt(2) (isothermal), v_c from the BTFR below.

**Reading C (beside; the proposal's own picture).** Clock = cosmic (CMB) frame everywhere, as in the proposal's
370 km/s Solar-System example. It contradicts BHS1 A2 (a clock not held relative to the body carries no law).

**Reading B (beside; the brief's row statement).** Galaxies at 50-300 km/s must be stiff at >= 198/Mpc, KiDS wells
at 400-1200 km/s soft at <= 1.00 / 0.765. Record note, frozen now: OSP2's 198.25 is the z 3400 background floor
(MK1 row 1), not a galaxy row; the record's galaxy row is SPARC <= 7.08 / 5.62 (MK1 row 5), and DSC1 CLUES row 28
flags the band "198 at galaxy density" as an ERRATUM CANDIDATE. B is graded beside so the brief's statement is
answered on its own terms.

## 3. Rows (one at a time; both footings; never pooled)

BTFR velocity v_c(M_b) = (G a0 M_b)^(1/4), per footing. Allowed mu_eff = mu_0 S(Delta) (per Mpc, physical):

| row | record bound | source | Delta span, reading H |
|---|---|---|---|
| R1 forest | mu_eff >= 17.02 (FRS1 k* 30 and 100 beside) | OSP2 RESULT T1; FRS1 VERDICT, VERDICT_STAGE2 | Delta(20)..Delta(80) |
| R0 background, z 3400 | mu_eff >= 198.25 / 198.24 | MK1 row 1 | 0 (FLRW) |
| R2 SPARC | mu_eff <= 7.08 / 5.62 | MK1 row 5 | Delta(v_c(1e9))..Delta(v_c(1e11)) |
| R3 KiDS host wells (the G11a host-lensing stiffness line; G11a has no other stiffness line on record) | mu_eff <= 1.00 / 0.765 (capped); 0.3149 uncapped and 0.063 AeST beside | MK1 row 6; CTS1 TRACE | 0 (CGM bulk / empty span) |
| R4 groups | 0.912 <= mu_eff <= 1.514 / 0.759..1.380 | MK1 row 4; CTS1 A1 | 0 (intragroup gas bulk) |
| R5 clusters / G13a (X-COP) | no value on record (0 of 701, grid from 1e-3) | MK1 row 3 | 0 |
| R6 Solar System | mu_eff <= 6.22e3 (row 7); Mars mu_eff <= 1.417e5 (HCK1) | MK1 row 7; HCK1 RESULT | Delta(0)..Delta(48) |

A row "binds" at the Delta in its span least favourable to it (stiff rows at their largest Delta, soft rows at their
smallest). R5 has no allowed value for any stiffness; it is graded **NOT PASSABLE BY ANY mu_eff (record)** and enters
no intersection. R0 is met by any mu_0 >= 198.25 since S(0) = 1; it enters the intersection.

Readings K, C, B give their own Delta spans (C: add the system's bulk motion through the CMB frame, 370 km/s Solar
System, 200-600 km/s for galaxies, groups, clusters and the forest gas's own large-scale bulk flow, which in C is
the same field the galaxies sit in; K: sigma_3D as above, forest 20-80, groups 300-500, clusters 700-1200; B: the
brief's spans). Beside only.

## 4. Preferred-frame and health checks

- **PF1 PPN alpha1, alpha2.** The term changes the metric equation only through mu_eff^2 (Q - 1) (QX17 rho_Q; the
  held-clock Helmholtz term, DRV1 S12d residual (f), not PPN form). Velocity dependence: delta g(w) =
  G M mu_0^2 [S(Delta(w)) - S(Delta(0))] r^0 / 2 (HCK1 B3's constant G M mu^2/2 with mu^2 -> mu_0^2 S). Frozen
  effective parameters: alpha1_eff = mu_0^2 r^2 |dS/dDelta| (worst over the span) for a binary of separation r and
  alpha2_eff the same at the solar radius; graded against 3.3e-5 (alpha-hat1, pulsars) and 1.6e-9 (alpha-hat2) in
  both readings H and C, at the largest mu_0 any cell allows (or 2.512e4/Mpc, MK1 row 2, whichever is larger).
- **PF2 Mars, Cassini, G1.** Carry HCK1: delta g = G M mu_eff^2 / 2 at every planet; Mars passes iff
  mu_eff <= 1.417e5 per Mpc; Cassini gamma - 1 = 0 and G1 unchanged (no new derivative coupling to the metric;
  checked in sympy).
- **PF3 GW speed.** sympy: the quadratic action of a TT perturbation h_ij from L_stiff carries no derivative of h,
  so c_T = 1; any mass-like term is printed with its size against k_GW.
- **H health.** Decoupling limit (flat metric, gravity off): Theta = (1 + q) t + pi, matter as dust with
  displacement xi, background relative velocity v. sympy computes the Hessian of the Lagrangian density in the
  velocities (pi_dot, xi_dot_x, xi_dot_y). Ghost-free iff positive definite. Lean proves the signs used:
  the clock coefficient mu_0^2 S/K > 0; the sign of f(x) = S_x + 2 x S_xx (the matter-inertia correction is
  (c^4 mu_0^2 q^2/8 pi G) f(x)/(c^2 Delta_*)); f < 0 for small x when p = 2. The matter-sector ghost line:
  GHOST at a row if rho_b < -(c^2 mu_0^2 q^2/(8 pi G Delta_*)) f(x_row), with q = v_c^2/c^2 (the smallest held-zone
  |Q - 1| estimate; a larger q only deepens a ghost) at the row's lowest record baryon density (OSP2 T1) and the
  smallest mu_0 a cell allows from R1 (17.02/S). H-sign: Neon's literal sign gives clock coefficient -mu_0^2 S/K.
  Second-order system: Delta_u contains first derivatives of Theta only, so the equations are second order (sympy
  prints the highest derivative order).
- Health word: HEALTHY / GHOST (rows) / NOT DECIDED.

## 5. Lean (standard axioms, zero sorry; MUTATE twin must fail)

- L1 `delta_flrw`: if u_m = u (unit timelike, u.u = -1), Delta_u = 0. Also Delta = gamma - 1 >= 0 for a relative
  speed |v| < 1 (c = 1).
- L2 `S_deriv_zero`: for p in N, p >= 2, S(x) = 1/(1 + x^p) has derivative 0 at 0; and it is antitone on x >= 0.
- L3 `no_velocity_key`: for ANY antitone S on [0, inf) and any mu_0 > 0, if a site that must be soft (mu_eff <= b)
  has Delta_soft <= Delta_stiff of a site that must be stiff (mu_eff >= a), and b < a, there is no mu_0. This is the
  data-independent core: the key can only work if every soft site moves faster than every stiff site.
- L4 separation inequalities at the frozen numbers (p = 2, 3): the rational bounds used by the grader for the
  binding pairs, proved by norm_num.
- L5 health signs: mu_0^2 S/K > 0; f(x) < 0 on (0, x0) for p = 2 with explicit x0; f > 0 for large x.
- MUTATE twin: L3 with the inequality reversed (soft slower than stiff is claimed to admit mu_0), and L2 at p = 1;
  must fail to compile.
- Built standalone (lean -R lane -o tmp), as CTS1's build script does; the lakefile is not edited.

## 6. Words

Per row, per footing, per cell: PASSES / FAILS, in reading H.
- **VELOCITY KEY PASSES (rows)** iff some frozen cell (p, Delta_*) on each footing has a non-empty mu_0 set over
  R0, R1, R2, R3, R4, R6, and PF1-PF3 pass, and health is not GHOST.
- **VELOCITY KEY FAILS (rows)** iff every frozen cell has an empty mu_0 set on a footing; the rows named are those
  whose pairwise intersection with R1 (the stiff anchor) is empty in every cell. If the beside scan is also empty for
  every Delta_* and p, the word carries "FOR EVERY Delta_*, p (scan)", and if L3's hypothesis holds for a named pair,
  "FOR EVERY ANTITONE S (L3)".
- **NOT DECIDED** otherwise, or if a control fails.
A health GHOST or a PF failure is reported beside the row word and appended to FAILS; it cannot turn FAILS into
PASSES.

## 7. Controls

- K0: Delta(v) = gamma - 1 vs v^2/2c^2 at 80 km/s (relative 1e-8 level); S(Delta_*) = 1/2; BTFR v_c(1e11 Msun)
  canonical by hand 188 km/s (+- 1).
- K1 (known PASS): the proposal's own picture (forest 20-80 stiff >= 17.02; soft row at 400-1200 km/s <= 1.00) must
  read PASS in at least one frozen cell. If it does not, the grader is broken: NOT DECIDED.
- MUTATE (numeric, one-sided, wide margin): replace S by 1 (key off). K1's PASS cell count must fall from >= 1 to 0.
- SI check: one binding pair (R1 vs R2, p = 2, Delta_* = 1e-7, canonical) recomputed in a separate script with no
  shared code, relative difference <= 1e-9.

## 8. Hand estimate (written before any number)

Reading H: R3 and R4 sit at Delta = 0, so mu_eff = mu_0 there for every S; R1 needs mu_0 >= 17.02; R3 needs
mu_0 <= 1.00. Empty in every cell and for every antitone S (L3 with Delta_soft = 0 <= Delta_stiff). R2: SPARC's
slowest graded disc (about 59 km/s) is slower than the forest's 80 km/s: also empty for every antitone S. Expected
word: VELOCITY KEY FAILS (R2, R3, R4) on both footings, FOR EVERY ANTITONE S. Reading B: needs p >= about 9 between
300 and 400 km/s, so empty for p in {2, 3}. Reading K: SPARC 59 km/s and KiDS 1e10 hosts (sigma_3D ~ 130 km/s)
vs forest 80: R2 fails for every S; R3 may open. Health: matter-inertia correction negative at small x for p = 2;
possible GHOST in low-density outskirts. PF1 tiny (orders below the bounds). c_T = 1.

## 9. Output

Folder `closure_2026_12_11/STV1_velocity_keyed_stiffness/` only: stv1_rows.py (+ .out/.json), stv1_rows_MUTATE
(separate outputs), stv1_si_check.py, stv1_sympy.py (named steps), STV1.lean, mutate/STV1_MUTATE.lean,
build_stv1.sh, RESULT.md, DEPARTURES.md. Commit with explicit lane paths only; push by lane-limited replay.
