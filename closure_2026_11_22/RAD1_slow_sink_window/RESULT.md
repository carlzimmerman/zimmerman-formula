# RAD1 RESULT: a slow sink field, does a window open? (2026-11-22)

Scratch theory lane, untracked (commit freeze until Gaia DR4); nothing committed or pushed; nothing downloaded; no
existing file edited (every script is new or a modified copy here). Criteria `FROZEN_CRITERIA.md`, sha256
ad4a54f01a1eea93e687700d0672e91cc2c03ebc853510b962b933f5a647e7fa, frozen 2026-11-22T20:32:42Z (UTC), after
INVENTORY.md and before any script or number. Five amendments (`AMENDMENTS.md`): A1 (wording, before numbers), A2
(set-up fix after a failed known answer, before any radiation number), A3 and A4 POST HOC (the as-frozen window is a
clip artifact), A5 POST HOC (one extra, ungraded reading). Cold dark energy is a gravitating field component, never a particle; psi is a classical field, never
a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled; every word below is the same on
both footings.

## 1. Words

| item | word (canonical = alt) |
|---|---|
| **Lane** | **NO WINDOW** (under A3/A4). As frozen, coupling (i) read WINDOW OPENS 47.5-15,027 km/s, but that reading is **ARTIFACT-DOMINATED** (section 4) |
| ALREADY CLOSED? | no (INVENTORY.md section E): STP1 closed only c_psi = c |
| Part 0(a) reversibility / uniqueness | **CERTIFIED** (RAD1.lean exit 0; twin fails) |
| Part 0(b) energetics, graded reading G (no tail, ACT2's skin) | **DOWNHILL**: a sink is needed, no source (KE_iso / E_W = 1.71-1.86 / 1.69-1.83) |
| 0(b) with the held field's tail (PAY2) | UPHILL (0.83-0.89 / 0.83-0.88) |
| 0(b) truncated hot sphere | DOWNHILL (1.16-1.26 / 1.14-1.24) |
| radiated power, compact source | P = 2 G beta^2 Sdot^2 / (c^4 c_psi): **n = 1**; equals STP1's at c_psi = c (sympy, residual 0) |
| (i) C-C, as frozen | WINDOW OPENS [47.5, 15,027] km/s, best margin 1e6: ARTIFACT-DOMINATED |
| **(i) C-C under A3/A4** (clip-free arm) | **NO WINDOW**: best margin 5.0e-3 to 2.7e-2 / 5.6e-3 to 3.1e-2 of the 2 Gyr line, at the escape edge |
| **(ii) C-T** (psi on the clock's internal energy; graded) | **NO WINDOW**: best margin 4.4e-6 to 3.0e-5 (converged in N_z) |
| (ii') full spatial trace (reported) | NO WINDOW: 4.8e-3 to 5.2e-2 |
| (i) on SHK1's switched fluid (reported) | NO WINDOW: 2.3e-5 to 1.1e-3 |
| health | PASS: no negative mode up to beta_H = 4.6 beta_loc; positive kinetic and gradient terms; real c_psi |
| constraints that bite | the **cosmic a0-drift line** (fast end) and **escape** (slow end); the rolling-DE identification (C7) kills the sink outright |
| constraints that do not bite | Cherenkov by ordinary matter, Solar System, GW170817, CMB/BBN, energy budget |
| clusters | coupling (ii), the one that touches hot charge, radiates MORE above v ~ c_psi (x3.5-4.0 at Mach 4): the wrong way for rule 5. Moot without a window |
| MUTATE | MT1 bites under A3 (not as frozen: artifact); MT2 BITES; MT3 BITES; MT4 BITES; MT5 invariant; Lean twin fails |
| extra, ungraded (A5) | only with four relaxations stacked (10 Gyr line, cosmic line relaxed 250x in beta^2, near-edge source s <= 0.95-0.99, first-2-Gyr rate extrapolated) does every cell meet a line, at c_psi ~ 190-300 km/s |

Said plainly:
- **Static is forever, and energy does not leak by itself.** In any deterministic, Lipschitz dynamics a state that is
  exactly static at one moment is static at every moment. So arriving charge never lands on the held law in finite
  time. With a conserved energy it does not even approach it. Only an outlet that carries energy away, or coarse
  graining (which leaves dispersion, so it is not the law), gets there.
- **Hot arrival pays the switch.** Counting the arrival's heat, the held law at the same layout is LOWER in energy by
  about 0.35 v_f^2 per unit held charge (v_f^2/4 in the deep limit). No source is needed; a sink for about 40 % of the
  arrival heat is. ACT2's W_sw equals the law's field energy (0.92-1.02 of it) only because it assumed arrival at rest.
- **A slow psi radiates more, but not enough, and not where its waves can leave.** The compact power grows as
  c/c_psi (n = 1), and the cosmic a0-drift bound on beta loosens as c/c_psi. Below c_psi ~ v the retarded form factor
  takes over. The efficiency then keeps rising toward very slow c_psi (our reading: the phase-mixed oscillation
  pattern moves at about R/t, and slow waves resonate with it). But waves that slow need R_k/c_psi >> 2 Gyr to leave the galaxy. Where they can leave, the held
  oscillation loses at most 0.5-3.1 % of its energy in 2 Gyr.
- **The as-frozen "window" was the clip.** The innermost shells fall onto the small central held charge on radial
  orbits, where s = Q/r^2 runs far past the solvability edge and u(s) is cut at -1e6. Those spikes carried the
  radiated energy. Capping s at 0.99, 0.95 or 0.85 drops the margin by about seven orders, to 3e-3 to 4e-2.
- **Hot charge cannot radiate its heat.** A static source does not radiate. The settled hot halo is static, so
  coupling (ii) only damps motion during formation, and removes 4e-6 to 3e-5 of the heat per 2 Gyr where the waves
  can leave.

## 2. Part 0

**0(a) Theorem (finite-dimensional, Lean `RAD1.lean`, exit 0; `RAD1_MUTATE.lean` fails as it must).**
Assumptions:
- (A1) the state obeys x' = V(x), V autonomous and Lipschitz, so solutions are unique forward and backward;
- (A2) the held law is an exact static state x* (V(x*) = 0; T2);
- (A3) a conserved energy E, continuous at x* (ACT2 B1/E1 between switch events).

Certified:
- L1 equilibrium_forever: if x(t1) = x* at one time, then x(t) = x* at every time (Mathlib ODE_solution_unique_univ).
- L2 never_arrives: a state that is not static at one time never becomes static, forward or backward.
- L3 no_asymptotic_approach: if E(x(0)) != E(x*), x(t) does not tend to x*.
- L4 cusp_arrival: the Lipschitz assumption is sharp; x' = -2 sqrt(x) has the solution (1 - t)^2, which reaches its
  equilibrium 0 at t = 1.
- L5 (deep energetics algebra) and L6 (P(c_psi = c) = STP1's; P scales as c/c_psi).

What the theorem leaves (stated, not certified):
- An outlet. In a field theory, energy can leave every bounded region as radiation, so L3 does not bind the near zone.
  That is the route Part 1 tests.
- Coarse-grained convergence. Phase mixing makes the coarse-grained state look static while the fine-grained one keeps
  moving. The result carries dispersion, so it is a hot state, not the held law (T2 needs v = 0); this is what SHK1 and
  STP1 found.
- A non-autonomous or non-Lipschitz event. The count switch Theta(n - k) is one, and ACT2 showed it does work. So it is
  not a conservative escape.
- Time reversibility adds Liouville's theorem (a Hamiltonian flow has no attractor at all); not certified here.

**0(b) Energetics (`rad1_part0.out`).**
- At the same layout gravity is the same, so E_held - E_hot = E_W - KE_hot. The dropped terms are 1e-12 (dust,
  mu_out) and <= 2.5e-3 v_f^2 per unit charge (held, mu_in at its 1 per Mpc ceiling).
- Deep isothermal limit (sympy, residuals 0): E_W per unit held charge = v_f^2/2; the isotropic dispersion-supported
  sphere of the same profile has sigma^2 = v_f^2/2 and KE = 3 v_f^2/4 per unit charge. Difference -v_f^2/4. The tail
  beyond R_k carries as much again as the interior.
- Plummer law, 8 cells: E_W per charge 0.45-0.47 v_f^2; KE_iso per charge 0.80-0.84 v_f^2 (the core raises it).

| reading | canonical | alt | word |
|---|---|---|---|
| G: KE_iso / E_W, no tail | 1.71-1.86 | 1.69-1.83 | DOWNHILL |
| R1: with the held tail | 0.83-0.89 | 0.83-0.88 | UPHILL |
| R2: truncated sphere | 1.16-1.26 | 1.14-1.24 | DOWNHILL |
| ACT2 W_sw (L2) / E_W | 0.96-1.02 | 0.92-1.02 | (ACT2 assumed arrival at rest) |

Reconciled: SHK1's measured total heat / E_W (1.28-2.69 without the tail, 0.63-1.29 with it) brackets both G and R1.
So the switch's work is paid in total by the arrival's heat; what is missing is a sink for the remaining 0.33-0.38
v_f^2 per unit charge (deep limit v_f^2/4), and, per SHK1, a way to pay each element.

## 3. Part 1: the derivation (`rad1_derive.out`, every identity residual 0)

- Field equation (c^4/8 pi G)(lap psi - psi_tt/c_psi^2) = beta sigma. Energy e = (c^4/16 pi G)(psi_t^2/c_psi^2 +
  |grad psi|^2) >= 0, flux S = -(c^4/8 pi G) psi_t grad psi, d_t e + div S = -beta sigma psi_t on shell.
- Compact monopole: P = 2 G beta^2 Sdot^2/(c^4 c_psi), so n = 1. At c_psi = c it is STP1's 2 G beta^2 Sdot^2/c^5.
- No quasi-static expansion: the far field is the source volume integral averaged over t +- r'/c_psi, i.e. j0(w r'/c_psi)
  in frequency, and E_rad = (2 G beta^2/(c^4 c_psi)) Int dw/2pi |w S^(w, w/c_psi)|^2. Checked numerically (KA-R, a
  Gaussian breathing source: 1e-3, 7e-3, 3e-3 at w a/c_psi = 0.1, 1, 2: PASS).
- The static equation has no c_psi (the law's distortion is c_psi-free). The homogeneous mode carries 1/c_psi^2 inertia,
  so the cosmic a0 drift scales as (c_psi/c)^2 and beta_cos = 253 / 250 x (c/c_psi). A background roll at fixed 1 + w
  scales as c_psi/c.
- Cherenkov: a compact source of scalar charge q moving at v > c_psi feels F = -G beta^2 c_psi^2 k_m^2 q^2/(c^4 v^2).
- Sources of psi: only the held sector through W (i), or the clock's pressure (ii). d(source)/d rho_b = 0.

## 4. Part 1: the window

Bounds per cell (`rad1_static.out`):
- local 0.054 dex line: beta_loc = 2.3e6-8.6e6 (it allows delta a0/a0 up to 0.40 at the centre, where g >> a0);
- strict 1e-3 line: 1.2e5-4.3e5; KA-S reproduces STP1's point-mass kernel exactly;
- cosmic: 253 / 250 x c/c_psi; it binds above c_psi ~ 9 km/s (9.4) and ~ 30 km/s (10.45);
- health H: no negative mode up to beta_H = 4.6 beta_loc in every cell. STP1's local T3 pairing (s = 0.95 with
  k = 1/(11 R_k), not a fitting mode) would fail above 5e3-1.8e4 (reported only).

Margins are 2 Gyr / t_cool; the line is 1. Escape needs c_psi >= R_k / 2 Gyr = 16-46 km/s for (i) and R_hot / 2 Gyr =
65-170 km/s for (ii).

| source, reading | best margin where waves escape, canonical | alt | word |
|---|---|---|---|
| (i) S-PL f_osc0 0.3, as frozen | up to 1.2e6 | up to 1.9e6 | WINDOW OPENS 47.5-15,027 km/s (artifact) |
| (i) same, s capped at 0.99 / 0.95 / 0.85 (A3) | <= 3.1e-2 / 1.9e-2 / 1.8e-2 | <= 2.5e-2 / 1.9e-2 / 1.8e-2 | NO WINDOW |
| (i) f_osc0 0.1, capped at 0.99 / 0.85 (A3) | <= 3.1e-2 / 2.6e-2 | <= 4.1e-2 / 2.9e-2 | NO WINDOW |
| **(i) S-PL f_osc0 1e-4, clip-free (A3/A4, graded)** | **5.0e-3 to 2.7e-2** | **5.6e-3 to 3.1e-2** | **NO WINDOW** |
| (i) same, strict 1e-3 line | 2.6e-4 to 3.9e-4 | 3.1e-4 to 4.7e-4 | NO WINDOW |
| (i) same, lenient (cosmic line also 0.054 dex) | 0.11-0.14 | 0.13-0.17 | NO WINDOW |
| (i) f_osc0 0.1 / 0.3 capped at 0.99, lenient | 0.44-0.76 / 0.33-0.61 | 0.62-0.97 / 0.39-0.63 | NO WINDOW (closest: 0.97) |
| (i) on SHK1's switched fluid (MAIN) | 3.9e-5, 1.1e-3 | 2.3e-5, 5.7e-4 | NO WINDOW |
| **(ii) S-FL BASE, 3p (graded)** | **4.4e-6, 3.0e-5** | **4.5e-6, 3.0e-5** | **NO WINDOW** |
| (ii) MAIN | 1.1e-5, 5.8e-5 | 1.2e-5, 7.0e-5 | NO WINDOW |
| (ii') rho v^2 + 3p, BASE / MAIN | 4.8e-3 to 5.2e-2 | 5.1e-3 to 5.2e-2 | NO WINDOW |

- **Why the as-frozen reading is an artifact** (A3, `rad1_window_A3.out`). The clip-free linear arms give margins
  10^7 times smaller. With the frozen cap, the oscillating state's own mean source exceeds the static law's by
  180-1900 times, so its own static distortion would already break the 0.054 dex line. As frozen, MT1 did not bite
  either (1.4e-4 to 5.1e-3 at c_psi = c, against STP1's smooth 2e-15 to 4e-13 per Hubble time); under A3 it gives
  1.9e-12 to 7.4e-11 and bites. STP1's A4 found the same clip in its TERM arm.
- **Shape of the curve.** Margin rises as c_psi falls: the cosmic line relaxes as c/c_psi, and below c_psi ~ 10 km/s
  the phase-mixed pattern (speed ~ R/t) resonates with the slow waves. The best margins anywhere on the grid,
  escape ignored, are 0.01-0.53 at 0.3 km/s: still below 1, and those waves would need 10^2 Gyr to leave R_k.
- **Coupling (ii) is structurally weak.** A static source does not radiate (the retarded solution of a time-
  independent source is static; zero flux). The hot halo settles hydrostatically, so (ii) radiates only while the
  halo forms. The settled heat that SHK1 found re-supplied stays.
- **How far from a window (A5, extra, ungraded).** Stack four relaxations: a 10 Gyr line (escape from R_k within
  10 Gyr), the cosmic line relaxed to the 0.054 dex level (a0 may drift by 25 % since z = 3; beta^2 x 250), the
  nonlinear amplitudes with the near-edge source kept (s <= 0.95-0.99), and the first 2 Gyr's rate carried to 10 Gyr.
  Then every cell meets the line at c_psi ~ 190-300 km/s (1.7-4.8 times the line at cap 0.99). Drop any one and it
  fails: the clean linear source reaches 0.53-0.83 of the 10 Gyr line even with the lenient bound; cap 0.85 passes no
  mass in full; the graded bounds give 0.07-0.26. The band sits on rule 5's v_vir (266 / 288 km/s), a coincidence
  this lane does not test. It uses the whole 0.054 dex budget (delta a0/a0 up to 0.4 at the centre), and it acts on
  held charge, which rule-5 clusters do not have. It is a candidate for a frozen test, not a result.
- Resolution: 160 against 320 bins within a factor 2 at every graded point; (ii) at N_z = 200 / 400 / 800 gives
  3.3e-5 / 3.0e-5 / 3.0e-5 at the escape edge (`rad1_fluid_res.out`).

## 5. Constraints (`rad1_window.out`, `rad1_report.out`)

| item | status |
|---|---|
| C1 Cherenkov by ordinary matter | **no bite**: no direct source (d source/d rho_b = 0). Indirectly, a star inside a held region carries a scalar charge S_* = M sqrt(G M a0) = 2.2e35 J (the held field saturates within r_M ~ 7,000-8,000 AU); its Cherenkov drag time is >= 1.6e11 Gyr at c_psi < 230 km/s |
| C2 Solar System | **no bite**: no force on baryons; the Sun's own charge shifts a0 by 1.8e-10 at 1 AU; the Galaxy's static distortion is inside the local line by construction |
| C3 GW170817 | **no bite**: psi enters no tensor kinetic term; the tensor speed is untouched. psi's own speed c_psi < c needs the khronon frame, which the theory has |
| C4 CMB/BBN | **no bite**: psi is sourced only after held or hot regions form; at beta_max the background exchange is Omega <= 9.6e-12 / 9.8e-12 (STP1's T5, unchanged because beta_cos^2 (c_psi/c)^2 is fixed) |
| C5 energy budget | **no bite**: Omega_psi <= 5.5e-8 / 6.1e-8; slow psi waves have w = c_psi^2/(3 c^2) ~ 3e-7 at 300 km/s, so they behave like cold matter at that tiny density |
| C6 escape / trapping | **binds at the slow end**: gravity refracts psi waves only at O(Phi/c^2) ~ 1e-6 (a field, not a bound particle), so they are not trapped; but they need R_k/c_psi to leave, and absorption by neighbours is bounded by the (tiny) emission efficiency |
| cosmic a0 drift | **binds at the fast end**: margin falls as c_psi^-3 above the crossing |
| C7 psi = DEX1's rolling DE | **kills the sink**: the roll alone moves a0 by e^{beta Delta psi}, so beta <= 0.128 c/c_psi; best (i) margin then 7e-9 to 1e-8 |

## 6. Clusters (reported, not graded)

- Rule 5 needs cluster charge to stay hot above v_vir = 265.8 / 288.1 km/s.
- The coupling that touches hot charge is (ii). Its efficiency per unit time RISES in the supersonic regime: at Mach
  number M = v/c_psi = 4 it is 3.5-4.0 times its value at M = 1, and 6.4-7.2 times at M = 10 (converged in N_z). The
  hot halo's shock and phase-mixed structure radiate like moving sharp features. So at any c_psi below v_vir,
  clusters would cool relatively faster than galaxies, not slower. That is the wrong way for rule 5.
- The held coupling (i) falls in the supersonic regime (M = 4 gives 0.44-0.53 of M = 1), but held charge is not what
  rule 5 keeps hot.
- No regime change at v ~ c_psi leaves fast systems hot here. This is a problem for any window that relied on (ii);
  it is moot because (ii) has no window (margins 4e-6 to 3e-5).

## 7. MUTATE

- MT1 (c_psi = c): the sympy reduction is exact. Window machinery at c_psi = c: as frozen 1.4e-4 to 5.1e-3 (DOES NOT
  BITE: the clip); under A3 1.9e-12 to 7.4e-11 (BITES: STP1's no window reproduced).
- MT2 ghost psi: kinetic coefficient -c^4/(16 pi G c_psi^2), energy unbounded below, the radiated flux reverses
  (P = -2 G beta^2 Sdot^2/(c^4 c_psi)): health FAILS. BITES.
- MT3 c_psi^2 -> -c_psi^2: omega = +- i c_psi k, growth unbounded in k (ill-posed): health FAILS. BITES.
- MT4 no retardation (j0 = 1): the quasi-static extrapolation overstates the best margin by 1.4e5 to 8.0e5 in the graded
  cells. BITES: the retarded form factor carries the answer below c_psi ~ v.
- MT5 beta -> -beta: every number identical (power and distortion are even in beta).
- Lean twin `RAD1_MUTATE.lean` (L1 for the cusp field without Lipschitz): fails, as it must.

## 8. Derived, estimated, assumed

- **Derived** (sympy / Lean): the field equations, n = 1, the retarded energy formula, the scalings of the cosmic drift
  and roll with c_psi, 0(a), the deep-limit energetics.
- **Computed with a model**: the margins come from prescribed sources (no back-reaction), which is valid where the
  radiated fraction is << 1, as it is in every graded cell. The sources are a 1D spherical shell model of an
  oscillating held law (S-PL) and SHK1's 1D fluid (S-FL), with their limits: spherical symmetry, radial orbits,
  Newtonian order, Plummer baryons.
- **Assumed**: psi has no background roll (an exact Lambda or a separate light field); the 2 Gyr line; the 0.054 dex
  and 1e-3 lines; eps2 for (ii)'s cosmic line (300 km/s corner); escape radius R_k (i) and R_hot (ii).
- kappa = 1/2 FITTED; not theory closed.

## 9. Limits and caveats

- Spherical 1D models only. The clip artifact is a feature of radial orbits through a central charge; a 3D halo with
  angular momentum would not have it, but the 3D source was not computed.
- The window uses the most lenient local line the brief allowed (0.054 dex, which admits delta a0/a0 up to 0.4 at the
  centre). The strict 1e-3 line lowers every margin by about 20^2.
- The covariant form of a slow psi (a preferred-frame kinetic term) is stated, not derived beyond Newtonian order.
- Compute (CPU only, nice 19, < 0.5 GB per process): Lean ~70 s; sympy < 1 s; part0 3 s; static 19 s; S-PL 78 s
  (as frozen) + 127 s (A2) + 154 s (A3); S-FL 41 s + 20 s; window 411 s; window A3 1,536 s; fluid_res 53 s; report
  < 5 s; scratchpad diagnostics ~1 min. About 45 minutes of wall time in all, on a shared, heavily loaded machine.
  Binned histories (1.0 GB) were kept in the session scratchpad, not here; the scripts regenerate them.

Files: INVENTORY.md, FROZEN_CRITERIA.md, FROZEN_SHA256.txt, AMENDMENTS.md, RAD1.lean, RAD1_MUTATE.lean, compile.txt,
compile_MUTATE.txt, rad1_derive.py/.out/.json (+ _MUTATE), rad1_part0.py/.out/.json, rad1_static.py/.out/.json,
rad1_pl.py/.out/.json (A2), rad1_pl_asfrozen.py/.out/.json, rad1_pl_A3.py/.out/.json, rad1_fluid.py (SHK1 copy +
recorder), run_fluid.sh, run_fluid_res.sh, fluid_runs/, fluid_runs_res/, rad1_window.py/.out/.json,
rad1_window_A3.py/.out/.json, rad1_fluid_res.py/.out/.json, rad1_report.py/.out/.json, run_*.txt, run_commands.txt.

Adopts nothing. Nothing committed. kappa = 1/2 FITTED; not theory closed. This lane says nothing about whether the
data favour the framework over LCDM.
