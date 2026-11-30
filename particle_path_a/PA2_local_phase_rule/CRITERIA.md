PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA2 criteria: a local thermodynamic phase rule for the dark medium (candidate R, reverse phase order)

Frozen before any PA2 script or graded number. Lane id PA2, folder `particle_path_a/PA2_local_phase_rule/`.
kappa = 1/2 and 5.41 FITTED. Footings canonical a0 = 9.3603e-11 and alt a0 = 1.1312e-10 m/s^2, graded separately,
never pooled. Light compute (at most 2 processes, one thread each, nice 10). A pass is not an adoption. Adopts
nothing. Inside Path A the 5.41 x baryon component is called the dark medium.

## 0. What was seen before this file (priors)

- Read: the owner decision of 2026-11-30 (`closure_2026_11_30/OWNER_DECISION_2026-11-30_PATH_A_PARTICLE_LIFT.md`);
  `particle_path_a/README.md`; PA1's RESULT.md and AMENDMENTS.md, its run_commands.txt, compile.txt,
  compile_MUTATE.txt and the head of PA1.lean / CRITERIA.md; QXA1's RESULT.md and the head of qxa1_audit.py with
  its .out lines 3-14 and 50-76 (the KA and the always-condensed K rows); Neon's reply to QXA1
  (`neon_round4_2026_11_30/inbox/NEON_ON_QXA1_2026-11-30.md`); QX28's FROZEN_CRITERIA.md, README.md, qx28.py,
  qx28.out and the head and G6a lines of qx28_growth.py with qx28_growth.out lines 1-12; the head of QX12 iter_3's
  qx12_i3.py (profile_core, rd_of) and QX8's loader / fit_one / pooled / line; `neon_push/01_THEORY.md` lines
  95-160 (rules 5 and 6, v*, R_3) and `neon_push/04_OTHER_OPEN_PROBLEMS.md` sections 3-4.
- Numbers already known from those files (not computed here): QX28's printed gates (G1 0.0591 @ 0.58 / 0.0621 @ 0.51;
  C2 -0.049; G3 -0.161 / -0.172; X-COP +0.120 / 0.139; groups [+0.129, +0.430]); QXA1's KA (to 4.5e-4) and its
  always-condensed rows at K_min (X-COP -0.207 / 0.290 and -0.264 / 0.320; groups [-0.188, +0.006] and
  [-0.235, -0.038]; G3 +0.203 / +0.181); QX28's TF radii (R_TF 57-173 kpc for M_b 1e9-2.69e11, R_TF/r_ta 0.15-0.26);
  G6a lambda_J(z 1089) 4.21e5 / 3.34e5 Mpc against 0.646; the implied BK mass m ~ 0.57 / 0.55 eV at M_c.
- No PA2 number (no critical mass, no phase layout, no gate under the local rule) has been computed or looked at.
- Prior (stated so a reader can discount it): I expect NO SINGLE MASS. Reasons on paper: groups (which pass only
  condensed) are hotter and more diffuse than the heavy ellipticals (which must be partly normal), so a phase-space
  rule rho/sigma^3 is likely to make groups normal before heavy ellipticals; and under the frozen reading A the
  medium has no condensate beyond the TF radius, so KiDS lenses at 100 kpc - 1 Mpc go normal at every m (P2b likely
  FAILS). I expect P3b to FAIL (the galaxies' condensed EOS is QX28's stiff one; QXA1's G6a) and P3a to pass the
  entropy direction with a choice of the primordial entropy.

## 1. The candidate (R in the reverse order, local rule)

- **Phases.** Exactly QX28's two phases, its machinery and its constants, reused read-only by importing `qx28.py`
  (QXA1's way: `importlib`, `sys.argv` set to qx28.py; its `__main__` block does not run; QX28's folder is not
  edited):
  - condensed at radius r: g = glaw(g_N,b(r)) + G M_X,TF(<min(r, r_ta))/r^2 (the law on baryons, which is v3s's
    static law in its spherical reduction, plus the Thomas-Fermi condensate of P = K rho^3 at K = K_min per footing,
    1.585e-6 canonical / 1.0e-6 alt, total mass R M_b,tot, R = 5.562, QX28's solve_tf);
  - normal at radius r: g = G (M_b(<r) + R M_b(<min(r, r_ta)))/r^2 (QX28's normal phase).
- **Local phase rule (replaces QX28's host mass threshold).** At each graded point the medium is condensed iff
  T_medium(r) < T_c(rho(r)). Ideal degenerate Bose gas:
  - k_B T_c = (2 pi hbar^2 / m) (n / zeta(3/2))^(2/3), n = rho/m, so T_c proportional to rho^(2/3) m^(-5/3).
  - T_medium = f_h m sigma(r)^2 / k_B (virial / shock heating to the host's local dispersion; f_h the heating
    efficiency, frozen at 1).
  - Equivalent form (certified in Lean): condensed iff m < m_*(r), with
    m_*(r)^4 = (2 pi)^(3/2) hbar^3 rho(r) / (zeta(3/2) f_h^(3/2) sigma(r)^3). Only the combination m f_h^(3/8)
    enters; f_h is named as a constant but is degenerate with m.
- **Frozen reading A (graded).** rho(r) = rho_TF(r), the density of QX28's TF condensate at r (zero beyond R_TF and
  beyond r_ta), i.e. the test asks whether the condensed state is self-consistent at r. sigma(r)^2 = (1/2) V_c^2(r),
  V_c^2 = g_cond(r) r with g_cond the condensed-phase acceleration above (the record's own dynamics for that state;
  isothermal sigma = V_c/sqrt 2). Where rho_TF = 0, m_* = 0 (normal at every m).
- **Reported readings, not graded:** B: rho(r) = R rho_b(r) (the medium that fell in tracing the baryons, rho_b from
  the host's own M_b(<r) profile by numerical differentiation); V: sigma = the host's virial sigma, sigma^2 =
  V_f^2/2 with V_f = (G M_b,tot a0)^(1/4), at every radius of that host. If B or V change a P1 word that is stated
  as POST HOC in AMENDMENTS.md and does not change the graded word.
- **Pointwise reading of a mixed host (frozen).** Each graded point is predicted with its own phase's QX28 formula
  above. M_X,TF is the full-host TF profile, so a condensed core inside a normal envelope uses the TF mass inside r
  and a normal point uses R M_b(<r). No self-consistent two-phase hydrostatic solution is built (a limit).
- **New constants:** the medium's particle mass m (the one free constant) and the heating efficiency f_h (frozen
  at 1; degenerate with m). Inherited, not new: K_min, R, glaw, a0 per footing.

## 2. Questions and gates

Data and grading functions are QX28's (QX12 iter_3 library hosts: EL, clusters (X-COP), GR (groups), LE (KiDS),
G5SYS; QX8 SPARC parts; McConnachie dSphs). Lines are QX28's frozen lines.

- **P1 (graded): does ONE m pass the three hot-side gates together?** Over the m axis (every interval between the
  sorted critical masses m_* of all graded points, which is exact because the layout is piecewise constant in m;
  a log grid 1e-4 to 1e4 eV is also reported):
  - G3 ellipticals: |D| <= 0.15, D = mean log10(M_obs/M_pred) at 2, 4, 8 Re over the 7 ellipticals.
  - G4 X-COP: |mean| <= 0.05 and rms <= 0.10 dex over all X-COP points.
  - G5 groups: QX5's band [mean at f_st 1, mean at f_st 0] meets 0 within 0.05 (lo <= 0.05 and hi >= -0.05).
  - Word per footing: PASSES if some m interval passes G3, G4 and G5 at once; the window [m_lo, m_hi) is reported.
    FAILS (name the gate(s) that never pass together) otherwise.
- **P2 (graded): does that layout keep the galaxies on the law?** At every m in the P1 window (if empty: at the m
  interval that minimises the number of failed P1 gates, then the largest |violation|, reported as diagnostics; the
  P2 word is then NOT EVALUABLE for "that layout", and P2 is still reported on the whole m axis):
  - P2a SPARC: every SPARC point condensed (m < min m_* over the 175 galaxies' graded radii), and QX8's
    exact-field grade (QX28 g1 logic, per-point phase) rms <= 0.110 with median U in [0.50, 0.80].
  - P2b KiDS + dSphs: C2 |shift| <= 0.05 (QX28's calib, per-point phase at each lens radius) and G7 median shift
    <= 0.05.
  - Word per footing per sub-part: PASSES / FAILS (the line).
- **P3 (graded): entropy consistency of the reverse order.**
  - P3a shock reachability: the normal phase of a hot host is reachable by shock heating. Line: (i) the degeneracy
    n lambda^3 = exp(5/2 - s/k_B) falls as the specific entropy s rises (shock heating lowers it; Lean), and (ii)
    the phase-space density Q = rho/sigma^3, which fixes n lambda^3 at fixed m, is invariant under adiabatic
    expansion (rho ~ a^-3, sigma ~ a^-1; Lean). Then an early condensed medium (Q_prim > Q_m) stays condensed at the
    cosmic mean and becomes normal where heating lowers Q below Q_m. The layout's condensed points need
    Q_host <= Q_prim (coarse-grained phase-space density cannot rise for a dissipationless medium): the needed
    Q_prim (= max Q over the condensed points of the window layout, and the cosmic sigma it implies at z = 0, 10,
    100, 1089) is reported. Word: PASSES if (i) and (ii) hold and a Q_prim exists; the primordial entropy is then
    named as a choice in the word ("PASSES, with the choice Q_prim").
  - P3b dust-like early: the early condensed medium stays dust-like at z = 10, 100 and 1089: comoving Jeans
    length 2 pi (1 + z)/k_J <= 0.42/h Mpc (h = 0.65, QX28 G6a's corner: omega_d 0.1196, H0 65). Graded with the
    condensed EOS the galaxies need (P = K_min rho^3 at the cosmic mean, c_s^2 = 3 K rho_bar^2: QX28's G6a). The
    thermal part of an ideal condensed gas (the largest sigma allowed at Q = Q_m, its isothermal Jeans length) is
    reported. Word: PASSES / FAILS (the line) / NEEDS A CHOICE (a different cosmic EOS, named).
- **P4 (reported, not graded): does the layout look like rule 6 and rule 5?** For the window layout (or the P1
  diagnostic layout): the phase boundary radius r_b per host and r_b/r_ta, set beside rule 6's R_3 (the record's
  example R_3 = 99 kpc at log M_b 10.825, scaled as r_ta for other hosts: a stated scaling, not the record's
  construction); each host's V_f set beside v*(0) = 668.5 / 807.9 km/s (is "fully normal" the same as "faster than
  v*"?); and whether the normal phase holds R = 5.562 x the baryons inside r (QX28's R) beside rule 5's 5.41.
- **Lane word per footing:** ONE MASS FITS ALL THREE (P1 PASSES) / NO SINGLE MASS (P1 FAILS) / NOT EVALUABLE (a
  known answer fails). The lane word is reported with P2 and P3 beside it, never alone.

## 3. Known answers (must pass before any gate is read; if one fails the lane is NOT EVALUABLE at that point)

- KA1 (QX28's frozen threshold): with the local rule replaced by QX28's host rule (condensed iff M_b,tot <= M_c =
  2.689e11), the per-point machinery reproduces QXA1's G3 -0.1614 / -0.1721, X-COP +0.1204 / 0.1393, groups
  [+0.1292, +0.4303], C2 -0.0490 / -0.0486 to 5e-4 on each footing, and QX28's G1 rms 0.0591 @ 0.58 /
  0.0621 @ 0.51 (rms to 1e-4, U to 0.005).
- KA2 (m -> 0 / T_c -> infinity, all points condensed): reproduces QX28's M1 numbers from `qx28_MUTATE.json` to 1e-3
  (groups pass: [-0.188, +0.006] / [-0.235, -0.038]; X-COP -0.207 / 0.290 and -0.264 / 0.320; G3 +0.203 / +0.181).
- KA3 (code path): a subclass of QX28's own `Phase` whose host() carries the per-point phase, run through QX28's own
  `grade()`, agrees with the per-point aggregation to 1e-9 on G3, X-COP and groups at three m values (the lower
  edge, middle and upper edge of the P1 window, or three logarithmically spaced m if none).
- KA4 (the T_c formula): the ideal-gas T_c for liquid helium-4 (rho = 145 kg/m^3, m = 6.6465e-27 kg) is 3.13 K
  (to 0.01 K); and n lambda^3 = zeta(3/2) at T = T_c to 1e-12.
- KA5 (m -> infinity, all points normal): reproduces QX28's M2 numbers from `qx28_MUTATE.json` to 1e-3 (C2, G3, G1
  rms).
- KA6 (G6a): QX28's printed lambda_J at z = 10, 100, 1089 (4.31 / 1.1e3 / 4.21e5 canonical, 3.42 / 874 / 3.34e5
  alt) reproduced to 1 % from K_min and the corner.

## 4. Wrong twins (each must bite)

- MT1: T_c proportional to rho^(-2/3) (the sign of the density power flipped). Bites if it fails KA4 (helium) and
  its phase layout differs from the primary's on at least one graded point at the window m (or the diagnostic m).
- MT2: T_medium proportional to a^-1 under expansion (instead of a^-2) breaks the adiabatic invariance of Q; bites
  if Q changes by a factor > 1.01 between z = 1089 and 0 (numerically) and the Lean twin fails.
- MT3: no heating (sigma -> 0 in T_medium, i.e. a cold medium everywhere): every point condensed, which is KA2's
  layout; bites if P1 then fails (QXA1: X-COP fails always condensed).
- Lean MUTATE: every theorem of PA2.lean in a false variant; must exit 1 with an error inside each.

## 5. Lean certificate (algebra only)

PA2.lean, compiled as PA1 was (`cd fable_independent_2026/lean_2026 && lake env lean ../../particle_path_a/...`):
the T_c scaling in cube form (T_c^3 proportional to rho^2 m^-5); the equivalence of T < T_c with m^4 sigma^3 <
C rho (for positive reals); monotonicity of the condensed set in m, rho and sigma; the invariance of rho/sigma^3
under rho ~ a^-3, sigma ~ a^-1; exp(5/2 - s) strictly decreasing in s; the existence of a window m iff the largest
"must be normal" critical mass is below the smallest "must be condensed" one. PA2_MUTATE.lean: a false variant of
each, exit 1.

## 6. Reporting rules

RESULT.md: first line names each new constant; then words per part per footing, numbers, known answers, twins,
"Said plainly", limits, next gates, files. POST HOC kept apart in AMENDMENTS.md. No LCDM-processed number as raw
data (an NFW fit is not data). Never say the data favour anything. Commit with explicit paths; no push.

kappa = 1/2 and 5.41 FITTED. Adopts nothing.
