PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA22 (CCB1) frozen criteria: can clusters hold more dark medium than JLS1's frozen budget? G13a and G11a graded jointly

Frozen and committed alone, before any code or any graded number of this lane. Never edited after; departures go in
`DEPARTURES.md`, each dated and labelled PRE- or POST-RESULT. Carl's decision (2026-12-10): open this lane.
**Information only: adopts nothing, changes no gate word.** kappa = 1/2 and 5.41 FITTED. Footings (canonical
a0 = 9.3603e-11, alt 1.1312e-10 m/s^2) never pooled. Not blind: VG13, JLS1, G11R1, PA2, PA3 and PA14 numbers are known.

Inside this folder the 5.41 x baryon component is the **dark medium** (Path A naming, decision 2026-11-30). Outside
Path A the record's name, cold dark energy, and its rules are unchanged. No number here is the framework's.

**D0 (pre-result, stated here).** The brief named `closure_2026_12_10/CCB1_cluster_cold_budget/` and lane id CCB1. The
standing Path A decision (2026-11-30) puts every Path A file under `particle_path_a/` with a PA id and a banner. The lane
therefore lives in `particle_path_a/PA22_CCB1_cluster_cold_budget/` as **PA22 (CCB1)**, and its commit subjects start
"PATH A (quarantined):". Ids checked free on 2026-12-10: `git log --all --oneline | grep -w CCB1` and `| grep -w PA22`
are empty; `ls -d */CCB1_*` and `ls particle_path_a/` list no CCB1 or PA22.

## 0. Question and starting numbers (VG13, read)

Can the two-phase dynamics of the dark medium put more medium in the cluster outskirts than JLS1's frozen budget
(S1's cold density = 5.41 x the stored S1 baryons, cut at 3 Mpc, plus the cosmic mean 5.41 rho_b(z))? Enough for
G13a? With G11a graded at the same physics (the anti-correlation trap).

VG13: G13a's (e2) shell (0.1, 0.3, 1.0) r_ta needs A about 0.39 canonical / 0.34 alt at |Z| = 2 (own_mis
+2.009 / +1.962 at 0.390 / 0.350); the frozen budget gives A_max 0.175; 0.320 with the uncut `baryons_record`
profile, 0.375 with the stored profile's r^-3 tail. G-OUT-M3 at A = 0: +4.408134 / +4.073681. The outer band needs
+27.3 % / about +25 % on pred to reach the line (the medium is 5.41 / 6.41 of the template, so about +32 % / +30 % on
the medium's own outer shear).

## 1. Equations (written before any number)

**E0, the medium.** Pressureless (w = 0) in its normal phase, collisionless, cosmic mean
rho_med(z) = X_c rho_b(z), X_c = 5.41 (FITTED, record). rho_b(z) = Omega_b rho_c0 (1 + z)^3 with the record's
rule-6 turnaround constants (VG13 / X2: H0 67.4, Omega_b 0.0493, Omega_c = 5.364 Omega_b).

**E1, mass conservation in the Lagrangian sphere.** With adiabatic initial conditions (medium and baryons share one
initial perturbation; no relative bias), the medium inside the current turnaround sphere is
M_med(< r_ta) = X_c M_b(< r_ta). The record's recipe fixes r_ta by M_b = DTA rho_b(z) (4 pi / 3) r_ta^3 with
DTA = 9 pi^2 / 16 = 5.55, the exact mean interior overdensity of any shell turning around now (EdS, Newtonian, no
shell crossing at the turning shell). **Consequence (stated before any number): the medium can exceed the cosmic ratio
inside r_ta only by radial redistribution, never in total.** Raising the total needs a relative bias b (a new constant,
which also changes the CMB through isocurvature); not run here, named only.

**E2, self-similar secondary infall** (Fillmore & Goldreich 1984; Bertschinger 1985). Initial excess mass
delta M / M ~ M^-eps. Then M_ta(t) ~ t^(2/(3 eps)) and r_ta(t) ~ t^p with p = 2/3 + 2/(9 eps). For a shell in units of
its own turnaround (s = r / r_*, tau = t / t_*):

    d^2 s / d tau^2 = -(pi^2 / 8) tau^(2/(3 eps)) m(s / tau^p) / s^2,   s(1) = 1, s'(1) = 0,

    m(lambda) = M(< lambda r_ta) / M_ta = int_0^{ln tau_max} (2/(3 eps)) tau^(-2/(3 eps)) Theta(lambda - s(tau)/tau^p) d ln tau
                + tau_max^(-2/(3 eps)),

iterated to self-consistency; below the last resolved radius lambda_a, m ~ lambda^(3/(1+3 eps)) for eps >= 2/3 and
m ~ lambda for eps < 2/3 (FG84 inner slopes). **Primary eps = 1** (the point-mass seed, Bertschinger's reference, PA14's
frozen choice), read from PA14's cache `cache/ss_main.json` (read-only, sha256 printed). Other eps from my own
generalised solver, checked at eps = 1 against that cache.

Outside turnaround (lambda > 1, single stream, not yet turned around): a shell of mass mu = M / M_ta >= 1 turns around at
t_* = t mu^(3 eps / 2) at radius r_* = r_ta mu^(eps + 1/3), so

    (theta - sin theta) / pi = mu^(-3 eps / 2),   lambda = mu^(eps + 1/3) (1 - cos theta) / 2,   m(lambda) = mu.

Check: m -> lambda^3 / DTA as lambda -> infinity (the cosmic mean).

**E3, gravity on the medium.** Newtonian outside the third caustic (rule 6: the law holds unscaled inside R_3 only);
the record's r_ta recipe is this Newtonian turnaround. In clusters the medium's dispersion is about 10^3 km/s, so it is
in the normal (uncondensed) phase outside any core (PA2's local rule puts clusters in the normal phase; X-COP passes
at no m). EdS throughout, as the record's DTA; Lambda at the clusters' z is a stated limit.

**E4, the cluster model and its shear.** The lensing sees the excess over the cosmic mean:

    Delta M_med(< r) = X_c M_b [ m(r / r_ta) - (r / r_ta)^3 / DTA ],

M_b and r_ta per cluster from the record's recipe (VG13's `record_baryons`: uncut GC2 profile, fixed point, cluster z).
The cluster model is the stored S1 baryons (unchanged) plus Delta M_med; it **replaces** the record's cold
5.41 x M_S1 (cold tracing the cut gas). Per cluster i:

    delta_i = DS_own[Delta M_med] - DS_own[5.41 M_S1],

DS_own = my own signed projection with the record's miscentring offset d_i, read exactly at RC (VG13's own_mis
convention). Profiles are tabulated as uniform shells (exact analytic Sigma per shell, summed on a log grid; the
miscentring average is taken on that grid). Mean subtraction carried to lambda_max = 30 (check at 60).
rel = sum(W delta) / sum(W S1_record) over the band (S1_record = the record's floored S1, VG13's denominator);
Z = (meas - pred (1 + rel)) / s, ZN4 cell `f* 0.034, gas +0.005`. Deciding key **G-OUT-M3**.

**E5, condensation.** A condensed (superfluid) phase adds pressure. Where it forms (inside r_c, set by a phase-space
threshold and the medium's mass: a new constant, FITTED), it can only rearrange mass inside r_c with M(< r_c) fixed.
Theorem (Gauss + projection): for R - d > r_c the miscentred DS at R is unchanged. **Condensation cannot raise the
budget, and moves no outer-band shear when r_c < R_min - d.** Checked numerically with uniform cores at
lambda_c in {0.01, 0.02, 0.05, 0.1, 0.2} (mass conserved inside lambda_c).

**E6, the budget.** B_tot = [M_med(< r_ta) - M_med(< 0.3 r_ta)] / (X_c M_b) = 1 - m(0.3) (medium in VG13's deficit
shell, mean included, the form of JLS1's rule) and B_ex = B_tot - (1 - 0.3^3) / DTA (excess over the mean). Compared with
0.175 (frozen), 0.320 / 0.375 (VG13's continuations) and the needed 0.39 / 0.34.

**E7, the same physics on galaxies (G11a).** Each lens node keeps the record's rule-6 layout parameters (RGK1:
X, x_ta, x_set, C_in, mode). Rule 6 holds: inside x_set the cold is the law, min(M_ph, X). Outside x_set the dark medium
follows E2 / E4 with the node's own share X at its own x_ta:

    cold_PA(x) = min(M_ph(x), X)                                   x <= x_set (modes 1, 2)
               = C_in + X [E(x / x_ta) - E(x_set / x_ta)]          x >  x_set (modes 1, 2)
               = X E(x / x_ta)                                      mode 0 (no settled radius)
    E(lambda) = m(lambda) - lambda^3 / DTA.

This replaces RGK1's NFW reference shape between x_set and x_ta and adds the infall excess beyond x_ta. Patched into
G11R1's harness exactly where G11R1 patches its shells (`NS["M3_formB"]`), neighbours included.

## 2. Graders

- **G13a (deciding):** G-OUT-M3, own route (E4), both footings separately. Information: the per-bin relative change on
  M3 (all 8 bins), outer / mid / inner band rels; G-OUT-M1, M2, Mall and G-IN-Mall exact (the M-split sample is the
  stored per-cluster set); G-MID-T3 and the other T / b keys as PROXY (the Mall band response applied to the cell;
  the T sample is not rebuilt), labelled PROXY.
- **G11a (deciding):** G11R1's corrected chain W1 (ISO1's recount), CENTRAL, a1, c_F 0.013, layout C0, KRR1 grade on B21
  data and covariance: row passes iff KRR1's `pass_`. Information: W0 (the frozen host-free row) and the per-group logA.
- **G14 / CMB:** no new cosmological ingredient in E0-E4 (w = 0, adiabatic, mass-conserving, nonlinear only). Word SAME
  BY CONSTRUCTION unless a run needs a bias, an early condensed phase or a changed EOS; any such need is named, not run.
- **G10a / SPARC:** (i) rule-6 reading (E7, law inside x_set): untouched by construction, but it needs a phase rule that
  condenses the medium in galaxies and not in clusters; PA3 found no rule in its family that sorts them (READ).
  (ii) full-infall reading (the cluster physics carried into galaxies, a collisionless cusp): READ PA14 (medium-formed
  halos fail G* on SPARC half A, both footings). Not re-run.

## 3. Words (per footing; the lane word needs both)

- **CLOSES G13a AND G11a (joint):** |Z_out(G-OUT-M3)| <= 2 and the G11a row passes.
- **CLOSES G13a ONLY:** |Z_out| <= 2, G11a row fails; reported with the G11a chi2 and group shifts against the
  unchanged corrected chain (199.1 / 195.8).
- **BUDGET RAISED BUT INSUFFICIENT:** B_tot > 0.175 (the dynamics put more medium in the deficit shell than the frozen
  rule) but |Z_out| > 2.
- **NO:** B_tot <= 0.175 (the dynamics do not put more medium there).

Qualifiers: **FRAGILE** if the deciding margin is < 0.1 in Z, or if the word holds at eps = 1 but at fewer than half of
the eps family (section 4). Any new constant (r_c, a threshold, a rate, b, an amplitude multiplier) is FITTED and is
never used to set a word.

## 4. Look-elsewhere (free shapes)

- **eps family** {1/6, 1/4, 1/3, 1/2, 2/3, 1}: Z_out, B_tot and G11a chi2 per eps; the fraction that closes G13a.
- **Random-profile null** (N = 500, seed 20261210): monotone two-slope medium profiles inside r_ta with the full
  budget m(1) = 1 (rho ~ lambda^-g1 inside lambda_b, lambda^-g2 outside; g1 ~ U[1.0, 2.4], g2 ~ U[1.8, 3.5],
  lambda_b ~ logU[0.05, 0.7]) and the eps = 1 tail beyond r_ta. Fraction with |Z_out| <= 2 on both footings
  (G13a only). If the primary closes and this fraction is >= 0.5, the closure is the budget's, not the shape's.

## 5. Controls

- **K0:** (a) my code at no change: G-OUT-M3 +4.408134 / +4.073681 (1e-6); (b) VG13's (e2) shells (0.1, 0.3, 1.0) r_ta
  through my projection route at A 0.390 / 0.350: +2.008716 / +1.962479 within 2e-3; (c) the G11a harness at no change
  reproduces G11R1's W1 CENTRAL chi2 (g11r1.json) to 1e-6 relative, and my patch with G11R1's planted shell
  a = (0, 0, 0.5, 0, 1, 0) matches G11R1's own patch to 1e-9 relative.
- **K1, planted profile recovered:** (i) uniform shell 1-3 Mpc through my route vs VG13's analytic `shell_ds_exact` at
  d = 0 and vs VG13's `shell_ds_own` at d = 0.3 Mpc: 1e-4 relative to max |truth|; (ii) a planted medium (the eps = 1/2
  profile at amplitude 0.7) written into synthetic M3 outer-band data; the linear fit recovers 0.7 to 1e-6;
  (iii) the self-similar profile: my eps = 1 solve vs PA14's cache within 2 % in m on [0.01, 1]; first caustic
  0.364 +- 0.010; m(lambda) DTA / lambda^3 within 1 % of 1 at lambda = 30; m continuous at lambda = 1 (1e-9);
  (iv) mean-subtraction convergence: Z_out at lambda_max 30 vs 60 within 0.01.
- **MUTATE:** (M1) medium := 5.41 x S1 baryons (traces the gas): Z must return +4.408134 / +4.073681 (1e-9);
  (M2) PA14's MUTATE solve (r_ta ~ t^1, `cache/ss_main_MUTATE.json`) in place of the frozen solve: K1(iii) must fail and
  the run is marked NOT READY (exit 1, own outputs); (M3) sign of the medium change flipped: Z_out must rise above
  +4.41 / +4.07.
- **Lean:** the tally, the words and the budget comparisons as rationals, `decide`; a mutant file with one flag
  flipped must fail (exit 1).

## 6. Machine

One thread; peak RSS < 4 GB (checked in-script); disk watchdog pauses below 15 GB free, resumes above 20 GB; no swap
condition; no network; no home paths, user names or emails in any file; nothing outside this folder written.

## 7. By-hand guess (before any number)

- B_tot = 1 - m(0.3) about 0.41 (Bertschinger: m about 0.675 at the first caustic 0.364, slope 3/4 inside); B_ex about
  0.24. **The budget is raised** above 0.175 and just above 0.39 / 0.34, by redistribution alone (E1).
- G13a: at the outer bins (R about 1.7 and 2.5 Mpc, lambda about 0.28 and 0.42 for r_ta about 6 Mpc) the medium holds
  about 30 % / 8 % more 3-D mass than 5.41 x S1, with a steeper slope (more DS per Sigma), but it also extends past
  3 Mpc, which lowers DS. Guess Z_out about +2.6 +- 0.8 canonical, +2.3 alt: **BUDGET RAISED BUT INSUFFICIENT**, with
  CLOSES G13a ONLY on alt possible.
- Mid and inner bands rise strongly (the r^-9/4 cusp roughly doubles the medium at 0.5-1 Mpc): G-MID-T3 (proxy) drops
  toward 0 or overshoots; G-IN-Mall moves negative.
- G11a: the infall excess beyond x_ta adds a little mass at 1-3 Mpc around lenses: chi2 199 -> about 180-195, FAILS.
- G14 SAME by construction. G10a: rule-6 reading untouched but needs a sorting phase rule (none on record); the
  full-infall reading fails as PA14.
- eps family: smaller eps gives rho ~ r^-2 inside and less concentration; Z_out rises with falling eps.

## 8. Files

`FROZEN_CRITERIA.md` (alone first) -> `pa22.py` -> `pa22.json` / `pa22.out` (MUTATE -> `pa22_MUTATE.*`);
`DEPARTURES.md`; `RESULT.md`; `PA22.lean`, `PA22_MUTATE.lean`, `*_lean.out`. Every file carries the banner. No raw data,
no home paths, no names.
