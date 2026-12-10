# LSM1 RESULT — what physical process could set the screen length L*?

Lane LSM1, 2026-12-10. Criteria in `FROZEN_CRITERIA.md`, committed alone first (origin f43239a0ad). Departures D1-D7
in `DEPARTURES.md`. Carl's decision (2026-12-10). Information only: adopts nothing and changes no gate word.
kappa = 1/2, 5.41 and L* stay POSTULATE-FITTED. Footings are never pooled (canonical a0 9.3603e-11, alt
1.1312e-10 m/s^2). Cold dark energy is a gravitating field component.

## Word: **NO MECHANISM / NO MECHANISM** (canonical / alt)

In plain words:
- No candidate fixes L* without either breaking a gate form B passes or bringing in a new fitted number.
- Action (A) predicts how the screen's size scales with the environment: r_s = L* f(x), where x is the local field.
  It does not predict L* itself.
- L* enters the action the way a coherence length enters a Ginzburg-Landau theory: as the coefficient of a
  gradient-squared (stiffness) term.
- The nonlinearity of that term is negligible wherever a gate body lives, so the term creates no mass scale of its own.
- Fixing L* needs physics below the action, a microscopic model of the clock medium, and the record has none.

## Candidates (`lsm1_derive.py` -> `lsm1_derive.out` / `.json`; `lsm1_grade.py` -> `lsm1_grade.out` / `.json`)

| id | candidate | forced value / law | graded (MUT1's record code, both footings) | word |
|---|---|---|---|---|
| M1 | khronon mass, L* = 1/mu_K | record bounds: BBN mu_K >= 8.89e6 /Mpc gives L* <= 0.112 pc; galaxies (KiDS <= 1.00 / 0.77, SPARC <= 7.08 / 5.62 /Mpc) give L* >= 141-180 kpc. The window needs mu_K in [3.7e3, 4.6e4] /Mpc, excluded on both sides (and the two sides already conflict: SLR1 wall W1). A tie mu_K L* = c_mu would need c_mu >= 194 / 204 and <= 2.7e-4 / 2.1e-4 at once | M1a (0.112 pc) and M1b (0.439 pc): **9 / 6 / 2 / 0**, G6 FAILS (Pal 4 max S = 1). M1c (5.05 kpc) and M1d (142 / 180 kpc): stopped at stage (i), law deviation 0.97-1.00 (the screen swallows the law) | **FORCED-BREAKS** (G6, or the law itself); the tie is a new postulate besides |
| M2 | the action's own self-consistent screen | gamma_L Pi = (L*^2 a0 / 2c^2)(p' + 2p/r) (sympy). At the cap (strong field) it is L*^2 a0/(c^2 r), which is O(1) only inside r_nl = L*^2 a0/c^2 = 0.0041 / 0.0050 AU (0.9 / 1.1 R_sun). r_nl does not depend on the mass. Values: 1.1e-2 at Mercury, 8e-10 at r = L*. The screen is the linear gradient term. Derived law r_s(M, g_ext) at L* = 25 pc, along / across the host field: Sun 5.3 / 11.2 pc; wide binary 6.2 / 12.4; Pal 4 11.7 / 20.4 (high host) and 103 / 149 (low host), canonical | one universal L* is form B: 10 / 5 / 2 / 0 (record native solves C6, CQ2, D10; K0 here) | **NOT A SCALE**: environment law derived, L* not forced |
| M3 | medium-set length, L_J = c_s sqrt(pi/(G rho)) | c_s is not forced. Dust gives c_s = 0, so no screen (G1 fails, as AQUAL). The record has only upper bounds (forest <= 6-13 km/s; H6 <= 270-330 km/s). L* = 25 pc needs c_s = 268 m/s against the local baryons, or 0.17 m/s against the cold component's cosmic mean. Calibrated at the Sun (c_s becomes the new fitted number): Pal 4's halo environment gives a 3.9 kpc screen | M3env: **9 / 5 / 1 / 2**: G12 and G16 go PASS / NOT DECIDED -> NOT GRADED (length 3,948 pc > LMAX). M3cold (one cosmic density for every body) = form B 10 / 5 / 2 / 0 with c_s fitted | **TRADES A CONSTANT** (c_s) and **FORCED-BREAKS** (G12, G16) |
| M4 | cosmological running (a0, c, H0, rho_DE) | c^2/a0 = 3.11e10 / 2.58e10 pc; c/H0 = 4.45e9 pc; c/sqrt(G rho_DE) = 1.56e10 pc. 25 pc needs a pure number of 8.0e-10 to 5.6e-9. Only high powers reach it (Z^-12 = 7.1e-10, 2^-30 = 9.3e-10). If it held, L*(z) would scale as 1/a0(z) | not graded (no forced member) | **NUMEROLOGY** |
| M5a | KMS1's motion screen (tau = 1/H0 or c/a0) | needs the charge to relax; SKY1 M1 shows action (A) has no dissipation channel. KSD1: it makes the MW dSphs Newtonian, 1.2 dex low | record (KMS1: ties on the 17 gates) | **NOT IN THE ACTION** (and breaks dSphs) |
| M5b | the clock's accretion radius R_A = 2 G M / w^2, w = 230 km/s | Sun 0.0335 AU; Pal 4 0.0049 pc; SPARC masses up to 16 kpc | stage (i), law deviation 0.49 / 0.52. Beside: G1 6.1 / 6.6 x Park, planets 6.7e4 / 8.1e4 x their lines, Pal 4 max S 1, G2 bins chi2 3.5 / 6.0 x line | **FORCED-BREAKS** (G1, G3, G6, law) |
| M5c | PA4's superfluid breakdown radius (Path A, quarantined) | low by 2.0e4 / 1.7e4, and the opposite sense (law inside) | record | **FORCED-BREAKS** |
| M5d | rule 6's R_3 (MW: 99.5 kpc) | about 370 x the window top, and the law holds inside R_3 (the opposite role) | — | **NOT A SCREEN LENGTH** |

Controls:
- K0 (form B, step at 25 pc) = FRZ1's 10 / 5 / 2 / 0 on both footings.
- K0b (AQUAL, no screen) stops at stage (iv), G14 FAILS, as on record.
- K1: SKY1's lambda_par / L* = 0.2121 / 0.2454.
- K2: 1/mu_K = 5050.5 pc and 0.1125 pc.
- All PASS.

## Carl's zinger: what screens two stars 20,000 AU apart but not a dwarf at the same acceleration?

- **In form B as it stands, the answer is size against the action's cloud.** At L* = 25 pc the cloud is about 6 pc
  along the field and 12 pc across around a wide binary, and the pair is 0.1 pc wide: screened. A MW dSph's r_1/2 is
  220-1,070 pc against a cloud of 32-43 pc along and 46-62 pc across: law on.
- **At fixed acceleration, size and density are the same statement** (Lean `rhobar_antitone`). The enclosed mean
  density is 3g/(4 pi G r). At g = a0 the binary encloses 1,600 / 1,900 Msun/pc^3 and a 300 pc dwarf 0.53 / 0.65. The
  screen edge, r = 25 pc, sits at 6.4 / 7.7 Msun/pc^3.
- **Why the cloud is about 25 pc is the part nothing fixes.** An environment mechanism cannot be the reason the binary
  differs from the dwarf. The wide binaries and the Sun share one environment, so any environment-set L* gives them
  the same screen.
- **A medium-set length (M3) has the wrong sign for the zinger** (Lean `jeans_antitone`). It gives low-density systems
  the longer screen. On their own densities, Crater II would be screened at r_1/2 (L_J / r_1/2 = 1.09), and Carina and
  Draco half-way (0.47, 0.44). Pal 4's halo environment would get a 3.9 kpc screen.

## New diagnostic (not a gate): the dwarfs bound L* from above through the action's own cloud

- With the local total field x = sqrt(x0^2 + x_self^2) at r_1/2 (host model in D1), a satellite stays unscreened at
  r_1/2 only if L* < r_1/2 sqrt(2x).
- The tightest satellite is Carina: **L* < 106 / 101 pc** across the host field, or 153 / 146 pc along it (Draco next:
  110 / 105).
- This would move HFX1's window top from 270.5 pc down by 0.41 dex, if the dSphs were made a gate. They are not one
  today: KSD1 says they are 1.2 dex above Newton.
- Form B's fitted 25 pc sits inside the narrowed window [21.8, ~105] pc. It does not change the answer: L* is still
  not forced.

## G2 beside (RAW2 raw, never graded here)

- Every member that screens wide binaries (form B, M1a, M1b, M3) predicts gamma = 1. RAW2 reads 1.0683 +- 0.0339 /
  1.0757 +- 0.0333, so z = 2.0 / 2.3. G2 stays FAILS on MUT1's grader for all of them, as for form B.
- The one member that leaves binaries unscreened (M5b) fails the bins chi2 at 3.5 / 6.0 x the line.

## MUTATE and Lean

- MUTATE (a), a planted "forced" mu_K = 4e4 /Mpc: M1 reads FORCED-PASSES, with c_mu needed in [0.87, 10.8], and the
  member grades 10 / 5 / 2 / 0. So the test can see a mechanism.
- MUTATE (b), the Jeans exponent flipped: the dwarf side flips ("smaller screen for lower density"), Pal 4's screen
  drops to 0.16 pc, and G6 FAILS (9 / 6 / 2 / 0). So the test can see the sign.
- Lean (`fable_independent_2026/lean_2026/LSM1.lean`, 9 theorems):
  - `lake env lean` exit 0 (9.7 s, 5.8 GB RSS);
  - 9 / 9 `#print axioms` = [propext, Classical.choice, Quot.sound];
  - 0 sorry;
  - twin `LSM1_MUTATE.lean` exit 1, all four mutants fail (planted mu_K below the window; Jeans increasing; the
    nonlinear size reversed; the cloud growing with the field).

## Against the by-hand guess

- **Right:** every candidate word, the lane word, M1's breaks, M2's linear screen (gamma_L Pi about L* a0/c^2 ~ 1e-9),
  M3's trade and wrong sign, M4's 1e-9, M5.
- **Off:**
  - The galaxy-side c_mu limit is 2.7e-4 (KiDS is tighter than the 2e-3 I guessed from SPARC).
  - The dwarfs bite more than guessed. They screen above about 100 pc, which is 0.41 dex of the window's 1.09 dex,
    not only "perhaps at the window top".
  - Not anticipated: the stiffness term's nonlinear radius r_nl = L*^2 a0/c^2 comes out at about one solar radius
    for L* = 25 pc. It is a curiosity: it depends on L*, so it forces nothing.

## Proven / assumed / not claimed

- **Proven** (sympy for the algebra, Lean for the inequalities):
  - the mu_K bounds put 1/mu_K outside the window on both sides;
  - no tie coefficient satisfies both sides;
  - the stiffness nonlinearity's size is mass-free;
  - the cloud shrinks with the local field;
  - the Jeans length falls with density;
  - at fixed g, size and enclosed density are equivalent.
- **Assumed:**
  - |K P| <= a0/c^2 (SLR1 W3) for the nonlinear estimate;
  - M2's r_s and the dwarf diagnostic use SKY1's linear kernel with the local total field (a local linearisation;
    the record's native nonlinear solves govern the graded rows);
  - the densities and host fields as frozen, plus D1;
  - MUT1's step grader stands in for each candidate's screen (SKY1 K2: it reproduces the native rows for form B).
- **Not claimed:**
  - that no microphysical model of the clock medium could fix L*. The record has none, and every candidate built
    from the action and record quantities closes.
  - any change to a gate word, the spine (S17 stays POSTULATE-FITTED), or the window used for grading.

## Files

- Lane files: `FROZEN_CRITERIA.md`, `DEPARTURES.md`, `RESULT.md`.
- Derivations: `lsm1_derive.py` -> `lsm1_derive.out`, `.json` (run 1: `lsm1_derive_run1.out`); MUTATE
  `lsm1_derive_MUTATE.out`, `.json`.
- Grading: `lsm1_grade.py` -> `lsm1_grade.out`, `.json` (run 1: `lsm1_grade_run1.*`); MUTATE `lsm1_grade_MUTATE.*`;
  logs `run_grade*.log`.
- Lean logs: `lsm1_lean.out`, `lsm1_build.out`, `lsm1_axioms.out`, `lsm1_mutate_lean.out`.
- Lean sources: `fable_independent_2026/lean_2026/LSM1.lean`, `LSM1_MUTATE.lean`.
- No spine patch is proposed: nothing found changes DRV1's S12b or S17.
