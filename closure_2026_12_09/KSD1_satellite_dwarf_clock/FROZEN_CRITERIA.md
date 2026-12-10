# KSD1 frozen criteria: does a Milky Way satellite carry its own clock?

2026-12-09. Committed alone, before any script or graded number. Carl's decision (typed 2026-12-09): "Yes, open it".
Information only: adopts nothing, changes no gate word. kappa = 1/2 and 5.41 FITTED. Footings canonical (a0 9.3603e-11)
/ alt (1.1312e-10 m/s^2), never pooled. Cold dark energy is a gravitating field component, never a particle. No
network: every input below is already on disk.

## The question

In form B's khronon carrier, what is the clock's rest frame inside a bound satellite orbiting a host? KMS1's motion
screen S = 1 / (1 + (v tau / r)^2) needs wide binaries, Pal 4 and the Sun to have NO clock of their own (they move
through the host's clock), and the isolated dwarfs to keep the law. If the Milky Way's satellites also move through the
Milky Way's clock, KMS1's TH / TC members make them Newtonian at r_h. Decide it from the action.

## What the record already derives (inputs, quoted by path; not re-derived)

- **A1 charge is carried by the clock.** KFR1 L1: the clock's Euler-Lagrange equation is exactly d_t J (rule 2's
  conserved current). In the clock's own frame J is static; in a frame where the clock flows, u . dJ = 0. KMS1's
  relaxation tau u.dQ + Q = Q_law has the same carrier (tau -> infinity). The charge moves with the clock, not with the
  baryons.
- **A2 a moving source carries no charge at linear order.** KFR1 L2 / X15 S0-5: at omega != 0 the unique decaying
  solution has P = 0, J = 0, Newton's Phi, for any mu_K, s, K.
- **A3 the linear solution breaks down at the accretion radius.** KFR1 L4: |delta V| / w = (R_A / 2r) cot(theta/2),
  R_A = 2 G M / w^2. Inside R_A a captured core is NOT DETERMINED BY THE ACTION (needs the shock rule).
- **A4 the nonlinear hypersonic solve.** AC15: "the wind sweeps the static hedgehog away"; the excess charge collects
  inside R_A and in a downstream column; the flow is gravity-dominated only inside R_A.
- **A5 a charged body moving slowly holds its clock.** X15 (3b): linear in w around a static charged galaxy, the
  khronon is held at beta = 0 (p1 = 2); the expansion parameter is (w / v_c)^2, so it applies only for w below the
  body's own circular speed.
- **A6 a subsonic body keeps its hedgehog.** KFR1 limits: with rule 6's ambient the clock has sound speed c_K
  (0.834 / 0.895 km/s at mu_K = 0; 4.9e-5 / 5.3e-5 km/s at P9); a body slower than c_K carries its hedgehog.
- **A7 where the host's clock stands.** Rules 4 and 6 (FORM6): the clock stands inside the host's R_3; KFR1 E1: a
  standing clock cannot co-rotate. MW R_3 = 123.9 / 116.2 kpc (RGD1, RB2's 1e11 Msun host) with RSC1's 99.48 kpc
  (log M_b 10.825) as the low bracket. Outside R_3 the clock falls freely and moves with the local bulk flow (KFR1 F1:
  the clock's peculiar velocity obeys the dust equation; the difference decays as 1/a).

## The criterion (derived from A1-A7, no hand-placed threshold)

A body of baryonic mass M_b(<r) moving at w relative to the ambient clock keeps its own clock (its charge) at radius r
only where its potential can hold the clock flow against the wind. Two tiers:

- **C_N (the action, uncharged, A2-A4, A6):** Lambda_N(r) = 2 G M_b(<r) / [ r (w^2 + c_K^2) ] >= 1, i.e. r <= R_A
  with the sound speed included (Bondi-Hoyle-Lyttleton). Lambda_N = 1 is where the Newtonian escape speed equals the
  stream speed: an energy condition, not a tuned number. Equivalent forms, printed: Lambda_N = 2 (t_pass / t_dyn)^2
  with t_pass = r / w, t_dyn = sqrt(r^3 / G M); and, for a satellite on a near-circular orbit (w ~ V_c),
  Lambda_N = 2 (g_N,int / g_ext) (r / d), so the EFE ratio alone does not decide (mechanism iii).
- **C_E (most generous: the charge already present, A5 bootstrapped):** Lambda_E(r) = v_esc,law(r -> r_J)^2 /
  (w^2 + c_K^2) >= 1, with v_esc,law^2 = 2 int_r^{r_J} g_law dr, g_law the isolated law of the body's own baryons
  (form B, rule 4) and r_J RB2's primary Jacobi radius (k = 3). This credits the satellite with its full phantom well.
- **History tier H (A1, A7):** a satellite whose orbit never entered the host's standing region (pericentre p84 >
  R_3 low bracket) may still move with the infall clock that carried its charge. For such an object the word is
  NOT DETERMINED for that object (it needs the infall flow's velocity at the satellite, not on disk). A satellite whose
  pericentre (p16..p84) lies inside R_3 has been through the standing clock; stripping time t_strip = r_1/2 / w
  (A1, A4) is printed beside the orbital period.

**Own clock at r_1/2** iff C_N holds there (main) / C_E holds there (generous), or tier H applies. If C_N and C_E
disagree for an object, that object reads NOT DETERMINED BY THE ACTION (needs the nonlinear charge transport).

c_K: mu_K = 0 values as main, P9 values beside (both << w for every moving body; printed).

## Objects and inputs

- **Wide binaries** (must have no own clock): M 1.5 Msun, s 2-20 kAU, w 229.8 km/s (KMS1), and 150 / 300 km/s halo.
- **Globular clusters:** Pal 4 (M 3e4 Msun, MUT1 / KMS1; w 50 and 150 km/s; r graded as MUT1's pal4 radii).
- **The Sun / solar system:** M 1 Msun, w 229.8 km/s; planets Mercury to Saturn; R_SUN.
- **MW classical dSphs** (Fornax, Sculptor, Draco, Carina, Leo I, Sextans, Ursa Minor, Leo II), **Crater II, Antlia II**:
  LVD rows `real_research/data/dsph/lvd_dwarf_mw.csv` as RB2 loads them (sigma, r_h, log M_*, distance, proper motions,
  v_los). w = |v| in astropy's default Galactocentric frame (the Milky Way's non-rotating frame, E1), central value and
  p16 / p84 from 500 draws of RB2's error model; pericentres from RB2's `mw_pericentres` (flat V_c 200 km/s).
- **Ultra-faints** (information only): RB2's MW ultra-faint class.
- **Isolated dwarfs** (must keep the law): RB2's LG field class; w = 0 relative to their local clock (A7, F1),
  Lambda_N with w = 0 printed; the w at which they would lose it printed.

## The grade (per footing, never pooled)

Per system, X1 / RB2's MC build (seed 20261031, 2000 draws, Upsilon_V = 2, Wolf estimator at r_1/2 = 4/3 a):
Delta = log10(g_obs / g_pred) at r_1/2, g_pred = g_N + S (g_B - g_N), with g_B RB2's primary form-B field (isolated law,
cut at r_J, k = 3) and S:
- own clock granted: S = 1 (RB2's form B exactly);
- no own clock: S = KMS1's member screen at r_1/2 with the body's w and M_b (central values; TH, TC, TL, TD, TK0, TK9;
  shape D-in). P members equal R members here (the 25 pc step is 1 at r_1/2 > 25 pc; printed).

Tolerance, the record's (RB2 FROZEN:74-84):
- MW classical class (8): bootstrap median of per-system Delta with per-system sd (XF1's boot_median, seed 11, 4000);
  **MATCHES** if the 95 % interval contains 0, else FAILS HIGH / FAILS LOW.
- Crater II and Antlia II, individually: **MATCHES** if |Delta| <= 2 s_i, s_i = sqrt(sd^2 + (0.15 k_i)^2),
  k_i = d log10 g_pred / d log10 M_b at central values (numerical); else HIGH / LOW. Reported at RB2's primary edge;
  strong edge beside.
- Ultra-faints and LG field: class medians, information.
- Form B's EFE: RB2's (the tidal cut; the satellite's phantom as real mass). The Milky Way's own external field is
  Carl's 11-12 actual-field reading (e_N 0.000160 / 0.000110): at satellite distances it changes nothing (inside 300 kpc
  it is the no-field line), stated, not re-run. The law with the host's static field (XF1) is printed beside.

## Words per footing (for the members that tie form B in KMS1 and drop L*: R-TH, R-TC, R-TK0, R-TK9; per member printed)

- **SATELLITES KEEP THEIR CLOCK:** the criterion grants an own clock to every classical dSph, Crater II and Antlia II;
  wide binaries, Pal 4 and the Sun have none; the classical class and both individual rows MATCH.
- **PARTIAL:** some objects keep it or match and some do not; the failing objects named.
- **SATELLITES LOSE IT:** the criterion (both tiers) denies the own clock to the classical dSphs, Crater II and Antlia
  II, and the motion key then fails the classical class or both individual rows.
- **NOT DETERMINED BY THE ACTION:** C_N and C_E disagree for the classical class, or tier H applies to it; the extra
  input named.

R-TD gets its own line (partial S).

## The 17-gate card, rerun with the criterion (both DR4 outcomes, per footing)

KMS1's `card` with every graded radius tested by the criterion: S = 1 where Lambda_N(r) >= 1 for the body (the
captured-core upper bound), KMS1's motion S elsewhere; v = 0 bodies (SPARC, the Milky Way as source) keep S = 1. G9's
alpha_eff measures the motion term's frame dependence: inside a granted own clock the field is the static law,
independent of w, so that region's alpha_eff is 0 (the static law there is graded by G1 / G3 as for form B); KMS1's
verbatim formula is printed beside. Words: the motion members **KEEP THEIR TIE** if their tallies equal form B's under
B and N as in KMS1; **LOSE IT** otherwise. The no-core reading is KMS1's own card (K0).

## Controls

- **K0:** reproduce KMS1's satellite S values (Fornax, Sculptor, Draco, Carina, Leo I, Crater II at KMS1's typed
  inputs: TH, TD, TK0) to 1e-9 relative, and KMS1's card tallies (form B 10/5/2/0 B, 11/4/2/0 N; R-TH etc.) on both
  footings; RB2's per-system primary Delta and sd for the 10 graded satellites to 1e-9 (rb2.json).
- **K1:** planted satellites with known clock state: (a) a Fornax-like body at w = 0 -> own clock, Delta equal to RB2's
  form-B Delta; (b) the same at w = 150 km/s -> no clock, Delta = Newton's under TH; (c) a planted 1e11 Msun body at
  30 km/s with r_1/2 300 pc -> Lambda_N >= 1, own clock; (d) eight synthetic classical satellites whose sigma is generated
  from form B (S = 1) must grade MATCHES with S = 1 and FAILS HIGH with S = 0 (Newton predicts less); eight generated
  from Newton must grade FAILS LOW with S = 1 and MATCHES with S = 0.
- **MUTATE:** (m1) c_K -> 1000 km/s (every body subsonic): the criterion grants binaries, Pal 4 and the Sun an own clock;
  the card must lose G2 (N) / G1 / G6 for the R members (the criterion bites); (m2) a0 x 10 in tau, law and Lambda_E.
- **Lean:** certificate of the tally (each member's row -> tally under B and N; the dSph word conditions); a false twin
  that must fail.

## By-hand guess (before any script)

R_A = 2 G M / w^2: Fornax 4e7 Msun at 150 km/s 15 pc (R_A / r_h 0.02); Sculptor 0.6 pc; Draco 0.2 pc; Crater II 0.3 pc;
Pal 4 0.1 pc; Sun 0.034 AU; binary 0.05 AU; an isolated 1e8 Msun dwarf at w = 0 (c_K 0.834) 1.2 Mpc. The generous tier
needs w below v_esc,law ~ 30-60 km/s; satellites move at 100-250 km/s. Guess: **SATELLITES LOSE IT / SATELLITES LOSE
IT** for R-TH, R-TC, R-TK0, R-TK9 (MW classical FAILS HIGH by ~ +1 dex, Newton's residual); R-TD also fails high but
less; Leo I or Leo II may fall in tier H if its pericentre p84 lies beyond R_3. Card: the motion members KEEP THEIR TIE
(no graded radius of a binary, Pal 4 or a planet lies inside its R_A). A by-product: the same A1-A4 apply to form B's
own dSph reading (RB2 gives each satellite its own halo by rule 6), so the cost is not the motion key's alone.

## Departures

Any change after this commit goes in `DEPARTURES.md` with the reason, committed alone.
