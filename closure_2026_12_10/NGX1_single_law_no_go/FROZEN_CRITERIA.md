# NGX1 FROZEN CRITERIA — can ONE acceleration law with an external field effect fit SPARC, the Solar System, the wide binaries and the HUDs at once?

Written 2026-12-10, committed alone before any NGX1 script or any NGX1 number. Not blind: every input row is on
record and its form-B value is known. **Information only: adopts nothing, changes no gate word (10/5/2).**
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Cold dark energy is a gravitating field component, not a
particle. No web fetch. Carl's decision (2026-12-10) opened this lane after the plan was put to him.

## 0. Sign check (done before anything else; stated plainly)

- **HUDs.** RAW10's residual is Delta = log10(g_obs / (g_N nu(g_N/a0))) (RAW10 FROZEN_CRITERIA S6). The record's
  HUD rows are NEGATIVE (RAW10 91 HUDs median -0.507 / -0.545; HRC1 resolved -0.55 / -0.58; RAW_CUBE AGC 114905
  -0.837 / -0.876). Negative = the measured acceleration is BELOW form B's law. **The HUDs ask for LESS boost.**
- **Wide binaries, against the bare law (the object of this lane).** RAW2's gamma-hat multiplies the orbital
  velocity; it reads 1.0683 +- 0.0339 / 1.0757 +- 0.0333, below the bare-law anchor 1.1614 / 1.1917 (the law
  unscreened in the Milky Way field). **The binaries ask for LESS boost than the bare law.**
- **Wide binaries, against form B as adopted.** Form B screens the binaries (screened gamma_v - 1 = 8.1e-6, i.e.
  Newton, LAW_REGRADE G2 row). Against form B as adopted the binaries read ABOVE it (+2.0 / +2.3 sigma_b from 1).
  That is the screen's problem, not the law's, and it is outside a single-law family (no screen).
- **So, for a single law with no screen, the two tensions pull the SAME way (both want less boost than the
  simple nu), at different places on the y axis:** the binaries at the Milky Way field, y_e ~ 1.9 (the transition),
  the HUDs at y ~ 0.01-0.03 (deep regime, at the radius where they were measured). The parent's framing "binaries
  want less, discs want more" is NOT what the rows say; the lane is framed on the rows.
- The structural issue is therefore not opposite directions but **where**: the HUD rows sit at the same y as
  SPARC's outer points (LAW1 D7: HUD measured-radius y ~ 0.029 / 0.024, SPARC reaches y = 0.010), and a single
  nu(y) moves every row at a given y by the same amount. EFE could separate them only through the environment, and
  the HUDs sit in WEAKER fields than SPARC (EFH1: 0.0030 vs 0.0042 a0 canonical, reading A), the wrong direction.

## 1. The family (pre-declared; a member = (shape, f) with a0 = f x a0_footing)

a0_footing = 9.3603e-11 (canonical), 1.1312e-10 (alt) m s^-2; **f on 31 log-spaced points in [0.5, 2]** (the bracket).
nu(y) = g / g_N, y = g_N / a0, w = nu - 1.

| family | nu(y) | grid |
|---|---|---|
| FM n-family nu_n | [(1 + sqrt(1 + 4 y^-n)) / 2]^(1/n) (n = 1 is form B's simple nu; n = 2 the standard mu) | n in {0.5, 0.75, 1, 1.25, 1.5, 2, 2.5, 3, 4, 5, 6, 8} |
| capacity (the record's action family, D7c) | u^2 + n g_N u = a0 g_N | n in {0.5, 0.75, 1, 1.25, 1.5, 2, 2.5, 3, 4, 5, 6, 8} |
| delta (exponential) family | (1 - exp(-y^(delta/2)))^(-1/delta) (delta = 1 is the RAR form) | delta in {0.5, 0.75, 1, 1.25, 1.5, 2, 2.5, 3, 4, 5, 6} |
| beta family (CFG4) | (1 + y^-beta)^(1/(2 beta)) | beta in {0.5, 0.75, 1, 1.25, 1.5, 2, 2.5, 3, 4, 5, 6} |
| spline S (nonparametric, monotone) | ln nu(l) = integral_l^inf (1 - s(l')) dl', l = ln y; s = d ln g / d ln g_N piecewise-linear in log10 y on 13 knots log10 y = -4.0, -3.5, ..., +2.0, each s_k in [0.05, 1]; s = 1/2 below log10 y = -4.5 and s = 1 above +2.5 (linear joins) | continuous; searched (section 5) |
| spline S+ (strict sub-family) | as S with s_k in [1/2, 1] | continuous; searched |

Every member has nu -> 1 at high y and nu -> C y^-1/2 at low y (C reported; C = 1 for the parametric families).
g is strictly increasing in g_N and nu non-increasing in y for every member (s in (0, 1]).

**Lemma (S+, by hand, certified in Lean as bookkeeping):** with F(l) = ln(nu sqrt(y)), F' = s - 1/2 >= 0 and
F(-inf) = ln C. If C = 1 then nu(y) >= y^-1/2 everywhere, so at any y the member can lift a row above form B by at
most log10(nu_B(y) sqrt(y)) = log10(sqrt(y)/2 + sqrt(1 + y/4)) (0.039 dex at y = 0.03). Larger lifts need C < 1,
i.e. a smaller deep-regime a0 for EVERY galaxy (SPARC's baryonic Tully-Fisher normalisation), or s < 1/2 somewhere
(family S).

**External field variant E** (applied to the galaxy rows R1, R5, R6, R7; the binary row always carries its field):
nu_eff(y) = [(y + y_eN) nu(y + y_eN) - y_eN nu(y_eN)] / y (the 1-D QUMOND EFE form), with y_eN solving
y_eN nu(y_eN) = e_act / a0, e_act = EFH1's committed actual-field class medians, reading A: HUD 0.0030 a0, SPARC
0.0042 a0 (canonical), 0.0025 / 0.0035 (alt), and reading B beside: 0.056 / 0.067 (canonical), 0.051 / 0.061 (alt)
(a0 in those units = the footing's). Variant E0 = no EFE on galaxies (the record's grading of form B).

## 2. Rows and gate lines (per footing; never pooled)

- **R1 G10a (SPARC).** The record's grader LAW_REGRADE/lg_sparc.stat (PD1 P2 logic, per-galaxy Upsilon on the QX8
  grid), algebraic, plus form B's exact-field correction (exact - algebraic for form B: 0.0019590 canonical,
  0.0021079 alt) carried unchanged to every member (first order; disclosed). **PASS: rms <= 0.0660** (the record's
  printed line). |mean| <= 0.05 printed beside, not a word.
- **R2 G1 (Cassini).** Q2 from D7b's validated Route-M solver (q_route_m, Q2_from_q, gNe_from_total; exec'd
  read-only as D7c does) at the kinematic actual field E1 (total 1.9 x 9.36e-11 = 1.778e-10 m s^-2; the
  ACTUAL-FIELD reading: each member solves its own Newtonian e_N). **PASS: -2.0e-27 <= Q2 <= 5.2e-27 s^-2** (the
  card's G1 line, Park 2 sigma). Hees (<= 9e-27) and E2/E3 printed beside.
- **R3 G3 (planets).** Unscreened monopole anomaly w(y_P) g_N,P at Earth, Mars, Saturn (1.000, 1.5237, 9.5826 AU,
  GM_sun 1.32712440018e20). **PASS: <= 8.7e-15 / 1.4e-15 / 7.0e-15 m s^-2** (CQ5's engine bounds) at all three.
- **R4 G2 raw (RAW2).** The member's plateau velocity boost in the Milky Way field, by transfer from the record's
  solver: Gamma_inf = sqrt(gamma_avg(x = 100)) of CW1's PQ Solver (LAW_REGRADE/lg_g2 build, the law swapped only),
  external field 1.9e-10 m s^-2 converted per member (eta_newton, actual field);
  gamma_m = 1 + (A - 1)(Gamma_inf,m - 1)/(Gamma_inf,B - 1), A = the RAW2 anchor 1.1614 / 1.1917. **PASS:
  |gamma_m - gamma-hat| <= 2 sigma_b**, gamma-hat 1.0683 (sigma_b 0.0339) canonical, 1.0757 (0.0333) alt.
  Beside (information): RAW2 F14 (registered pairs through RAW2's estimator) 1.0190 / 1.0379 at the same sigma_b.
- **R4' G2 Arm A (variant P').** **PASS: gamma_m in [1.1614, 1.1814] (canonical) / [1.1917, 1.2267] (alt)** (the
  registered Amendment-10 band as the record grades it).
- **R5 HUD raw (RAW10).** The 91 HUD rows of raw10_table.csv; g_N = G M_b / R^2 (point mass, as RAW10);
  Delta_m = Delta + log10(nu_B(g_N/a0_foot) / nu_m(g_N/(f a0_foot))) (nu_eff under E). **PASS: median >= -0.10**
  (HCR1's line, as RAW10 grades it).
- **R6 HUD resolved.** HRC1's 15 resolved rows (hrc1_table.csv; y recovered per row from Delta_N - Delta =
  log10 nu_B(y)), with AGC 114905's row replaced by RAW_CUBE's frozen central value (R 9.9 kpc, V_b 21.4 km/s,
  Delta -0.837 / -0.876). Same transfer. **PASS: median >= -0.10.**
- **R7 G10c as graded.** The record's table (MASTER_SCREEN G10cHarness via LAW1's rows(), LAW1 D1's y
  reconstruction), five words of ms_common.G10C on D' = D + log10(nu_B(y_B)/nu_m(y_m)). **PASS: all five words.**

## 3. Words (per footing, per variant E0 / E-A / E-B, per binary reading P (R4) / P' (R4'))

- **MEMBER EXISTS**: at least one member (any family, any f) passes every row of the set {R1, R2, R3, R4 (or R4'),
  R5, R6, R7} on that footing AND holds them in >= 16 of 20 red-team draws (each HUD Delta jittered by N(0, 0.05)
  dex, gamma-hat by N(0, sigma_stat 0.024), the G10a line tightened by 0.0012 in half the draws). State the
  family and nu's shape.
- **NO-GO**: no member passes, and the minimal tension T_min >= 3.
- **UNDECIDED**: no member passes and T_min < 3; or a member passes but fails the red team.

**T_min** = min over every member searched (parametric grid and both spline searches) of the max over rows of the
excess beyond the line in sigma, e_c = max(0, (value - line) / sigma_c), with sigma_c: R1 the galaxy-bootstrap SD
of form B's rms (300 resamples, fixed seed 20261210); R2 1.8e-27 (Park); R3 bound / 2; R4 sigma_b; R5 and R6 the
bootstrap SD of form B's median (2000 resamples); R7 enters through its HUD-line word only (table HUD median vs
line105, bootstrap SD); its other four words are reported per member.

**Line-free headline (information, sets no word): the matched-y HUD - SPARC differential.** SPARC G10a points
(form B, each galaxy at its best Upsilon) inside the HUD rows' y range, re-weighted to the HUD y histogram (5 bins
in log10 y), weighted median residual; minus the RAW10 HUD median; sigma by joint galaxy bootstrap (500). Under any
nu(y) without EFE at fixed Upsilon this number is exactly invariant (Lean: the algebra; numeric check K-INV). It is
also reported with each galaxy's Upsilon re-fitted under the T_min member.

**What flips the word (reported):** the uniform shift X added to every HUD row (R5, R6) at which a member first
passes all rows (bisection on X over the full search), and the gamma-hat at which a member passes {R1, R2, R3, R4}.

**Sub-sets (information, never a word):** {R1, R2, R3}, {R1, R2, R3, R4}, {R1, R2, R3, R4'}, {R1, R5}, {R1, R6},
{R1, R7}, {R4, R5, R6} (no SPARC), each: does a member pass, and the best member.

## 4. Look-elsewhere

Parametric members per footing: (12 + 12 + 11 + 11) shapes x 31 f = 1,426 (some coincide: nu_1 = capacity n=1,
nu_2 = standard, delta 1 = RAR). Spline searches: 2 families x 8 starts x up to 2,000 evaluations per footing per
variant. A MEMBER EXISTS from a search this wide counts only through the red-team rule above; the count is printed
with the word.

## 5. Search

Parametric: the full grid, every row evaluated. Spline S and S+: minimise the T_min objective (max_c e_c) over the
13 knots + log f, Powell from 8 fixed-seed starts (form B's own s(l), straight lines, and random draws in the box),
2,000 evaluations each; also minimise with R5/R6 removed (the {R1..R4} sub-set) and with R1 removed. Checkpoint per
start (JSON); preemptible; nice 10; yields while FMX1 runs heavy.

## 6. Controls (gate the word: any failure -> the word is printed as NOT CERTIFIED)

- **K0 (form B = nu_1, f = 1):** R1 algebraic 0.054087 / 0.053718 (1e-6) and corrected 0.056047 / 0.055826;
  R2 equals D7c's n = 1 Q2 at E1 (relative 1e-6, D7b a0); R4 equals the anchor exactly (by construction) AND the
  transfer predicts the alt anchor from the canonical one within 0.005 (a genuine check of the transfer); R5 medians
  -0.507 / -0.545 (3e-3); R7 canonical numbers -0.6466 / -0.0031 / -0.0685 / +0.0171 (1e-3) and 4/5 words; R3 for
  nu_1 fails all three planets (C3: Mars ~6.7e4 x its bound canonical, 10 % tolerance).
- **K-INV:** the differential computed under three unrelated members at fixed Upsilon equals form B's to 1e-9.
- **K1 planted member:** M* = the member with the lowest R1 rms among those passing {R1, R2, R3}; planted rows:
  HUD Delta := log10(nu_M*(y_M*)/nu_B(y_B)) + N(0, 0.05) (seeded), resolved likewise, gamma-hat := gamma_M*. The
  parametric search on the planted rows must find >= 1 member passing all rows. Must PASS.
- **K2 shuffled-row null:** HUD and matched-y SPARC rows (RAW10's 91 HUDs + SPARC G10a points in range) shuffled
  between the classes, 200 shuffles: |differential| < 2 sigma in >= 90 %. Must PASS.
- **MUTATE:** the sign of the law-transfer term in R5 / R6 / R7 flipped (Delta - log10(nu_B/nu_m)); K1 run under it
  must FAIL (the search cannot recover M* on its own planted rows). Separate output files (_MUTATE).
- **Lean:** NGX1.lean (word logic over the printed row booleans and T_min, both footings; the S+ lemma's discrete
  form) exits 0; NGX1_MUTATE.lean (a planted wrong word) exits 1.

## 7. By-hand guess (before any number)

NO-GO on both footings, all variants. The HUD rows sit at SPARC's y; any single nu moves both by the same amount;
the differential is about -0.36 to -0.45 dex at ~5-7 sigma (RAW10's post hoc -0.36 [-0.58, -0.23] in its own
chain). S+ can lift a HUD row by <= 0.04 dex. T_min >= 4, set by R5 against R1. EFE (E-A, E-B) moves the HUDs the
wrong way (weaker fields than SPARC). Sub-set {R1, R2, R3, R4}: members exist only with fast transitions (beta or
delta >= ~2.5, the D7c near-miss region), giving gamma_m ~ 1.00-1.05, inside RAW2's 2 sigma; {R1, R2, R3, R4'}
(Arm A band): no member (the D7c / MASTER_SCREEN bins-vs-G1 conflict). Flip: the HUD rows would need to read
about -0.10 (a shift of ~ +0.4 dex) — i.e. the deficit would have to be a measurement effect, which FMX1 is testing.
