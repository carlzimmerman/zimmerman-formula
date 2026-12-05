# KFR2 REVIEW: an independent, hostile review of KFR1 (the clock's frame at the Sun)

2026-12-04. Criteria `FROZEN_CRITERIA.md` (dc2ecbe789), committed alone first. Departures D1 (twin T4 bites two
checks, one through a sympy positivity artefact) and D2 (an information block added after the freeze), both in
`DEPARTURES.md`. Script `kfr2_check.py` -> `kfr2.out` / `kfr2.json`: 10/10 checks, one process, 2 s, 68 MB. Twins
`kfr2_TWIN_T1..T7.*`: each fails its own check (T4 also fails C4ii, D1). kfr1_derive.py was not imported or run. Under
review: KFR1 as on origin 1e6266d1ed. Information only: this lane changes no word in any table and adopts nothing.
kappa = 1/2 and 5.41 FITTED. Footings never pooled (canonical a0 = 9.36e-11, alt 1.13e-10 m/s^2). Rule 6 and P9 stay
ADOPTED. Cold dark energy is a gravitating field component, never a particle.

## Words per claim

| # | claim (short) | word |
|---|---|---|
| 1(a) | moving point mass at linear order: P = 0, J = 0, GR metric; R_A 0.034 AU at 229.8 km/s; planet table | **STANDS** (cross-check: G9P1 T1, MVS2 C1; my C7 reproduces R_A and the table to 0.6 %). Limit: 229.8 km/s is V_c(R0), not the Sun's speed (see S2) |
| 1(b) | stationary, axisymmetric, single-valued clock has u_psi = 0, cannot co-rotate | **STANDS WITH LIMITS**: exact in any stationary axisymmetric metric, frame dragging included (C1); single-valuedness is needed and is reasonable (C2). Limits L1-L3 below |
| 2 | F-gal follows given d1; host configuration not determined by the action, supplied by rules 4 and 6 | **STANDS WITH LIMITS**: at P9 the action does not merely leave the host open; in its dust limit it does not hold a standing clock with the law's charge (C8; JDB1 Case A), so d1 is held by rule 6 against the action's own dynamics |
| 3 | falling clock obeys v' + H v + grad Phi = 0 like matter; local frame = local bulk flow | **STANDS WITH LIMITS**: my own derivation gives v' + H v + grad Phi = -grad(delta Q), with (mu_K^2/K) delta Q = -(J + D.P) from the action (C4). Dust-like to (k/mu_K)^2 at P9 (1e-18 at 1/Mpc); at mu_K = 0 only where J + D.P is uniform. "Local bulk flow" = the linear growing-mode flow |
| 4 | frames used: G1, G2, G3, G6 own; G9 none; G12 galactic | **STANDS WITH LIMITS**: all cited excerpts at their lines (C6, 23/23). "Own" for G1 and G6 is a body at rest in a clock standing in the Galaxy's frame; G3's gamma part is frame-free at linear order |
| 5 | in the action's frame: G1 margin about 16, G3 margin 1.6 instead of 5.8; G6 no boost; G2 Newtonian | arithmetic **STANDS** (1/0.063 = 15.9, 1/0.617 = 1.62, 1/0.173 = 5.78); as a statement that the numbers are "weaker" in the action's frame, **STANDS WITH LIMITS** for G1 and **DOES NOT STAND** for G3 as worded: it sets an upper bracket end (moving, mu_K = 0) against an exact value (at rest). Like for like, Mars's moving rung means (<= 0.078) lie below the at-rest 0.173 / 0.21 |
| 6 | the PROPOSED frame convention and its row list | **STANDS WITH LIMITS**: it removes the inventory's contradictions and changes no gate word under the record's primary reading, on either footing. Three text errors (M1, M3, S2) and two unstated consequences (S3 hosted systems, S4 Pal 4) |

## 1. My checks beside KFR1's

| item | KFR1 | KFR2 (own route) |
|---|---|---|
| no vorticity | u_[a d_b u_c] = 0, Minkowski, u = -N d phi with N = 1/\|d phi\| | u ^ du = 0 for u = -N d tau with **N and tau arbitrary functions** (the metric does not enter); C1a, residuals 0 |
| co-rotation | u_psi = 0 for phi = T(t + f(R, z)) | the same, and in a stationary axisymmetric metric **with frame dragging** (g_t-psi != 0) the clock's d psi/dt = -g_t-psi/g_psi-psi exactly: it turns only at the frame-dragging rate (C1b, residual 0). Twin T2: the contravariant u^psi is non-zero, as it should be |
| single-valuedness | loop integral 2 pi m; co-moves at one radius only | a winding clock tau = t + f + m psi is **not timelike inside R = \|m\| c alpha** (exact; C2); co-moving at V_c 229.8 km/s at 8.178 kpc needs m = V R/(c^2 alpha), a tube of radius V R0 / c = **6.27 pc** around the axis where the clock fails (Sgr A* sits in it); m(R) not constant makes u_R grow with psi (not a field) |
| a configuration KFR1 did not list (d3) | "a non-stationary host can give ... any local velocity, but not one that follows an orbit" (RESULT.md:138-139) | a **falling** (P = 0, geodesic) irrotational clock whose flow line through the Sun **is** the Sun's orbit is kinematically allowed (Hamilton-Jacobi: same geodesic, same initial data). Raychaudhuri with zero vorticity focuses it: caustic within (pi/2) sqrt(3/(4 pi G rho)) = **36 Myr** at 0.1 Msun/pc^3 for zero initial expansion, <= 72 Myr for any finite one (C3, exact solution, residual 0); one orbit is 219 Myr, the Sun's age 4570 Myr |
| FRW | F1 kinematic: a_i = d_i Phi + v_i' + H v_i with tau = eta + chi; "where a = 0" | with tau = T(eta) + chi, T' = a (background Q = 1): a_i = -d_i delta Q (C4i), the same operator as dust (C4ii, so F1 is normalisation-free), hence **v' + H v + grad Phi = -grad delta Q** at first order; from the action's quadratic clock sector, EL_chi = d_eta(a^3 J) with J = -D.P - (mu_K^2/K) delta Q, and the P equation a = K P - s grad(D.P) (C4iv, residuals 0) |
| R_A, planets | 0.0336 AU; Mercury 0.098 ... Saturn 0.0040 | 0.0336 AU; 0.098, 0.0379, 0.0249, 0.00729, 0.00398 (C7, 0.6 %). At the Sun's azimuthal speed in the record's Galactic frame, 247.30 km/s (MWD1 RESULT.md:95): R_A 0.0290 AU, Mercury 0.085 at 13.3 R_A |
| standing clock at P9 | not computed | in the dust limit the clock's acceleration is c^2 grad(delta Q); standing in the Galaxy (g = 2.09e-10 m/s^2) needs a charge-density difference about mu_K^2 g R0 / (4 pi G) = **6.6e-8 kg/m^3 across R0, 1e14 times 0.01 Msun/pc^3** (C8, estimate) |

Terms dropped in C4: gravity's back-reaction on Phi and Psi (both kept as given functions), W and the stiffness beyond
quadratic order (the Pi^6 blend has f''(0) = 0, so s -> 0 near zero charge; no conclusion depends on s), the J(Y) term
beyond its quadratic part (carried by P.A - K P^2/2 at this order), second-order transport of the charge. P9's mu_K term
is what makes the falling clock dust-like on scales above 1/mu_K = 206 AU: the deviation from free fall is
(k/mu_K)^2 of grad Phi, 1e-18 at 1/Mpc, 1e-12 at 1/kpc, 1e-6 at 1/pc (C4). At mu_K = 0 a charged clock is pushed by its
own charge (a = K P + s grad J), which is rule 4's law, not free fall.

## 2. What MS3's two numbers are (claim 5)

`closure_2026_11_06/MS3_moving_sun_light/MS3.json` `bracket_per_gate` (C5):

| number | MS3's gate name, line | what it is | cell (footing, L*, V) and run | central values beside it |
|---|---|---|---|---|
| **0.617** | "G1 Mars": planetary anomaly, 1.4e-15 m/s^2 (the gate table's **G3** S2 line) | the **upper end U** of [min L, max U], worst over seven boundary-condition brackets, **q_B** (Bernoulli proxy) reading, medium rung carried to REFLECT by R5 | **alt, L* 24.6 pc, V 220 km/s**; M490, REFLECT uniform | q_B rung means 0.069 / 0.050 / 0.078 (alt 22.85, OSCILLATORY) and 0.041 / 0.026 / 0.019 (canonical 21.68, NOISE); the converged **q** reading 1.2e-3 |
| **0.063** | "G3 Cassini": Q_eff 5.2e-27 s^-2 (the gate table's **G1** line) | the same kind of upper end U, q_B reading | **canonical, L* 21.68 pc, V 220 km/s**; M234, TRANSMIT hedgehog | q_B rung means 0.0095 / 0.0076 / 0.0071 (canonical) and 0.031 / 0.025 / 0.023 (alt 22.85); q reading 2e-6 |

All at **mu_K = 0**, PN order, screening term dropped, axisymmetric, point-mass Sun outside 2 R_A with the Bernoulli cap
(MS3 README.md:87-89). MS3's cells are canonical 21.68 pc (220, 369 km/s) and alt 22.85 / 24.6 pc (220 km/s): none at
L* 25 pc, none at 229.8 or 247.3 km/s, none at P9. They are "at most" figures (bracket ends), not central values.
MS3's own words: "PASS (moving Sun, scoped)" (:1, :35), "The margin is set by G1 Mars at 0.617 of the 1.4e-15 m/s^2
line" (:49), and "So the PASS rests on the frozen time-spread classes (NOISE, OSCILLATORY), not on a converged
extrapolation" (:67). MS3 does not print a canonical-only Mars maximum; 0.617 is an alt cell.

Margins, 1/x: Mars bracket 1.62; Mars at rest 5.78 (24 pc) or 4.72 (21.68 pc); Mars moving, largest rung mean on any
rung 12.8; Mars q reading 805. Cassini bracket 15.9; largest rung mean 32.6; at rest 2.8e7.

So "G1 margin 2.8e7 -> about 16" is a fair one-line summary **of MS3's frozen bracket** (the moving value is
genuinely larger: rung means 7e-3 to 3e-2 against 3.6e-8 at rest). "G3's margin falls from 5.8 to 1.6" is not: on
like-for-like central values the moving Sun's Mars anomaly (<= 0.078) is **smaller** than the at-rest hedgehog's
(0.173 at 24 pc, 0.21 at 21.68 pc); what is weaker is the bracket's upper end, which carries MS3's unconverged q_B
time spread. And both sides of KFR1's comparison are mu_K = 0 numbers; neither is a P9 computation.

## 3. Findings

### MUST FIX (changes what a reader takes from KFR1)

- **M1 (G3 margin, claim 5).** `RESULT.md:90` ("in the action's frame the margin goes from 5.8 to 1.6"), `:101-102`,
  and the commit subject: sets MS3's upper bracket end (0.617, q_B, alt 24.6 pc, V 220, mu_K = 0) against an exact
  at-rest value (0.173). Like for like, the moving Sun's Mars rung means (<= 0.078, any rung, both runs) are below the
  at-rest value; the PASS's margin under MS3's frozen bracket rule is 1.6. Should read: "Under MS3's frozen bracket
  the margin is 1.6 (upper end, q_B, alt, mu_K = 0); its rung means give 12.8 and its converged q reading 805; the
  at-rest hedgehog gives 5.8. Both are mu_K = 0 numbers."
- **M2 (the P9 reading, claims 5 and 6).** `RESULT.md:90` ("At P9 with mu_K in the operator: MOTION NOT TESTED, bracket
  3e-5 / 4e-5 to 43 / 49") and `:118-119` (G3 "reads NOT TESTED until MVS2 section 5's inner-core solve is run")
  import MVS1's hybrid reading without MVS2's M1: that bracket belongs to "rule 6 sets the layout, mu_K acts in the
  dynamics", a reading the record does not state. Under the record's primary reading (rule 6 overriding inside R_3:
  MVS2 REVIEW section 3; JDB1 RESULT.md:80 "under rule 6 the band is switched off by rule") no new solve is required
  and MS3's mu_K = 0 dynamics is the moving-Sun computation inside R_3; under ACTION_ONLY, G3 already fails at rest
  (JDB1, 5.0e7 x). Name the reading in both places.
- **M3 (proposal text).** `RESULT.md:110-111`: "The record's static solutions are bounds for a body at rest, not the
  body's field." They are exact solutions for a body at rest in the clock, and they bound nothing for a moving body:
  MS3's moving Cassini (rung means up to 3e-2 of the line) exceeds the static 3.6e-8 by about 1e6. Replace with "are
  the field of a body at rest in the clock, not of a moving one".

### SHOULD FIX

- **S1 (claim 1, the word for F-own).** `RESULT.md:15` ("CONTRADICTED BY THE ACTION for the Sun at the planets") and
  `:138-139` ("but not one that follows an orbit"). A falling irrotational clock can have the Sun's orbit as a flow
  line (configuration d3, not in KFR1's list); the action does not forbid it; Raychaudhuri forces its caustic within
  36-72 Myr (C3), so it cannot persist as a single-stream falling clock over the Sun's lifetime. The contradiction is
  therefore "given any stationary host clock (d1, d2), and for any falling clock beyond about 36-72 Myr"; a
  non-stationary, non-geodesic co-moving clock is excluded by nothing in KFR1 or here. Line 139 as written does not
  stand: such a flow can follow an orbit; it cannot last.
- **S2 (speed).** `RESULT.md:17`, `:40`, `:109` ("the Sun: 229.8 km/s"): 229.8 km/s is V_c(R0) (MVS1
  FROZEN_CRITERIA.md:36 "V_c as stated in JDB1"; MWD1 RESULT.md:95). The Sun's azimuthal velocity in the record's
  Galactic frame is 247.30 km/s (same line; U and W add a little). R_A 0.0290 AU, Mercury at 13.3 R_A, its |delta V|/w
  0.085. No word moves; MS3's cells (220, 369) bracket neither speed as a computed cell.
- **S3 (hosted systems, the proposal).** `RESULT.md:108-110` ("A body inside a host (a star, a planet, a binary, a
  globular cluster) moves through the host's clock"). By JDB1 RESULT.md:75-77's own test (R_3 against the Jacobi
  radius; R_3 ~ M_b^0.336, extrapolated), a globular cluster (0.64-1.1 kpc against 0.16-0.17 kpc), a dwarf (1.6 against
  0.47 kpc) and an LMC-like satellite (35 against 7 kpc) have no R_3 of their own (INFO, D2). Read literally, the
  convention then says every satellite galaxy inside 99 kpc moves through the Milky Way's clock and, at linear order
  (L2), carries no static halo of its own. The record has not graded that: AC15 README.md:99 ("galaxies moving through
  their own khronon" not graded), X15 README.md:28-31 ("intact only while subsonic"; "Subsonic is not guaranteed").
  The convention should either name this consequence as NOT GRADED or restrict its scope to bodies without an
  extended halo.
- **S4 (Pal 4).** The convention lists "a globular cluster" as inside a host; Pal 4 at R_GC 104.05 kpc lies outside the
  Milky Way's R_3 (99.49 / 99.45 kpc; MVS2 S6). The text needs "inside the host's R_3". G6's word does not move (Pal 14
  alone gives it).
- **S5 (claim 2 at P9).** `RESULT.md:18` ("NOT DETERMINED BY THE ACTION whether the host is (d1) or (d2)"). At mu_K = 0
  that is right (initial data, L3). At P9, the adopted point, the action's dust limit holds no standing clock with the
  law's charge (C8: a 1e14 contrast; JDB1 Case A's standing branch fails G3 at rest by 5.0e7). So d1 is supplied by
  rule 6 against the action, as the P9 decision says (`OWNER_DECISION_2026-12-03d_ADOPT_P9_STIFFNESS.md:29-30`,
  "Rule 6 alone keeps the cold dark energy out of them"). Say so.

### NOTE

- **N1.** MS3 names its gates G1 Mars / G2 / G3 Cassini; the gate table's G1 is Cassini's Q_eff line and its G3 S2 is
  Mars's anomaly line. KFR1 maps them correctly (TABLE.md:40, :42; MS3 README.md:42, :47); neither file states the
  crossing of names, and a reader can mix them (MS3's "G2 Mars [0, 0.173]" is a different quantity from C6's at-rest
  "Mars 0.173").
- **N2.** "Own" for G1 (C6 README.md:103, "in a uniform Galactic field") and G6 (D10 README.md:8, "a Plummer sphere at
  its own R_GC") places the body at rest in a clock standing in the Galaxy's frame; there "own" and "galactic" coincide,
  and what those rows leave out is the body's motion, not a choice of frame. G3's gamma part (V3W README.md:20) is
  frame-free at linear order (G9P1 T1: GR's metric for a moving source); KFR1 says so at `:90`.
- **N3.** `RESULT.md:122`: "(369/w)^2" is X15's scaling for the solar-spin alpha2 bound; at 247.3 km/s it is 2.23, at
  229.8 km/s 2.58. The pulsar bounds scale with each pulsar's own speed through its host's clock, not the Sun's.
  alpha1 = alpha2 = 0, so no word moves.
- **N4.** E1's "at least at its azimuthal speed" (FROZEN_CRITERIA.md:83) should read "at its azimuthal speed less the
  frame-dragging rate times R"; C1b makes that exact. KFR1's estimate (5e-4 km/s) is not graded here either.
- **N5.** Claim 3's "local bulk flow" is the linear growing-mode flow of all matter, with the clock-matter difference
  decaying as 1/a only while both fall freely; after matter shell-crosses (inside any bound system) nothing in F1
  ties the two.

## 4. The proposal (claim 6)

**Does it remove the inventory's inconsistencies?** Yes for the three KFR1 lists: F-own (FN1:25, V3X README:164,
GTL3 LEDGER:94) is withdrawn as a statement about the moving Sun; F-cos (QX5 iter c:5, NA1:52-53, ARA3 FROZEN:96-97,
XFI1 FROZEN:62) becomes "the falling frame locally"; F-gal (AC15:18, H5 FROZEN:63, MVS1 FROZEN:39, JDB1:77) becomes
the stated convention. With rule 6's static halo it is consistent: at linear order a halo static in the host frame
requires the clock at rest there (KFR1 L2), so rule 6 and the convention say the same thing. With the wide-binary
sealed prediction it is consistent: binaries move at about 247 km/s through the host's clock, so V3S-MOVE (gamma_r
= 1) is the branch; V3S-REST (8.1e-6) and V3S-MOVE are both Newtonian against the band, the sealed file is not edited
and the DR4 label is unaffected.

**What it creates.** S3 (every hosted satellite moves through the host's clock and carries no static halo of its own,
ungraded), S4 (Pal 4 outside R_3), and the attribution in S5 (at P9 the standing host clock is held by rule 6 against
the action). It also moves G1's and G3's deciding numbers from exact analytic values to MS3's mu_K = 0 brackets.

**Gate words under it** (rows the frame touches; every other row's word rests on d1 or on no frame):

| row | canonical | alt | deciding number under the convention |
|---|---|---|---|
| G1 | PASSES | PASSES | moving Sun, Cassini <= 0.063 (a canonical cell; alt <= 0.063), mu_K = 0; P9 linear wake 1.6e-6 / 1.9e-6 of Park (MVS2) |
| G2 | FAILS | FAILS | V3S-MOVE, gamma_r = 1 |
| G3 | PASSES | PASSES | gamma - 1 = 0 at O(GM) (frame-free); Mars <= 0.617 (alt cell; canonical <= 0.617), mu_K = 0, under the primary reading. Hybrid reading beside: [3e-5, 43] / [4e-5, 49], straddles the line (would read NOT DECIDED if the owner graded G3 in it) |
| G5 | PASSES | PASSES | moving source: GR metric, Psi = Phi (G9P1 T1) |
| G6 | PASSES | PASSES | no boost (sigma excess <= 4.4e-4, MVS1; conservative per MVS2 S1); L* floor not implied; Pal 4's frame is not the Milky Way's |
| G9 | PASSES | PASSES | alpha1 = alpha2 = 0 for any w |
| G12 | PASSES | PASSES | unchanged (d1 is its premise) |

No gate word changes on either footing under the record's primary reading. One would change only if G3 were graded in
the hybrid reading, which the record does not state as a reading.

**Reading for adopting.** The convention writes down what the action gives exactly (no vorticity, no co-rotation, C1)
and at linear order (a moving body carries no hedgehog; a static halo needs the clock at rest in the host), withdraws
an assertion (FN1:25) that no stationary host clock allows, aligns the frame statements with rule 6's own premise,
and changes no gate word. The table already prints the moving-Sun numbers beside G1 and G3; the convention only says
which ones apply.

**Reading against.** It replaces G1's and G3's exact deciding numbers with MS3's upper bracket ends, whose PASS "rests
on the frozen time-spread classes ... not on a converged extrapolation" (MS3:67), computed at mu_K = 0 (not the
adopted P9), V 220 km/s (not about 247) and L* 21.68-24.6 pc (not 25). The frame it fixes is not the action's choice:
at P9 the standing host clock is held by rule 6 against the action's dust limit (S5), so the convention elevates a
rule-held layout into a frame statement. Read literally it reaches every hosted satellite and dwarf inside 99 kpc and
removes their own static halo at linear order, a consequence nobody has graded (S3). And the F-own it withdraws is
contradicted only given a stationary host or for a falling clock beyond 36-72 Myr (S1), not by the action in general.

## 5. For the owner: the text I would recommend if a convention is adopted

> **Frame convention (form B).** "The clock is one time function: single-valued and timelike everywhere. Its flow has
> no vorticity, and around a stationary, axisymmetric system it has no azimuthal velocity beyond frame dragging, so a
> standing clock cannot co-rotate. Inside the third caustic R_3 of a slow system the clock is at rest in that
> system's frame: rule 6 places it there (at linear order a static halo requires it; at P9 the action alone does not
> hold it). A body with no R_3 of its own and no extended halo, inside a host's R_3 (the Sun, the planets, a wide
> binary, a globular cluster inside the host's R_3), moves through the host's clock at its velocity relative to the
> host (the Sun: about 247 km/s, MWD1). Beyond its accretion radius 2GM/w^2 (0.029 AU for the Sun) such a body
> carries no static hedgehog at linear order. The record's static solutions are the field of a body at rest in the
> clock, not of a moving one. Where the clock falls freely it moves with the local linear bulk flow of matter, to
> (k/mu_K)^2 at P9; on cosmic average that is the cosmic frame. Not decided: a captured core inside R_A, whether the
> clock shocks, and hosted systems with an extended halo of their own (satellite galaxies inside a host's R_3), which
> are NOT GRADED."

**Rows and numbers it touches (no word changes under the primary reading):**
- **G1.** Add as the deciding number for the moving Sun: Cassini <= 0.063 of Park's line (MS3 upper bracket, q_B,
  canonical L* 21.68 pc, V 220 km/s, mu_K = 0; rung means <= 0.031), beside the at-rest 3.6e-8, and the P9 linear wake
  1.6e-6 / 1.9e-6 of Park. Margin 15.9 (bracket), 32.6 (rung means).
- **G2.** Branch V3S-MOVE (gamma_r = 1). FAILS.
- **G3.** Mars <= 0.617 of 1.4e-15 m/s^2 (MS3 upper bracket, q_B, alt L* 24.6 pc, V 220 km/s, mu_K = 0; rung means
  <= 0.078; q reading 1.2e-3) replaces the at-rest 0.173 (24 pc) as the moving Sun's number; gamma - 1 unchanged.
  Beside it, named: "hybrid reading (rule 6 layout, mu_K dynamics): [3e-5, 43] canonical, [4e-5, 49] alt, not solved".
  Margin 1.62 (bracket), 12.8 (rung means).
- **G6.** No boost (<= 4.4e-4); the L* floor 21.68 / 22.85 pc no longer follows from G6; L* 25 pc rests on the P9
  decision; Pal 4 outside R_3.
- **G9.** alpha1 = alpha2 = 0 unchanged; the solar-spin alpha2 bound read at the Sun's speed through the host's clock,
  (369/247.3)^2 = 2.23 looser.
- **G12.** Unchanged.
- **Outside the table (information):** FN1 decision:25 withdrawn; QX5 iter c FROZEN:5, NA1 FROZEN:52-53, ARA3 FROZEN:96-97
  and XFI1 FROZEN:62 read "the local falling frame"; X15 FROZEN:73 and G9P1 RESULT:32-33 "the host's frame".

## Files

`FROZEN_CRITERIA.md` (dc2ecbe789), `DEPARTURES.md`, `kfr2_check.py`, `kfr2.out` / `kfr2.json`, twins
`kfr2_TWIN_T1..T7.out` / `.json`, `REVIEW.md`.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
