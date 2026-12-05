# MVS2 REVIEW: an independent, hostile review of MVS1 (moving sources at P9)

2026-12-04. Criteria `FROZEN_CRITERIA.md` (3980ced94b), committed alone first. Departures D1-D2 (`DEPARTURES.md`:
a supply bug in my own code and a breach of the memory line in the first run, both fixed before any word; two drag
lines added to C6). Script `mvs2_check.py` -> `mvs2.out` / `mvs2.json`; twins `mvs2_TWIN_C1..C5.*`; first run
`run1/`. Under review: MVS1 as on origin/main 7d05041a8f (local e6e9c4d0ea, the folder identical). Information only:
this lane changes no word in any table and adopts nothing. kappa = 1/2 and 5.41 FITTED. Footings never pooled
(canonical a0 = 9.36e-11, alt 1.13e-10 m/s^2). Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field
component, never a particle.

## Words per claim

| # | claim (short) | word | canonical / alt where they differ |
|---|---|---|---|
| 1 | every deciding number static, none at P9 | **STANDS WITH LIMITS** | same |
| 2 | fluid reduction; abeam 2/(1 + sqrt(1 - Mach^2)), 2/Mach^2; cone; wake 4 pi G M rho T / u^2 | **STANDS WITH LIMITS** | same |
| 3 | Mach 276 / 257 (mu_K = 0), 4.7e6 / 4.4e6 (P9) | **STANDS** | 275.5 / 256.9; 4.675e6 / 4.360e6 |
| 4 | G1 wake Q_eff 8.5e-33 / 9.8e-33 (46 / 62 x), core <= 5.1e-3 / 5.9e-3; PASSES stays | **STANDS WITH LIMITS** | 8.50e-33 / 9.77e-33; 45.7 / 61.8 x |
| 5 | G6: no boost when moving; floor no longer follows; G1, G2, G3 import it | **STANDS WITH LIMITS** | same |
| 6 | G3 / G9 core: supply-limited, 8.0e21 / 9.2e21 kg; 7.3e3 / 8.4e3 (monopole), 43 / 49 (l >= 2), 380 / 440 (alpha2); Jupiter 3.2 x | arithmetic **STANDS**; as a statement about what reaches Mars and the alpha2 bound, **STANDS WITH LIMITS** (the l >= 2 and alpha2 numbers are a fully-lopsided upper bound, the monopole is absorbed in the fitted solar mass); the Jupiter comparison **DOES NOT STAND** (a co-moving monopole set against a Sun-directed line) | 7.96e21 / 9.15e21 kg; 7.30e3 / 8.39e3; 42.6 / 49.0; 384 / 442; Jupiter 2.05e19 kg, 3.23 x (footing-free) |
| 7 | G2 MOTION NOT TESTED; FAILS moves only if gamma_v - 1 rises about 2e4-fold | **STANDS** | 1.99e4 / 2.37e4 |
| 8 | the record does not decide the operator inside R_3 nor the Sun's frame; rule-held changes nothing | **STANDS WITH LIMITS** (the record is not silent: see section 3) | same |

No claim's word changes any MVS1 row word under MVS1's own frozen rules. Three findings change what a reader would take
from MVS1's RESULT.md (MUST FIX below).

## 1. My numbers beside MVS1's

| quantity | MVS1 | MVS2 (own route) | check |
|---|---|---|---|
| L2 with moving source = fluid form; pole rho(k^2/chi - K) | residual 0 (LU solve of KSC1's Hermitian matrix) | residual 0 (my Euler-Lagrange equations of KSC1's L2rec in real space, then a plane wave) | C1 PASS |
| abeam factor, Mach 0.6 | 1.1111 (Fourier closed form) | 1.111111 (heterogeneous-ellipsoid force formula; Mach 0 gives 0.500000) | C2 PASS |
| abeam factor, Mach 3 / 1.5 | 0.2222 / (n.a.) | 0.222228 / 0.889000 (cone with ring potentials, elliptic integrals) | C2 PASS (2e-5, 1e-4) |
| Mach, Sun at 229.8 km/s, mu_K = 0 (L* 24 pc) | 276 / 257 | 275.5 / 256.9 (264.5 / 246.6 at L* 25 pc, the P9 decision's value) | C3 PASS |
| Mach at P9 | 4.7e6 / 4.4e6 | 4.675e6 / 4.360e6 (L*-free) | C3 PASS |
| G alpha = 4 pi G (GM) rho0 / u^2 | n.a. | 6.38e-21 / 7.33e-21 m/s^2 | |
| wake Q_eff at Saturn | 8.5e-33 / 9.8e-33 (quadrature) | 8.496e-33 / 9.769e-33, closed form (5/4) sqrt(7/3) G alpha / s, independent of R_c and L_w | C4a PASS |
| wake max \|a_rel\| at 1-10 AU | 7.3e-19 / 8.4e-19 (Mars 5.2e-4 / 6.0e-4 of line) | = 2 G alpha / (1 degree): 7.31e-19 / 8.40e-19; 0.01-degree grid 2.4e-17 / 2.8e-17; planets' real geometry 3.13e-20 / 3.60e-20 (Mars **2.2e-5 / 2.6e-5** of line) | C4b DIAGNOSED: a grid artefact |
| core cap at P9 / at mu_K = 0 | 2.5e23 / 8.5e14 kg; ratio 2.9e8 | 2.462e23 (quadrature of AC15's Bernoulli bound the same to 1e-6) / 8.549e14; ratio 2.880e8 = 1 + gamma_L mu_K^2 / K | C5 PASS |
| HL supply, 4.57 Gyr | 8.0e21 / 9.2e21 kg | 7.958e21 / 9.150e21 | C5 PASS |
| monopole at Mars / line | 7.3e3 / 8.4e3 | 7.30e3 / 8.39e3 | C5 PASS |
| l >= 2 at Mars, fully lopsided at R_c = 2 R_A | 43 / 49 | 42.6 / 49.0 | C5 PASS |
| alpha2-equivalent / 2.4e-7 | 380 / 440 | 384 / 442 | C5 PASS |
| Jupiter's own core (F-own x op) | 2.0e19 kg, 3.2 x Mars's line | 2.054e19 kg (1.1e-8 of Jupiter's mass), 3.23 x | C5 PASS |
| hydrostatic core radius (my C6) | not computed | 0.032 / 0.034 AU = 6.9 / 7.4 R_sun (inside Mercury's orbit); sound crossing 8 / 9 h; ram / core pressure 3.3e-13 / 4.4e-13 | estimate |
| core l >= 2 at Mars, hydrostatic skin (my C6) | not computed | 1e-11 / 2e-11 of the line | estimate |
| drag on the Sun (ram on core; accreted momentum), over Mars's line | not computed | 4.1e-6 / 5.5e-6; 4.6e-6 / 5.2e-6 | estimate |
| solar mass growth from the core | "about 6e4 kg/s, 1e-18 per year" | 8.8e-19 / 1.0e-18 per year | estimate |

Twins: T-C1 (sign of mu_K^2 flipped) fails C1; T-C2 (1 - Mach for sqrt(1 - Mach^2), cone width 1/Mach) fails C2
(1.43 against 1.11); T-C3 (L* in kpc) fails C3 (Mach 0.28); T-C4 (u in km/s) fails C4a and C4b; T-C5 (u^2 for u^3)
fails C5 (1.8e27 kg). Each twin leaves every other check passing. Compute: one process, 10 s, 0.36 GB peak after D1.

## 2. My own estimate of the observable (non-monopole) effect at Mars, P9 with mu_K in the operator, Sun moving

Against Mars's line 1.4e-15 m/s^2, canonical / alt:

| bracket | assumptions | effect at Mars / line |
|---|---|---|
| **lower** | the khronon does not dissipate on the downstream axis (potential flow, no shock): no Hoyle-Lyttleton capture; what remains is the linear wake on the planets' real geometry (wind at ecliptic latitude 59.6 deg, inclinations <= 7 deg) and the focused ambient inside Mars's orbit | wake 2.2e-5 / 2.6e-5; the uniform ambient inside Mars's orbit, if counted as a monopole, 1.4e-4 / 1.6e-4 |
| **middle** | HL supply over 4.57 Gyr at the Sun's phantom (V3X's upper bracket); the core is a Sun-centred hydrostatic atmosphere with h = q / chi_inf (AC15 S1's equation of state); monopole absorbed in the fitted solar GM | wake 2.2e-5 / 2.6e-5, plus drag 4e-6 to 5e-6 each, plus the ram-pressure skin 1e-11; total about 3e-5 / 4e-5 |
| **upper** | MVS1's: the whole supplied core lopsided at 2 R_A, as l >= 2 | 42.6 / 49.0 (4.57 Gyr, Sun's phantom); 5.2 / 5.9 (box minimum 0.0055 / 0.0062, V3X FROZEN_CRITERIA:79); 2.1 / 2.5 (230 Myr); 0.26 / 0.30 (box minimum, 230 Myr) |

Why the middle bracket is the physical one if the medium shocks: at P9 the core's own sound speed is the local orbital
speed (q / chi_inf = GM / r), so it re-equilibrates in about 8 hours, and its pressure exceeds the wind's ram pressure
by 3e12. The record's own S1 (`action_search_2026_11_05/AC15_moving_sun_nonlinear/README.md:13-14`: "gamma q = c_gal^2
+ Phi_N + (V^2 - w^2)/2, with one constant for the whole flow") makes the charge at rest relative to the Sun a function
of r alone, i.e. spherical about the Sun; anisotropy needs flow (w != 0) inside the core, which lowers the density
below the cap. A core held lopsided at 2 R_A for 4.57 Gyr has no mechanism in either picture. The wind's turning over
a Galactic orbit changes the supply direction but not its rate (|u| is fixed on a circular orbit); a hydrostatic core
forgets the direction in hours, so the turning matters only for the upper bracket's lopsided reading. The upper
bracket stays a bound; it is not an estimate.

## 3. What the record says on the frame and on the operator inside R_3 (quoted; no reading chosen)

**The frame in which the khronon is at rest for the Sun.** Three statements, never reconciled for the adopted form:
- At rest, asserted: `finish_2026_11_04/FN1_action_call/OWNER_DECISION_2026-11-04_ADOPT_V3S_SCOPED.md:25` "Still
  asserted, not shown: ... the Sun is at rest in the khronon frame"; `rebuild_2026_10_22/V3X_v3s_close_undecided/README.md:164`
  "The Sun is at rest in the khronon frame (C6/C8). X15 says a moving Sun does not carry its hedgehog at β = 0.";
  `covariant_push_2026_10_22/V3_FULL_PICTURE.md:279` (A22's a_P "hold only for a Sun at rest in the khronon frame").
- Moving through the Galaxy's khronon: `action_search_2026_11_05/AC15_moving_sun_nonlinear/README.md:18` "The Sun
  moves hypersonically through its own Galactic khronon." (MS3, `closure_2026_11_06/MS3_moving_sun_light/README.md:87`,
  "PN order, mu_K = 0"); `rebuild_2026_10_22/X15_c1_preferred_frame/README.md:52` and `:190` ("The β = 0 moving Sun
  is not solved."); `closure_2026_12_04/JDB1_dust_band_at_p9_consequences/RESULT.md:77` "a star has no R_3 of its own
  in the Galaxy".
- The khronon frame is the cosmic frame: `closure_2026_11_06/QX5_cluster_terms/iter_c_khronon_velocity/FROZEN_CRITERIA.md:5`
  "The khronon frame u is the cosmic frame."; `closure_2026_11_07/NA1_fa1_last_doors/FROZEN_CRITERIA.md:52`
  "(= the cosmic frame"; `rebuild_2026_10_22/X15_c1_preferred_frame/FROZEN_CRITERIA.md:73` (bounds scale as (369/w)^2
  "If the local khronon frame is not the CMB frame").
- For G9 at linear order the frame does not matter:
  `closure_2026_12_04/G9P1_preferred_frame_gate_hypotheses/RESULT.md:119` "It needs no assumption that the Sun is at
  rest in the khronon frame (FN1:25)."

MVS1 carries F-own and F-R3 (Milky Way's clock) and prints 369 km/s beside; it does not name the third statement
(cosmic frame) as a reading. Its speeds cover it; no word moves.

**Whether the stiffness acts inside R_3, or rule 6 governs there.** The record names two readings and ranks them:
- Rule 6 governs, primary for the adopted form: `closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md:26-27`
  ("the cold component is the law's own halo, unscaled, inside the third caustic"); `:50` (rules 5 and 6 are "Rules,
  not solutions"); `closure_2026_12_03/OWNER_DECISION_2026-12-03d_ADOPT_P9_STIFFNESS.md:29-30` "With P9 the action's
  own stiffness does nothing in galaxies or the Solar System. **Rule 6 alone keeps the cold dark energy out of them.**";
  `closure_2026_12_03/STF1_stiffness_point_repair/RESULT.md:31` "rule 6 has to hold from the Solar System out to the
  third caustic", `:123` "Rule 6 overrides this in the adopted form. The supply of charge is not checked.", `:126`
  "Rule 6 overrides it."; `closure_2026_12_04/JDB1_dust_band_at_p9_consequences/RESULT.md:11` "With rule 6 (Case B,
  form B as adopted)", and `:80` "under rule 6 the band is switched off by rule" (rule 6 acting on a dynamical
  consequence of mu_K, the Jeans band, inside R_3).
- The action alone, printed beside, never the verdict: `closure_2026_12_03/STF1_stiffness_point_repair/FROZEN_CRITERIA.md:65`
  "ACTION_ONLY reading (printed beside, never the verdict)"; `closure_2026_12_02/RPS1_relativistic_parameter_search/FROZEN_CRITERIA.md:48`
  "rule 6 is not allowed to override where the action's own dust sits"; JDB1 Case A, `RESULT.md:95` "mu_K enters the
  Solar System as a physical wavenumber today", in which G3 already fails at rest (JDB1 RESULT.md:8-9: 6.97e-8 m/s^2,
  5.0e7 x Mars's bound; MVS1's own KA2c reproduces it).
- Not stated anywhere I found: whether mu_K acts in the khronon's operator for a **moving** source inside R_3 while
  rule 6 fixes the layout. MVS1's "op" cells are exactly that combination (static background and ambient from rule 6,
  dynamics from the action with mu_K): a third, hybrid reading. KSC1 grades at P9 with mu_K in V(k)
  (`closure_2026_12_04/KSC1_khronon_strong_coupling_scale/RESULT.md:8`, `:37-41`), but as information about a scale,
  not as a reading of rule 6.

## 4. Findings

### MUST FIX (changes what a reader takes from MVS1's RESULT.md; no frozen word changes)

- **M1 (reading).** `RESULT.md:22-27`, `:151-155` ("Two readings, at equal strength"): the "op" cells are a hybrid
  that the record does not state (rule 6 supplies the static Sun's hedgehog and the Galactic ambient; the action's
  mu_K supplies the dynamics). The record's own two readings are rule 6 overriding (primary; MVS1's "rule-held", which
  MVS1 prints only "beside, never graded") and ACTION_ONLY / Case A (beside), under which G3 fails with the Sun at rest
  (JDB1 5.0e7 x), so motion does not decide it. The same hybrid sits in F-own x op (`mvs1.py:367-401`: the planets'
  cores in the Sun's mu_K = 0 hedgehog at L* 24 pc, with the P9 cap) and in the ambient (`mvs1.py:334`: a uniform
  phantom that, with mu_K acting, is Jeans-unstable above 1,296 AU with a 20 Myr e-fold, JDB1 RESULT.md:43-46). The
  headline should name the op cells as this hybrid and say that under the record's primary reading no row changes and
  under its ACTION_ONLY reading G3 already fails at rest.
- **M2 (G3 / G9 core numbers).** `RESULT.md:22-27`, `:112-115`: "7.3e3 / 8.4e3 times Mars's line" counts a monopole
  that sits inside 0.032 / 0.034 AU (inside Mercury's orbit) and is degenerate with the fitted solar GM (growth 9e-19 /
  1e-18 per year); "43 / 49 times for the l >= 2 part" and "alpha2-equivalent 380 / 440" assume the whole core lopsided
  at 2 R_A for 4.57 Gyr, which the core's own hydrostatics (8-hour re-equilibration, pressure 3e12 x the ram) and the
  record's global Bernoulli (AC15 README:13-14) do not allow. Printed alone they read as an estimate; they are an upper
  bound. With the bracket of section 2 beside, the reader sees middle 3e-5 / 4e-5 of the line and upper 43 / 49 (5 / 6
  at the box minimum). The word MOTION NOT TESTED still follows from MVS1's frozen counting (FROZEN_CRITERIA.md:76-77,
  monopole counted); the numbers need the bracket.
- **M3 (Hoyle-Lyttleton as the supply).** `RESULT.md:24`, `FROZEN_CRITERIA.md:75`: HL capture needs dissipation on the
  downstream axis. A potential-flow khronon that does not shock captures nothing by focusing alone (the lower bracket).
  Whether the khronon shocks is itself open in the record (`action_search_2026_11_05/AC15_moving_sun_nonlinear/README.md:100`
  "the Euler-vs-potential shock conditions inside the column" not graded; G9P1 RESULT.md:112-115 "single-stream").
  "Limited only by supply" should read "bounded above by HL supply if the khronon shocks; zero capture if it does not".

### SHOULD FIX (misleading or unconverged; no word changes)

- **S1.** `RESULT.md:109-110`, `mvs1.py:269-283` (`keep` excludes only 1e-3 rad of a 1-degree grid): the wake's
  max |a_rel| "7.3e-19 / 8.4e-19 at 1-10 AU" is 2 G alpha / (1 degree), the line-mass field 1 degree from the
  downstream axis; it grows as the grid is refined (2.4e-17 at 0.01 degree). Over the planets' real geometry it is
  3.1e-20 / 3.6e-20 (Mars 2.2e-5 / 2.6e-5 of the line, not 5.2e-4 / 6.0e-4). The same max enters G2's wake
  gamma_v - 1 (4.9e-8 / 5.7e-8) and the globulars' 2.2e-4 (`mvs1.py:428-431`, `:451-455`): conservative, unconverged.
  Q_eff and the alpha2-equivalent (l = 2 projections) are unaffected (C4a).
- **S2.** `RESULT.md:10-14` (G1 CHANGED BY MOTION): the wake Q_eff is independent of mu_K (it depends on rho0 and u
  only) and is already inside the record's nonlinear mu_K = 0 moving Sun: AC15 README:34-37, Cassini column 1.6e-6 to
  2.5e-6 of Park's line = 0.9e-32 to 1.3e-32 s^-2, against MVS1's 0.85e-32 / 0.98e-32. What changed is the frame
  (F-own to F-R3), not P9; the "CHANGED" comes from the frozen rule order (ALREADY MOVING is applied to the free cell,
  not to the op cell). The core term "<= 5.1e-3 / 5.9e-3 of Park" is the lopsided bound of M2.
- **S3.** `RESULT.md:24`: the density 0.0447 / 0.0514 is V3X's upper bracket (`rebuild_2026_10_22/V3X_v3s_close_undecided/FROZEN_CRITERIA.md:79-80`);
  the box minimum gives 8.1 / 8.3 x less (9.8e20 / 1.1e21 kg). Print both.
- **S4.** `RESULT.md:26-27`, `:53` (Jupiter's core 3.2 x Mars's line; G1 F-own x op "Q_eff 0.44 of Park"): the core
  co-moves with Jupiter (1.1e-8 of its mass) and is part of Jupiter's fitted GM; set against Mars's line (an anomaly
  toward the Sun) or Park's solar quadrupole it is a category error. It also sits in the hybrid background of M1.
- **S5.** `RESULT.md:18-19` ("its L* floor ..., which G1, G2 and G3 import"): G2 imports it (CQ2 SEALED_PREDICTION.md
  V3S-REST "L★ floor 21.682 / 22.849 pc") and G3 quotes it (TABLE.md:42, "0.21 at 21.68 pc"); G1 is graded at 24 pc
  with a margin of 2.8e7 (TABLE.md:40). No word of G1, G2, G3 rests on the floor: G3 at rest needs L* >= 9.98 pc
  (TABLE.md:41 citing ARA6), G2 FAILS at any L* Mars allows, and the adopted L* is a decision
  (`closure_2026_11_07/FINAL_THEORY_2026_11_07.md:24` "L* >= 21.7 / 22.9 pc"; the P9 decision, line 17-18, lists
  "L* 25 pc"). Also: the reading that removes the floor (F-R3) removes the Sun's static hedgehog too, so G1 / G3's
  L*-dependence then runs through MS3's moving numbers (cap and q_B scale as Mach^2, i.e. L*^-2); MS3's worst cell
  (Mars 0.617 at L* 24.6 pc, MS3 README) would reach its line near 19 pc by that scaling (my arithmetic, an estimate).
  RESULT.md should say "no longer follows from G6 on that reading; no row word rests on it".
- **S6.** `mvs1.py:146`: Pal 4 at R_GC 104.05 kpc lies outside the Milky Way's R_3 (99.49 / 99.45 kpc, JDB1 RESULT.md
  75); its F-R3 frame is not "the enclosing R_3 system's". No word moves (Pal 14 alone gives the same word).

### NOTE

- **N1.** MVS1 uses L* = 24 pc; the P9 decision names 25 pc. Mach at mu_K = 0 then 264.5 / 246.6. No word moves.
- **N2.** "Exactly a self-gravitating barotropic fluid": exact in the algebra (C1). The compressibility chi(k) is
  constant to 1.2e-11 at P9 down to 1 pc; at mu_K = 0 it varies by 3.5e-3 at 1 pc (8e-14 at 1 AU): a fluid with a
  slightly scale-dependent equation of state there. Linear order only. "Abeam" is the perpendicular component.
- **N3.** G2's "validity ratio 2.0" uses each star's speed relative to the centre of mass, u_rel / 2; against the
  partner's field the speed is u_rel and the ratio 0.5 (KSC1's). Both exceed 0.1; the word is the same.
- **N4.** The alpha2-equivalent |a_2| / ((GM/r^2)(u/c)^2) is C8's convention, not the solar-spin observable behind
  2.4e-7. Carried as the record uses it.
- **N5.** For 230 Myr or the box minimum, the hydrostatic core of section 2 falls inside 0.5-2.6 R_sun, where the
  point-mass Sun is the wrong model; this changes none of the brackets' conclusions.

## 5. What a decisive calculation for G3 would be

The smallest computation that would turn "STATIC ONLY, MOTION NOT TESTED" into a number, in the hybrid op reading:

1. **Split the flow at the core.** Outside about 4 R_A the P9 medium is pressureless at Mach 4.7e6 / 4.4e6: the
   wake and the supply are analytic (C4, C5). Inside, the core is pressure-dominated (ram / core 3e-13), so the
   axisymmetric Euler problem there runs at modest Mach.
2. **Solve only the inner region**, with MS3's solver (`closure_2026_11_06/MS3_moving_sun_light/hydro_ms3.py`) and the
   P9 equation of state h = q / chi_inf, chi_inf = 1/gamma_L + mu_K^2 / K, on r from R_sun to about 4 R_A, with the
   wind's stagnation pressure and the HL inflow (or zero inflow) as the outer boundary, at frozen core masses 1e20,
   1e21, 1e22 kg instead of integrating 4.57 Gyr (the shape relaxes in hours; the mass is a slow parameter).
3. **Grade** with AC15's grader, monopole both counted and absorbed in GM_sun, plus the drag on the Sun and the
   alpha2-equivalent; the same for Jupiter's and Saturn's own cores in a background consistent with the chosen
   reading.
4. **The part no computation decides:** whether the khronon shocks (HL capture) or stays potential (no capture). That
   is a statement about the theory (AC15 README:100, G9P1 RESULT.md:112-115), and the answer should be carried as two
   readings.

**Cost (estimate).** MS3's ultra runs took 311 thousand steps and about 35,000 s each at Mach 234-490
(`MS3_moving_sun_light/README.md:19`). The inner-only solve needs no wind at Mach 1e6: on about 400 x 200 cells, with a
time step set by sqrt(GM/R_sun) at the inner edge, a relaxation over a few days of model time is of order 1e5 steps,
about an hour per core mass on one core; three masses, two inner boundaries and two footings make about 12 CPU-hours,
under 1 GB. The criteria, the known answers (a static hydrostatic core at w = 0 reproducing q = chi GM (1/r - 1/r_out);
MS3's mu_K = 0 numbers when chi_inf = 1/gamma_L) and a twin should be frozen first.

## 6. Proposed row text for the owner (this lane changes no word)

**G3 (PPN and the planetary anomaly).**
- If the inner-core solve gives the non-monopole effect at Mars <= 1e-2 of the line in the hybrid reading:
  "PASSES. At rest: gamma - 1 <= 9.8e-14 / 1.3e-13, Mars 0.173 at L* 24 pc. Moving Sun: mu_K = 0 (MS3) <= 0.617; P9
  with mu_K in the operator inside R_3 (a reading the record does not state), core <= X of the line with the monopole
  in the fitted solar mass. Under rule 6 as adopted (the record's primary reading) motion changes nothing."
- If it exceeds the line: "PASSES under rule 6 as adopted and with mu_K = 0 dynamics (MS3); FAILS by X in the hybrid
  reading (mu_K acting on a moving Sun inside R_3 while rule 6 fixes the layout); under the action alone (Case A) it
  fails at rest (JDB1, 5.0e7 x)."
- Until it is run: "PASSES. Motion at P9 NOT TESTED in the hybrid reading; bracket for the non-monopole effect at Mars
  3e-5 (hydrostatic core, if the khronon shocks) to 43 / 49 (fully lopsided core, upper bound), 2e-5 if it does not
  shock."

**G9 (preferred frame).**
- "PASSES. alpha1 = alpha2 = 0 at linear order for a moving source, independent of mu_K and of the Sun's frame (X15,
  G9P1). Nonlinear core at P9 in the hybrid reading: alpha2-equivalent <= 384 / 442 x the bound if fully lopsided (upper
  bound), about 1e-6 x or less if hydrostatic (from the skin and drag terms of section 2); not solved." With the
  inner-core solve, replace the bracket with its number, and say FAILS only in the hybrid reading if it exceeds the
  bound.

## Files

`FROZEN_CRITERIA.md` (3980ced94b), `DEPARTURES.md`, `mvs2_check.py`, `mvs2.out` / `mvs2.json` / `mvs2_time.txt`
(graded run), `mvs2_TWIN_C1..C5.out` / `.json` (twins), `run1/` (first run, D1).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
