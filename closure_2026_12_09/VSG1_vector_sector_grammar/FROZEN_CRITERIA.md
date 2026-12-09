# VSG1 FROZEN CRITERIA: the vector sectors ASG1 left NOT EVALUATED (TeVeS and AeST), with the gates as fitness

> Committed ALONE, before any script, any run and any number of this lane. Changes after this commit go in an
> append-only `DEPARTURES.md`, each entry committed alone before it is used, saying which numbers had been seen.
>
> **Every output of this lane carries these lines:** a null applies only to this grammar, these grids and these
> graders. A member that reads well is a member of a grammar, not a theory. kappa = 1/2 and 5.41 FITTED. a0 = c H0 /
> 5.79 on both footings (canonical 9.3603e-11, alt 1.1312e-10 m s^-2), never pooled. Form B, rule 6 and P9 stay
> ADOPTED. Adopts nothing; changes no gate word (that is Carl's decision). No network fetch of any kind.

Lane folder F = `closure_2026_12_09/VSG1_vector_sector_grammar/`. Lane id checked free 2026-12-09 (`ls closure_2026_12_09/`,
`git log --all`, grep of every `*.md`: no VSG1). Opened on Carl's words in chat 2026-12-09, "Yes, start it", answering a
proposal for a lane on the sectors ASG1 left NOT EVALUATED.

## 0. Question, and what is already on the record (not blind)

ASG1 (`closure_2026_12_09/ASG1_action_grammar_search/`, criteria 3310282055, result ee226245e8) enumerated 37.5M actions
per footing. Nothing beat form B (10 / 5 / 2 / 0). It left open: (1) the VECTOR sectors of D (TeVeS) and A (AeST), which it
graded only through the scalar reduction and c_T (all of D died at c_T, |dv/c| = 1.81e-6; A read G8 NOT GRADED and G9
FAILS by ARA1 row A6); (2) no covariant writing of a length screen outside carrier Q.

VSG1 asks: once the vector field's own dynamics are kept, does any member of a declared grammar (a) reproduce the law
nu = 1/2 + sqrt(1/4 + 1/y) in the static weak field (FRZ1 section 1; the law from the record, NOT McGaugh's exponential),
(b) stay healthy (criterion B, c_T = 1), and (c) read a better gate tally than form B, in particular G2 jointly with G1,
G6 and G14?

Read before writing, and used as graders (not re-derived; every AeST equation is the record's transcription of
Skordis & Zlosnik 2021, "external input, not verified on disk", as those lanes say):
- **C1** (`covariant_push_2026_10_22/C1_aest_embedding`): AeST's quasi-static limit is AQUAL with mu = x/(1+x) exactly
  for the capped F at lambda_s -> infinity and curl length -> 0; small-Y coefficient 2 lambda_s / (3 (1 + lambda_s) a0);
  the aether must twist; the capped F's health is OPEN; mass term m^2 = K2 Q0^2 / (2 - K_B).
- **C3** (`covariant_push_2026_10_22/C3_scale_map`): AeST's scales. Mass term: Newtonian pull GM (cos mu r + mu r sin mu r)
  / r^2 (Helmholtz sign, oscillating), deep-MOND fractional correction -(mu^2 r^3 / r_M)(ln(r/r0)/3 - 1/9); curl length
  L_F >= sqrt(2) / (c_s mu) >= 1.41 Mpc if c_s <= c; lambda_s renormalises G and has no length. **Theorem K3: no
  AeST-class term gives a small-scale screen; the length screen needs the extra term -beta_L [div(q grad phi)]^2,
  beta_L = (2 - K_B) L*^2 / 2 (K4), outside AeST's class.** Pure AeST's planets fail (u -> a0 near the Sun, 6.7e4 x Mars).
- **CQ5** (`cq_lanes_2026_11_04/CQ5_aest_switched_stiffness`): the switched beta_L graft on AeST. Cassini and planets
  pass, FRW background unchanged, c_T = c; **health FAILS (I1: v4 ill-posed wherever the aether twists; the twist is
  forced off symmetry)**; static-branch alpha1 -> -4 K_B at J_eff -> infinity, alpha2 not computed.
- **AS3** (`rebuild_2026_10_22/AS3_ppn_and_khronon_scalar`, part 1): AeST with c2 = 0 has a conserved charge transported
  with ZERO sound speed. A source moving through the aether leaves its charge behind: the moving solution is linear GR,
  alpha1 = alpha2 = 0 exactly, and moving systems lose the law. With a spin-0 speed s0 and v < s0 the static branch
  holds: alpha1 = -4 (2 + K_B J) / (1 + J) (exact; -22/5 at K_B = 1/5, J = 1; -4 K_B at J -> infinity). Capture radius
  GM/w^2. The aether's rest frame is not fixed by the action; the exact moving branch has a geodesic aether.
- **C2 / C7** (`covariant_push_2026_10_22/C2_aest_cosmology`, `C7_aest_class`): AeST's dust density is a FITTED initial
  datum I0; Y = 0 on FRW at orders 0 and 1, so a0 and the F(Y) sector (hence lambda_s) are absent from linear cosmology.
  **Every BBN-compatible small-K_B configuration tested (K_B in {0.01, 0.05, 0.078}, lambda_c = 0) runs away at linear
  order (P(k) / P_LCDM 1e2-1e41).** K_B = 0.5 at the physical g = 1 - K_B/2: Delta chi2 +118.7, H0 55.6. BBN: K_B < 0.078
  if G_N = G_qs (OPEN).
- **TCM1** (`closure_2026_11_28/TCM1_tensor_cone_matched`): a shear term matching the tensor cone to the photon cone
  (M-c) makes c_T = c_gamma an identity and keeps lensing = dynamics = the law (CANDIDATE); its tensor constraints, the
  new field's kinetic term and its PPN are NOT EVALUABLE / not computed. Its M-a1 (everything on one disformal metric)
  does not lens: the conformal branch, 1.3-1.5 dex off KiDS.
- **ARA1** (`closure_2026_12_03/ARA1_arm_a_relativistic_inventory`): "the record's own analysis of the AeST vector sector
  finds the Solar-System quadrupole and the wide-binary boost locked together".
- **JGS1** (`closure_2026_12_08/JGS1_joint_gate_search`): the class words per length, and the G2 graders: seven DR4 bins
  (chi2 against 14.067 = chi2 isf(0.05, 7)) and the pooled S4 / EXT band (canonical 1.1614-1.1814, alt 1.1917-1.2267);
  G2R PASSES only if chi2 <= 14.067 and S4 and EXT both in the band. The bare law reads chi2 48.83 / 84.54, S4 1.1469 /
  1.2069; every pair screened reads 27.67, S4 0.9925 / 1.0131. No single step length passes (best chi2 20.70 at k16).

**What is new here:** (1) the record's vector-sector pieces, scattered over C1, C3, CQ5, AS3, C2, C7 and TCM1, are put on
ASG1's axes and pushed through ASG1's funnel and gate card as one grammar per footing, so that their combinations get a
word (in ASG1 they read NOT EVALUATED). (2) The one thing a vector field adds that a scalar does not is a preferred
frame, and with it a **key on the system's velocity through the aether** (AS3's charge transport; a finite spin-0 speed
s0). A velocity key acts on a whole bound system. Local wide binaries and the Sun share one bulk motion to within the
local dispersion, so such a key can only change the binaries' boost **independently of separation**: a kept fraction f
of pairs (the rest Newtonian) and an amplitude E on the boost. Part G grades every such change through JGS1's own G2
graders, which no lane has done.

**By-hand guess, written before any code:** NO MEMBER BEATS FORM B IN THIS GRAMMAR on both footings, with no tie (every A
and D member carries G8 NOT GRADED or FAILS, because no AeST or TeVeS health reads PASSES on the record). Part G: no
(f, E, L) passes G2R. A separation-independent change cannot fix the bins' shape, and the band sits above the bare law's
S4 on canonical, so diluting cannot reach it. The optimistic ceiling (NOT GRADED read as PASSES) could reach 11 / 4 / 2
for the zero-speed AeST branch with the AeST dust (by deletion: no imposed layout). It would rest on three open rows:
the frame, the zero-speed health, and C7 at untested K_B.

## 1. The grammar (frozen)

### Part V: the vector-sector carriers

**Carrier A (AeST, SZ21 Eq. 5 as transcribed; aether c1 = K_B, c3 = -K_B, c13 = 0; the law's capped F of C1).**

| axis | values | count |
|---|---|---|
| K_B | 1e-6, 2.5e-5, 1e-4, 1e-3, 0.01, 0.05, 0.078, 0.2, 0.5 | 9 |
| lambda_s | 10, 1e2, 1e3, 1e4, infinity | 5 |
| mass length 1/mu | 0.1, 1, 3, 10, 30, 100, 300, 1000 Mpc, infinity | 9 |
| charge branch B | static (s0 above every source speed); zero-speed (c2 = 0, AS3); transonic (finite s0 between the binaries' and the Sun's speeds) | 3 |
| aether rest frame Fr | CMB (galaxies move through it); host (each galaxy at rest in it: POSTULATED, not derived) | 2 |
| curl length L_F | physical (>= 1.41 Mpc, c_s <= c); short (<= 90 pc, needs c_s >= 1.6e4 c, C3) | 2 |
| length screen (beta_L graft, switched, C3 K4 / CQ5) | none; L* at each of JGS1's 80 lengths (k0-k76, 21.68 pc, 22.85 pc, 25 pc) | 81 |
| cold sector X | none; rules 5 + 6 imposed with share 5.41 (form B's); AeST dust (I0 FITTED to the share; its galaxy-scale response is the quasi-static mass term) | 3 |

Members: 9 x 5 x 9 x 3 x 2 x 2 x 81 x 3 = 3,542,940 per footing.

**Carrier D (TeVeS family: scalar + unit vector, Bekenstein's disformal matter metric).**

| axis | values | count |
|---|---|---|
| disformal fraction delta (share of the light cone and of the lensing carried by the disformal term; TeVeS delta = 1, conformal delta = 0) | 1, 1e-3, 1e-6, 1e-9, 5e-10, 0 | 6 |
| cone match (TCM1's M-c shear term) | off; on | 2 |
| vector coupling K | 0.01, 0.1 | 2 |
| F, kinetic function (ASG1's five) | simple, standard, exp, deep, flipped | 5 |
| E, timelike extension (ASG1's three) | even, odd, Newtonian branch | 3 |
| screen | none; Lstep at JGS1's 80 lengths | 81 |
| cold sector X (ASG1's three) | none; rules; action-only (ASG1's X6 lower bound) | 3 |

Members: 6 x 2 x 2 x 5 x 3 x 81 x 3 = 87,480 per footing. (ASG1's sign mutant s = -1 is not repeated: it always dies at
(i).)

### Part G: separation-independent keys on G2

Per-pair boost gamma_pair = 1 + E (gamma_PQ - 1) for a kept pair and 1 for a dropped pair, where gamma_PQ is JGS1's
per-pair law boost (GPQ) and a pair is kept with probability f, independently of separation (seeded mask, seed 20261209;
the expectation form 1 + f E (gamma_PQ - 1) is printed beside). Optionally combined with a step length L (pairs with
r3d < L read 1, as JGS1's gam_L).
- f in {0, 0.05, ..., 1} (21); E in {0, 0.5, 1, 1.1, 1.2, 1.3, 1.5, 1.75, 2, 2.5, 3} (11); L in {0, k0, k4, k8, k12,
  k16, k20, k24, k28, k32, 25pc} (11): 2,541 points per footing.
- Graded with JGS1's bins template and chi2 (exec'd from pinned source as JGS1 does). S4 and EXT (JGS1's pooled fits,
  costly) are computed only at points with chi2 <= 14.067; elsewhere G2R FAILS on the chi2 alone.

**Mapping from the vector branches to (f, E), stated before any number:**
- static branch, no motion effect: f = 1, E = 1 (the bare law).
- zero-speed branch: every pair moves through the aether in either frame (w >= ~200 km/s in the host frame, ~370 km/s in
  the CMB frame; capture radius GM/w^2 <= 0.05 AU << separations) -> f = 0. The Sun likewise loses its charge.
- subsonic motion with finite s0 (Prandtl-Glauert stretch of the scalar's operator along w): E >= 1 for pairs and the
  Sun alike. The exact E(M) is not derived here; Part G grades every E on the grid instead.
- transonic s0 (Sun supersonic, some pairs subsonic): f = the subsonic fraction. The Sun's near-sonic Mach cone field
  is not solved on the record, so G1 for such members is NOT GRADED.

## 2. The funnel (per footing; a member stops at the first filter it fails)

**(i) Static weak-field limit reproduces the law.** ASG1's test set: Plummer spheres 1e7-1e11 Msun, 40 radii 0.3-100 kpc,
no external field. **Line |g / g_law - 1| <= 1e-3 at every test point.**
- A, lambda_s: the law at a0_eff = a0 (1 + 1/lambda_s). This is C1's deep coefficient lambda_s / (1 + lambda_s); the
  Newtonian-regime G renormalisation is absorbed in the measured G. Stated approximation.
- A, mass term (r0 = 1/mu, Phi's zero at the mass length, stated choice of C3's gauge):
  delta_mu = w_N (mu r)^2 / 2 + (1 - w_N) (mu^2 r^3 / r_M) |ln(mu r) / 3 + 1/9|, where w_N = g_N / g_law (regime weight,
  stated approximation) and r_M = sqrt(G M_b / a0). Infinite 1/mu gives 0.
- A, zero-speed branch in the CMB frame: galaxies move through the aether (test galaxies at w in {100, 300, 600} km/s,
  stated as the order of galaxy peculiar velocities, not a data read). AS3: a moving source loses its charge, so the
  member's g = g_N and it stops. In the host frame, galaxies are at rest and keep the law.
- A, transonic branch in the CMB frame: s0 < w_Sun = 369 km/s (AS3's CMB speed) puts the 300 and 600 km/s test
  galaxies above s0, so they are treated as zero-speed and stop. Host frame: kept.
- A, X AeST dust: its galaxy-scale clustering is the mass term already counted; no further mass. A, X none: the law
  holds without a cold share (AeST's law is the scalar's, not a clock charge), so (i) passes and G14 FAILS.
- A, beta_L graft at L*: the law outside L*, Newtonian inside; at the test radii (>= 0.3 kpc > 272.63 pc) it is the law.
- D: ASG1's law_dev for its carrier type (K/D/A), at the member's F, sign +1, key and X, exec'd from ASG1's pinned
  source.

**(ii) Health, criterion B (H1 no ghost, H2 no gradient instability, H3 bounded); criterion A (subluminal) and
Cherenkov printed beside, never a kill.**
- A, beta_L graft: FAILS (CQ5 / I1, read).
- A, no graft: passes PROVISIONALLY. The capped F's health is OPEN (C1); the zero-speed branch's double zero root (AS3)
  is not graded; transonic s0 < c is subluminal (Cherenkov beside, PROVISIONAL bound from memory as AEK1 / TCM1 quote
  it); short L_F needs c_s >= 1.6e4 c (criterion A fails beside).
- D: the kinetic part through ASG1's PA6 code (H1 to H3 over F and E; the even extension is an FRW ghost). The vector
  part is not on the record, so a member that passes reads PROVISIONAL.
- A member that passes only provisionally can never read better than NOT GRADED on G8.

**(iii) GW speed, line |c_T/c - 1| <= 1e-15.**
- A: c13 = 0 exactly (Maxwell aether), so 0.
- D, cone-matched: 0 (TCM1 identity).
- D, otherwise: |dv/c| = 2 delta phi_s, with ASG1's phi_s (2 x phi_s = 1.81e-6 at delta = 1). This passes only at
  delta <= 5.5e-10.

**(iv) Gate card**, from the record's graders.

| row | carrier A | carrier D |
|---|---|---|
| G0 | G0a PASSES (Eq. 5 + C1's F, or the graft term) unless Fr = host (frame POSTULATED -> NOT GRADED); G0b FAILS if X = rules, else PASSES (X AeST dust is labelled "by deletion"); G0 = worst | G0a PASSES for key none, NOT GRADED for Lstep (no covariant writing outside Q on record); G0b as A |
| G1, G2 (R; N beside), G3, G6, G10a | graft at L*: JGS1 class words at L*. No graft, static or transonic-subsonic Sun: JGS1 label "0" words (G1, G2R, G3, G6 FAIL; G10a PASSES); short L_F: G1, G2 NOT GRADED (curl-free EFE sector not solved). Zero-speed, host frame: the Sun, the binaries and Pal 4 move, so they are GR. G1, G3, G6 PASS; G2 is Part G at f = 0 (G2R FAILS by JGS1's all-screened row, chi2 27.67); G10a PASSES. Transonic: G1, G3, G6 NOT GRADED (near-sonic cone and Pal 4's speed are off record); G2 = Part G's best word over f in (0, 1) at L = 0, E = 1 | JGS1 class words at the Lstep label, or label "0" for key none |
| G4 | (iii) | (iii) |
| G5 | PASSES (one metric; lensing = dynamics) | PASSES at delta = 1 or with the cone match; FAILS at delta <= 1e-3 (conformal branch, TCM1 M-a1) |
| G7 | PASSES | PASSES |
| G8 | (ii)'s word | (ii)'s word |
| G9 | zero-speed: PASSES (alpha1 = alpha2 = 0, AS3 exact; Jeans correction <= 4.5e-10). Static or transonic: alpha1 = -4 K_B (J_eff -> infinity at the Sun, where the capped F's J' diverges); FAILS if 4 K_B > 1e-4, else NOT GRADED (alpha2 not computed) | NOT GRADED (TeVeS alpha1, alpha2 not on record) |
| G10 | worst(G10a, G10c FAILS) | same |
| G11, G13 | FAILS (pinned by the law and the layout; with X AeST dust no cold mass sits in clusters below 1/mu) | FAILS |
| G12 | PASSES if (i) passes and every screen length <= 272.63 pc (the mass length and L_F are not screens) | same |
| G14 | X none FAILS; rules PASSES (share 5.41 FITTED, CJ1); AeST dust: FAILS for K_B in {0.01, 0.05, 0.078, 0.5} (C7). lambda_s does not enter linear FRW (C2 K1), so this holds at every lambda_s. NOT GRADED for K_B in {1e-6, 2.5e-5, 1e-4, 1e-3, 0.2} (not run) | ASG1's: none FAILS, else PASSES |
| G15 | NOT DECIDED | NOT DECIDED |
| G16 | NOT DECIDED if every screen length <= 272.63 pc, else NOT GRADED | same |

A parent row FAILS if any sub-row FAILS. Tally = (PASSES, FAILS, NOT DECIDED, NOT GRADED) over the seventeen rows.

## 3. Words (per footing, never pooled)

- **BEATS FORM B:** some member reads PASSES >= 11, FAILS <= 5, NOT GRADED = 0. "(by deletion)" is printed if the extra
  pass comes only from dropping an imposed rule; "(by addition)" otherwise.
- **TIES:** no member beats, and some member other than form B reads exactly 10 / 5 / 2 / 0.
- **NO MEMBER BEATS FORM B IN THIS GRAMMAR:** otherwise.
- Per sector (A, D, Part G), the same words, or **NOT EVALUABLE** with the reason if its controls fail.
- Part G's word: **G2R PASSES FOR SOME KEY** (list the points) or **NO SEPARATION-INDEPENDENT KEY PASSES G2R**.
- Printed as information, labelled post hoc: the optimistic ceiling per carrier (NOT GRADED read as PASSES) with the
  member(s) that reach it and the rows they rest on.

## 4. Controls (all must pass, else the lane word is NOT EVALUABLE and the reading is printed beside)

- **K0-formB:** ASG1's own card (exec'd from pinned source) gives the planted form B FRZ1's seventeen words, 10 / 5 / 2 / 0,
  both footings.
- **K0-Dkill:** ASG1's gw_dev("D") = 1.81e-6 (relative 1e-2 of the printed 1.81e-6). VSG1's D at delta = 1 without the
  cone match stops at (iii) with the same number.
- **K-C3:** the mass term's Newtonian extra pull GM mu^2 / 2 for the Sun at L_eq = sqrt(2)/mu = 1.41 Mpc equals C3's
  7.0e-26 m/s^2 (relative 0.02).
- **K-AS3:** alpha1 = -4 (2 + K_B J)/(1 + J) gives -22/5 at K_B = 1/5, J = 1 and -4 K_B as J -> infinity (exact
  rationals).
- **K-G2:** Part G reproduces JGS1's K0s, with |d chi2| <= 0.01:
  - (f, E, L) = (1, 1, 0) gives 48.83 / 84.54;
  - f = 0 gives 27.67;
  - E = 0 gives 27.67;
  - (1, 1, 25pc) gives 27.67.
- **MUTATE** (`--mutate`):
  - ASG1's inverted Lstep must make K0-formB fail;
  - the mass-term sign flipped (Yukawa, -GM mu^2 / 2) must make K-C3 fail;
  - Part G with gamma_PQ replaced by 2 - gamma_PQ must make K-G2's bare row fail.
  - All three must bite.
- **Lean:**
  - `VSG1.lean` certifies, per footing: the best tallies, that no stored group beats, the funnel sums, Part G's minimum
    chi2 against 14.067, and the words (exit 0).
  - `VSG1_MUTATE.lean`, with one group planted at 11 / 4 / 2 / 0, must fail (exit 1).

## 5. Compute

One process, `nice -n 17`, `caffeinate -i`, OMP_NUM_THREADS = 1, peak RSS line 3.5 GB (JGS1's bins setup peaks near
3 GB). Checkpoint on SIGTERM. Watchdog: pause if free disk < (free at start - 5 GB), as ASG1's D2, or swap grows by more
than 2 GB over its start value. Logged at start. No 1024^3 run is live (other lanes' small processes are). Wall budget
3 h. Outputs under F; nothing large committed; logs grepped for home paths and usernames before any commit.

## 6. Rules

Adopts nothing; changes no gate word. Verify a fail as hard as a win. No network fetch. "Carl's", never "owner".
Commits with explicit paths only; no history rewrite. Information for Carl's decision only.
