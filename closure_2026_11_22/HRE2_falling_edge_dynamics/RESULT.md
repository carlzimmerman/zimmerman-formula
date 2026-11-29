# HRE2 RESULT: the falling edge (2026-11-22)

Scratch lane, untracked (commit freeze until Gaia DR4). Nothing committed or pushed. Nothing downloaded. No existing
file edited. PMX1 not touched. Criteria `FROZEN_CRITERIA.md`, sha256
d4fc6589a2b941ec927b4f4b5399d89ade0eac9d40cabaf27122bce5bbde0338, frozen 2026-11-23T03:53:36Z (UTC), after INVENTORY.md and
before any script or number. Not blind (disclosed). Amendments: A0 (code fix), A1 and A2 POST HOC. Cold dark energy is
a gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never
pooled. Every word is the same on both footings.

## 1. Words

| set-up | frozen word (canonical = alt) | POST HOC reading (A1; reported, not graded) |
|---|---|---|
| (A) isolated, reading (H) | **NOT EVALUABLE (KA-E)** in 12/12 cells. The energy drift before the first clip is 1.7e-3 to 9.9e-3, over the 1e-3 line | **COLLAPSES** to ACT2's solvability edge (s -> 1) at 0.41-0.79 Gyr, which is 0.030-0.057 t0. No stable core forms first |
| (B) with infall S_law | **NOT EVALUABLE** (KA-E 8-10 cells, step cap 2-4 cells) | **NOT STATIONARY; COLLAPSES**: s -> 1 at 0.07-0.17 Gyr. The edge pulls away from R_k. No steady edge radius exists |
| (U) reading O as written (argument only) | NOT EVALUABLE BEYOND THE SKIN FALL TIME | the charge feels no force. The clock flow in the skin falls onto the edge within 0.6-1.3 Myr, which is a caustic |
| KA-D (sympy) | PASS: the truncated functional's edge force = 4 pi R_e^2 W(P_X) = HRE1 E1(b) at N = 0; the edge speed does not depend on the shell size | |
| KA-S = MT-off (edge force off) | PASS: max \|r/r0 - 1\| = 1.1e-11 over t0, so the halo stays static (GLR1's law). **MT-off BITES** | |
| MT-2x (edge force doubled) | **BITES**: median t_c(2x)/t_c(1x) = 0.73 (canonical) / 0.75 (alt) | |
| MT-B0 (infall off in B) | gives A's word (as frozen: both NOT EVALUABLE; POST HOC: both collapse, B0 at 0.24-0.41 Gyr) | |
| KA-R (N 400 vs 200) | A: PASS (same word 5/6 and 6/6; t_se moves 1-7 %). B: **FAIL** (median t_c shift 17-19 %) | |
| KA-E | **FAIL** as frozen. POST HOC at a 4x finer step: drift 1.8e-4 to 3.4e-4; t_se moves 0.1-5 % (4 cells) | |

Hand estimates: COLLAPSES 70 %, t_c < 0.25 t0 65 %, solvability edge reached 55 %, edge speed 0.3-0.7 v_f 60 %,
(B) not stationary 85 %, KA-S 95 %, MT-2x near 0.7 70 %, no outlet 90 %. These came out as estimated, but only in the
POST HOC reading. Missed: KA-E (estimated 75 %) and KA-R for B (70 %). Because KA-E failed, every frozen physics word
is NOT EVALUABLE.

## 2. The force law (section 2 of the criteria; hre2_derive.out, every residual 0)

- Between switch events the held energy is H = KE + gravity + E_W, with E_W = Int W(P) dV over the region where P is
  not zero. A stiff exterior kills P within 0.11 pc. So E_W stops at the outermost held shell.
- Differentiating E_W gives the GLR1/STP1 push on every interior shell, unchanged. The outermost shell gets one extra
  inward force, R_e^2 w(s_X) = 4 pi R_e^2 W(P_X). That is HRE1 E1(b)'s gate with skin charge N = 0. No parameter is free.
- Modelling choice (the central one). In reading (H) the edge charge carries the gate's momentum, and energy is
  conserved. This is MDF1's recoil arm. As written (reading O), the momentum is unreacted. Gravity on the skin's dust
  part (HRE1 F2) is not added, because gravity couples to the total N, which in the skin is only the ambient charge.
- Shells pass through each other (the GLR1/STP1 convention). The first crossing is at 1-8 Myr. After it the evolution
  follows the shell convention and is not derived from ACT2.

## 3. (A) Isolated: R_e(t), timescales, end state

- The edge peels inward at 0.57-0.59 v_f, which is 43-155 km/s. That is N-independent: 0.58 at both N = 200 and 400.
  The peel formula sqrt(R^2 w/(2Q')) gives 0.49-0.50.
- R_e reaches 0.5 R_k at 0.35-0.69 Gyr.
- ACT2's solvability edge (max s >= 0.999) comes at:

  | footing | N = 200 | N = 400 |
  |---|---|---|
  | canonical | 0.45-0.79 Gyr | 0.41-0.76 Gyr |
  | alt | 0.42-0.75 Gyr | 0.39-0.73 Gyr |

  Lighter galaxies and k = 3 get there first. A2's diagnostic shows the edge is hit in the core (r ~ 0.5 r_M) by
  inward-moving held charge.
- At that time R_e = 0.30-0.43 R_k and R_90 = 0.26-0.39 R_k. All of the held charge Q_k is still inside R_k.
- The layout is off the law, with D_g = 0.22-0.42 dex at the last samples against the 0.054 dex line.
- The integrator cannot go past s = 1, because the constraint has no solution there (ACT2 C4). So the end state is not
  a smaller held core and not an oscillation. It is a collapse onto the action's solvability edge, within 3-6 % of t0.

## 4. (B) With infall: can the supply hold the edge?

- No.
- Even the most generous supply does not hold it. Under S_law, exactly the law's charge arrives at rest at R_k(t).
- By 0.07-0.14 Gyr, R_e/R_k is 0.84-0.88 and R_90/R_k is 0.78-0.83. In the log M_b 11.5 cells, R_e/R_k reads 1.00
  only because the newest injected shell sits at R_k.
- s -> 1 comes at 0.09-0.17 Gyr (N 200) and 0.07-0.14 Gyr (N 400), earlier than without infall. Each injected shell
  crosses the gap to the fallen edge while it is the outermost shell. It gains about sqrt(2 R^2 w gap/dq), up to
  3.5-5.7 v_f, and that speed depends on the shell size. This is why KA-R fails for B.
- What sets the edge is analytic. The edge peels at 0.58 v_f whatever the arrival rate, because the peel speed does not
  depend on the charge per shell (KA-D). R_k advances at (8/9) R_k/t = 2-15 km/s, about 10-40 times slower.
- A stationary edge needs an outward momentum flux of W per unit area at the edge. Arriving charge coupled as reading O
  couples it supplies <= 2.3e-5 W (HRE1 F4).
- So there is no steady edge radius. The edge does not settle near R_k, and the interior does not stay on the law.

## 5. Energy ledger (hre2_ledger.out; units M_b v_f^2)

- H is conserved up to the drift. Residual at the solvability edge: <= 0.97 at eta 0.02, <= 0.033 at eta 0.005.
- (A): the potential falls by 6.2-39 and E_W rises by 3.4-24. The difference, 2.5-18, becomes held kinetic energy:
  KE reaches 0.30-0.81 of |PE_0|. The doubled edge gives 7-41 (0.9-1.8 |PE_0|).
- (B): the injection brings +0.2 to +1.3. The falling edge adds +0.04 to +1.3 more, by 0.07-0.14 Gyr.
- **No outlet.** Nothing in the action removes this energy: no friction, radiation or channel to the vacuum. STP1's
  scalar sink is about 1e-13 per Hubble time. The edge's work stays as infall kinetic energy and drives the core into
  the solvability edge.
- A stationary edge would need two things the action does not contain:
  - an outlet removing about 4 pi R^2 W V_e;
  - an outward momentum source.

## 6. What this does and does not imply

- **Rule 5.** In reading (H), rule 5's truncated held halo is not a long-lived state of this action. That holds for a
  Newtonian, spherical, single-stream held charge, a stiff exterior and no sink. It falls at ~0.6 v_f and reaches the
  solvability edge within 0.4-0.8 Gyr, and the most generous infall does not hold it. Rule 5 needs either an outlet plus
  an outward momentum source the action does not contain, or held field lines that continue past R_k. That tail is not
  gathered (HRE1 E4).
- **Form B.** This adds a dynamical failure to HRE1's static one. The truncated held state that rule 5 assumes is
  neither static nor stationary in the action as computed.
- **Reading (U).** As written, the charge does not move, but the clock flow forms a caustic at the edge within
  ~1 Myr. So the action does not evolve the state past that time, either way.
- **Limits.**
  - The lane does not grade rule 5 as bookkeeping, and it changes no graded row.
  - It does not speak to:
    - a phase-mixed multi-stream halo (PMX1);
    - non-spherical edges;
    - other baryon models. Plummer b = 0.3 puts the inner law at s ~ 0.8, which is near the edge the collapse hits.
      A sharper centre would come closer, and a broader one farther.
  - It is not a statement about the data. The data are not said to favour the framework or LCDM.
- **Caveats.**
  - Every physics word as frozen is NOT EVALUABLE (KA-E).
  - The collapse words come from POST HOC checks (A1). A finer step (eta 0.005) passes the energy line and moves
    t_se by <= 5 %. N 400 moves it by <= 7 %.
  - (B)'s timing depends on how the supply is discretised.

## 7. Files and re-run

INVENTORY.md, FROZEN_CRITERIA.md, FROZEN_SHA256.txt, AMENDMENTS.md, hre2_derive.py/.out/.json, hre2_shells.py
(frozen code; groups A0, A1, A2), hre2_shells_pc.py (A1 copy: cap/eta options; groups B1, B0, A1N400, B1N400,
A1_eta005), hre2_diag.py/.out (A2), hre2_grade.py/.out/.json, hre2_ledger.py/.out, hre2_shells_<group>.out/.json, run_*.txt,
run_commands.txt. Compute: about 33 min wall in all, <= 4 processes, < 0.1 GB each, CPU only, deterministic.

Adopts nothing. Nothing committed. kappa = 1/2 FITTED; not theory closed.
