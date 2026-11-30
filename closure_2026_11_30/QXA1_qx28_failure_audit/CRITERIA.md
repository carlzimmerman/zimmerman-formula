# QXA1 CRITERIA: read-only audit of QX28's remaining failures (frozen before any script or number)

Written by Claude (Opus) on a question passed on from Gemini's model "Neon". This is an audit of the record, not
Neon's work and not a Path A lane: it builds nothing, adopts nothing and proposes no action. The owner decision of
2026-11-30 (`OWNER_DECISION_2026-11-30_PATH_A_PARTICLE_LIFT.md`, this folder's parent) keeps this audit outside
`particle_path_a/`; nothing here is written for Path A. The record's cold component is cold dark energy, a
gravitating field component, never a particle. QX28 tested a published two-phase superfluid model (Berezhiani-Khoury
type, "BK"); "dark matter" below is only BK's own word for their component. Footings canonical a0 = 9.3603e-11 and
alt 1.1312e-10 m/s^2, graded side by side, never pooled. kappa = 1/2 and 5.41 FITTED.

## 1. What was already seen before this file (disclosed)

- Neon's claims, as passed on: QX28's CMB-lensing gate G6b went from FAIL (Delta chi^2 140.1 / 70.0) to PASS
  (0.006 / 0.004) after the Limber k^-4 kernel erratum in PAPER70; QX28 still fails X-COP (+0.120 dex, rms 0.139),
  the groups, the ellipticals and "the kernel-free growth gate G6a". Neon asks whether those fails come from the
  P(X) ~ X^(3/2) equation of state (EOS) or from something deeper about phase-transition halos.
- Read before freezing: QX28's FROZEN_CRITERIA.md, README.md, qx28.py, qx28_growth.py (first 60 lines),
  run_main.txt, run_growth.txt, run_mutate.txt; PAPER70 lines 198-221 (the erratum table); GL3's
  `logs/qx28_growth_new.txt` and RESULT.md rows S8; the head of QX12 iter_1's README and QX3 iter2's README.
- Seen in those files (so these are not predictions): the printed gate values; that the M1 twin (always condensed)
  gives ellipticals +0.203 / +0.181, X-COP -0.207 / -0.264 and groups passing; that M2 (always normal) gives
  ellipticals -0.401 and X-COP +0.120 / 0.139. From those I already suspect that the README's sentence on the
  ellipticals ("condensed ellipticals are over-massed ... normal-phase ellipticals keep the law's deficit") has the
  two phases swapped. That suspicion is written here so it cannot be passed off as found later; D2 decides it.

## 2. Part A: claim check (each claim MATCHES / WRONG (right value, file:line) / NOT FOUND)

- A1 G6b old Delta chi^2 140.1 / 70.0, FAIL.
- A2 G6b corrected 0.006 / 0.004, PASS, after the PAPER70 kernel erratum.
- A3 X-COP +0.120 dex, rms 0.139 (QX28 G4), still FAIL.
- A4 groups still FAIL (G5). A5 ellipticals still FAIL (G3).
- A6 G6a is kernel-free and still FAILS; its description as a "growth gate" is checked against the frozen text.
- A7 completeness: is Neon's list of remaining fails the whole list (G1-G9)?
- Sources: QX28's own .out/.json/README and PAPER70; GL3 for the corrected G6b. Read-only.

## 3. Part B: per failing gate, the driver and its class

Classification words (one primary word per gate, a secondary allowed):
- **EOS-SPECIFIC**: the failing number would change under a different P(X) (e.g. a general X^n or another EOS).
- **STRUCTURAL**: follows from the two-phase-halo construction (the phase rule, the normal phase's prescription, the
  law's static limit) whatever the EOS.
- **INPUT/SYSTEMATIC**: driven by a data or modelling choice that the record's red-team rules would question.
- **UNDETERMINED**: name the computation that would decide it.

Gates audited: G3, G4, G5, G6a, G8 (G6b and G6c pass; G9 is NOT EVALUABLE and is only noted).

## 4. Diagnostics (frozen; all use QX28's own functions, imported read-only; nothing is written into QX28's folder)

`qxa1_audit.py` imports `qx28.py` as a module (its `__main__` block, which writes files, does not run) and computes:

- **KA (known answer, must pass before anything else):** `full(Phase(K_min, M_c), foot)` reproduces QX28's printed
  G3 D -0.161 / -0.172, G4 +0.120 / 0.139 (both footings), G5 band [+0.129, +0.430], C2 -0.049, to the printed
  digits (|diff| < 5e-4). If it fails, the audit stops and says so.
- **D1 (does K / the EOS enter?)** Grade the rule at K in {1e-8, K_min, 1e-3, 1e4}. Expected from reading the code
  (`Phase.host`: the normal phase never reads K): G4 and G5 identical at every K; G3 moves only through its
  condensed members. Line: G4/G5 |change| < 1e-12 reads "EOS never enters".
- **D2 (ellipticals, per host and per phase split):** per elliptical, d = mean over 2, 4, 8 Re of
  log10(M_obs/M_pred) in (i) the normal phase (EOS-free), (ii) the condensed phase at K_min, (iii) the condensed
  phase with no condensate (R = 0, the plain law: the largest d any EOS can give, since M_X >= 0 only adds mass),
  (iv) the condensed phase with the whole R M_b inside the innermost radius (the smallest d any EOS can give).
  For every split allowed by galaxies (the k lightest condensed, k = 3..7, since M_c >= 2.689e11 forces the three
  lightest), the EOS-free envelope [D_min(k), D_max(k)]. Reading: if no k's envelope meets [-0.15, +0.15], G3 is
  STRUCTURAL; if some k's envelope meets it only with condensed members, the pass is EOS-dependent at that split
  and the gate reads EOS-SPECIFIC with that split named (and the needed M_X(<r)/M_b reported beside C1's 0.3 line,
  as a reference, not a gate).
- **D3 (X-COP and groups at every phase threshold):** the normal-phase values are EOS-free (D1). For M_c above
  every group and every X-COP host (all condensed), the same envelope as D2 (plain law; full R M_b inside the
  innermost radius), and the per-point need M_X,need(r) = M_obs - M_law(r) compared with 0 and R M_b,tot, and
  whether it rises with r (a cumulative mass must). Also QX28's own EOS at the galaxy-allowed K above K_min
  (K grid 1e-8..1e4, all condensed, M_c above every host): does any K pass G4, and G5 with it? Per-radius X-COP
  residuals in the normal phase (inner / outer halves) are reported to locate the deficit.
- **D4 (G6a and the EOS exponent; sympy + numpy, labelled a scaling check, not a model):** for P ~ X^n in the
  Thomas-Fermi limit, rho ~ dP/dX gives P = K rho^gamma with gamma = n/(n-1) (n = 3/2 gives gamma = 3, QX28's EOS);
  the comoving Jeans length at the cosmic mean scales as (1+z)^((3 gamma - 4)/2). With K re-set for each gamma so
  that the physical Jeans length at one galactic condensate density rho_g equals QX28's at gamma = 3 (rho_g = the
  central density of QX28's 1e11 Msun host at K_min; rho_g x 0.1 and x 10 reported as brackets), the comoving
  Jeans length at z = 3, 10, 100, 1089 for n in {1.25, 1.5, 2, 3, 4, 5, 6, 10} is set against G6a/G6c's
  0.646 Mpc. Known answer: the gamma = 3 row (QX28's own K, so it checks the formula and the units, not the
  anchoring) reproduces QX28's printed lambda_J at z = 10 / 100 / 1089 (4.31 / 1.1e3 / 4.21e5 canonical,
  3.42 / 874 / 3.34e5 alt, Mpc) and z = 3 (0.344 / 0.273) within 1 %.
  Reading: if the G6a verdict flips with n, G6a is EOS-SPECIFIC; the premise that the condensed EOS applies at the
  cosmic mean before recombination is the lane's frozen modelling choice and is named as such.
- **D5 (G8):** read only. AX1's grade applies to any static field equation of AQUAL type with the law's
  interpolation. If QX28's phonon force is defined as glaw(g_N,b) - g_N,b whatever the EOS, the static field
  equation does not depend on P(X): STRUCTURAL (given the law), not recomputed.
- **Inputs red-team (read only):** for each failing gate, list the data and modelling inputs behind it and whether
  any is LCDM-processed (flagged, not re-graded): R = omega_d/omega_b = 5.562 (QX3 iter2 worst corner), the
  normal phase's profile (traces baryons, QX12 iter_2), the M_c rule, X-COP hydrostatic masses, the provisional
  group masses (UA1), PR4 bandpowers.

## 5. What would count as a wrong reading (twins, frozen)

- MT1: report a normal-phase gate as K-dependent. D1 must show identical values; a planted K-dependence (scaling
  the normal-phase M_X by K/K_min) must move G4, showing D1 can see a change.
- MT2: D4 with the wrong exponent map gamma = n (not n/(n-1)) must fail its gamma = 3 known answer at n = 3/2.

## 6. Output and words

- RESULT.md: verdict table first (each claim, each gate's class and driver), then "Said plainly", then limits,
  then files. Anything chosen after seeing numbers is marked POST HOC and kept apart.
- Words: MATCHES / WRONG / NOT FOUND; EOS-SPECIFIC / STRUCTURAL / INPUT/SYSTEMATIC / UNDETERMINED. No statement that
  the data favour the framework or LCDM. No route or action is proposed.
- Compute: QX28's static grade is about 30 s single-thread (README); the K scans here are a few minutes at most.
  No growth or CLASS run is made; G6b is checked from files only.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Not theory closed. Adopts nothing.
