# RCM1 frozen criteria: the cold mass a galaxy host retains at the forest-range members, from infall

2026-12-11. Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled (canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2).
Committed alone, before any script of this lane and before any retained mass of a member has been computed.
Mutation rules here are one-sided on purpose (two lanes lost their word to the lead's tight or two-sided lines).

## 0. Question, and what has been seen

KHL1 (`closure_2026_12_11/KHL1_kids_host_line/VERDICT.md`) found that in the retained-core picture the raw KiDS grader
reads the retained cold mass, not the stiffness: at the forest-range members (constant comoving Jeans wavenumber
k_c = 15, 30, 100 per Mpc) a host keeping 0.25 or more of R M_b fails KiDS, one keeping 0.05 passes KiDS and G5
(R = 5.5619, M_b the host's baryons). The fraction was an input, 0.76. The design read of this lane traced it to
X22's median of a linear transfer estimate (spread 0.0005 to 0.99 over SPARC), not to dynamics, and found that the
retained mass at these members has not been computed anywhere in the record. This lane computes it by infall.

Seen before freezing: KHL1's rows; the design read's reproductions of logged numbers (QX10 static and hydro, FLH1 A1,
one KHL1 point); the lead's and the design read's arithmetic (section 9). No infall run of a member has been made.

## 1. Object (fixed)

1. **Members.** k_c = 15, 30, 100 per Mpc comoving; n = 1 barotrope p = K(a) rho^2 with K(a) = G lambda(a)^2 / (2 pi),
   lambda(a) = 2 pi a / k_c physical (QX10's nonlinear reading of the stiffness, with K growing as a^2).
2. **Engine.** QX10's one-dimensional Lagrangian hydro (`qx10_i2_hydro.run`: n = 1 barotrope, VNR viscosity, leapfrog)
   extended by switches that are all off by default: K(a) as above; a cosmological start at z_i = 10 in QX10's corner
   background (h 0.65, omega_b 0.0215, omega_d 0.11958, its radiation term); shells in Hubble flow; and, per shell,
   r'' = (a''/a) r - g_pec - (pressure and viscosity terms of the code),
   with M_h(t) the host and Delta M(< r, t) = M_cold(< r) - (4 pi / 3) rho_cold,mean(t) r^3. The uniform baryon
   background stays in a''/a. Three force readings (arms), because the record disagrees (QX10 and FLH1 against DJN1):
   - **N**: g_pec = G (M_h + Delta M) / r^2 (Newton on both).
   - **L**: g_pec = the law (QX10's `glaw`, odd in its argument) of G (M_h + Delta M) / r^2.
   - **LB**: g_pec = the law of G M_h / r^2, plus G Delta M / r^2.
3. **Host.** A point mass, M_h(t) = M_b min(1, t / t_ramp), t from the start, t_ramp = t(z_coll) (FLH1's "ramp").
   Hosts M_b = 10^10.0, 10^10.5, 10^11.0, 10^11.5, 10^12.0 Msun; the median host is 10^11.0 (KiDS median 8.96e10).
4. **Initial condition (primary).** A top-hat: the sphere holding cold mass R M_b starts on the growing mode (density
   and velocity from the exact spherical-collapse solution of the matter era) with amplitude delta_i fixed, by
   bisection in arm N with K = 0, so that the sphere's edge turns around at t(z_coll) / 2; z_coll = 2 (QX3's
   convention). The same delta_i is used in every arm and at every member. Outside the sphere: mean density, Hubble
   flow. Outer boundary far enough that the outermost shell turned around at z 0 lies inside 0.8 of the grid.
5. **Retained.** F_c(M_b, k_c, arm, footing, z) = M_cold(< r_c) / (R M_b), with r_c the larger of
   100 kpc (M_b / 8.96e10 Msun)^(1/2) and pi a(z) / k_c (physical), read at z 0.3 and z 0. Arm N has no footing.
   Printed beside, no word: the same inside 0.5 r_c and 2 r_c, and inside the run's own turnaround radius.
6. **Hand-off to KiDS.** KHL1's picture (B) unchanged except the core's mass, M_t = F_c(M_b; z 0.3) R M_b, with F_c
   interpolated linearly in (log M_b, log F_c) between the five hosts and held constant outside them. One KiDS point
   per arm, member and footing; KHL1's class rule (G-K1 to G-K3 and the band |log10 k| <= 0.45). If the fitted k leaves
   the grader's own range the class is FAIL and that is printed.
7. **Hand-off to rotation.** QX10's G5 as KHL1 ran it (`solve_static` on its six systems, stiffness k_c at z 0) with
   M_t = F_c(M_b; z 0) R M_b at each system's M_b: PASS iff the largest cold mass inside R_opt is at most 0.3 M_b.
8. **A member passes in an arm** iff its KiDS class and its G5 class are PASS on both footings.

## 2. Known answers (all must pass before any member's F_c is read; else NOT EVALUABLE)

- KA1 switches off: the engine returns what the unmodified `qx10_i2_hydro.py` returns in the same session for its
  KA3 (logged 1.0067) and its canonical C1 reference at N = 200 (logged 9.291e7 Msun, 228 kpc), to 1e-6 relative.
- KA2 Einstein-de Sitter dust top-hat (arm N, K 0, all matter cold, no Lambda, no radiation, no host): the sphere's
  edge turns around at the target time to 1 per cent, and the sphere's mean density there is 9 pi^2 / 16 = 5.5517
  times the background to 2 per cent.
- KA3 dust test field (law of the host alone, no Delta M, K 0, unperturbed start, FLH1's own background and host
  conventions): the dust mass turned around by z 0, canonical, log M_b 9.4, equals FLH1's `Q_turned_total` for that
  cell as its own code returns it in the same session (logged 308.89 M_b ramp, 354.99 M_b once), to 3 per cent.
- KA4 hand-off identity: with F_c set to 0.76 at every host the patched KiDS path returns KHL1's point (B), member
  130, canonical (k 0.5054993984466515 to 1e-6 relative; z +4.32 / -0.19 / +4.45 to 0.01), and the G5 path returns
  0.132 / 0.482 / 3.586 (canonical) to 0.002.

## 3. Mutations (separate outputs `rcm1_MUT.out`, `rcm1_MUT.json`; each must bite, or NOT EVALUABLE)

All in arm N, median host, z 0.3, against the unmutated run of member 30:
- M1 stiff: K x 1e4. F_c, read inside the unmutated r_c, falls by at least 50 per cent.
- M2 supply halved (mean cold density and the sphere's cold mass halved, host and delta_i unchanged): the cold mass
  inside r_c, in Msun, falls by at least 20 per cent.
- M3 host and sphere doubled (M_b and the sphere's cold mass doubled, delta_i unchanged): the cold mass inside the
  unmutated r_c, in Msun, rises by at least 20 per cent.

## 4. Brackets, and rows that set no word

- Brackets (median host, canonical, each member, each arm): z_coll 0.5, 1, 3; host at full mass from the start
  ("once"); z_i = 20; r_c halved and doubled (read from the primary runs); shell count doubled.
- A bracket's KiDS class comes from KHL1's computed rows (R_s falls steadily with the retained fraction there):
  F_c(z 0.3) >= 0.25 is FAIL, <= 0.05 is PASS; between them a KiDS point is run at that constant fraction.
- Resolution: if doubling the shell count moves F_c of a primary median-host run by more than 10 per cent, the primary
  grid is rerun at the doubled count and tested once more; if it still moves by more than 10 per cent the word
  carries the suffix UNCONVERGED.
- A run that does not finish after an honest effort is printed as NO RUN and its entry left out; the word then
  carries the suffix INCOMPLETE; if more than a third of the primary runs are NO RUN the word is NOT EVALUABLE.
- Own rows, no word: **the unperturbed start** (delta_i = 0: the cold part carries no perturbation of its own and is
  gathered by the host's pull alone), each arm, each member, five hosts, graded by the same hand-offs (a KiDS point
  only where the rule above does not decide). It sets no word because FRS1's forest row needs the members' cold part
  to carry the perturbation on these scales (linear share 0.89 to 1.00 on a host's Lagrangian scale, design read).
- If the projected compute exceeds 10 CPU hours: known answers, mutations and the primary grid first, then the
  unperturbed rows, then the brackets in the order listed; whatever is not run is listed, and the word then carries
  the suffix BRACKETS INCOMPLETE.

## 5. Words

- **A MEMBER SURVIVES IN EVERY FORCE READING (a hit awaiting re-check, not a pass)**: some member passes in arms N, L
  and LB at the primary settings.
- **RETENTION DEPENDS ON THE FORCE READING**: some member passes in at least one arm and none passes in all three.
- **RETAINED MASS EXCLUDES THE MEMBERS**: no member passes in any arm.
- Suffix **FRAGILE** if a section 4 bracket changes a class that sets the word; UNCONVERGED, INCOMPLETE and BRACKETS
  INCOMPLETE as in section 4.
- **NOT EVALUABLE** if a known answer fails or a mutation does not bite.
- Printed beside, no word: every F_c at both epochs with the three radii and the turnaround mass; delta_i; the
  turnaround and collapse epochs found; every KiDS point's z values, R_s, chi^2 and k; every G5 mass; the
  unperturbed rows; the run's own cold mass inside R_opt for a point host.

## 6. Compute (fixed)

One thread per process, `nice -n 15`, at most three processes at once, a part file per run or point so the work
resumes, SIGTERM stops cleanly between runs. Outputs and part files in this folder only; table caches in a scratch
folder (`KHL1_CACHE` set); MK1's, ONE1's, QX10's, FLH1's and KHL1's files are read-only (no bytecode written there).

## 7. Limits fixed in advance

- Spherical, one host alone: no neighbours, mergers or external field; the host's baryons are a point mass on a ramp.
- The n = 1 barotrope is QX10's nonlinear reading. The record has no three-dimensional nonlinear equation of motion
  for the split law; the three arms bracket the record's disagreement and none is derived here.
- In the primary initial condition the collapse of the host's own sphere at z_coll is put in. The runs test whether
  a member's pressure lets the cold part follow, how much more arrives, and what the force reading changes; they do
  not test that the sphere collapses. The unperturbed rows show what the host's pull alone gathers.
- The sphere's baryons are taken equal to the galaxy's own (X22's assumption, the least cold supply per galaxy);
  catalogue masses carry no hot gas, so the region's baryons may be more.
- The graders receive QX10's static end state at the computed mass (the fluid settles); the run's own profile is not
  handed over.
- A pass here is not a pass of the theory: clusters, the seam theorem and WID1's other requirements are not graded.

## 8. Files

`rcm1.py`, `rcm1_parts/`, `rcm1.out`, `rcm1.json`, `rcm1_MUT.out`, `rcm1_MUT.json`, `run_rcm1.txt`, `NUM_RESULT.md`
(numbers agent); `VERDICT.md` (lead, after its own re-run).

## 9. Disclosed before freezing (arithmetic and expectation, not results)

- A KiDS-mass host's comoving Lagrangian radius is 1.2 to 1.9 Mpc against the members' comoving Jeans wavelengths
  419 / 209 / 63 kpc; the n = 1 sound speed at the turnaround density is 6.65 / 3.33 / 1.0 km/s (design read). The
  lead expects the members' cold part to follow the collapse, so F_c of order 1 or more in arm N, and far more in
  the law arms (FLH1's dust test field turned around 76 to 355 M_b).
- The lead has no estimate for the unperturbed rows in arm N; they may fall near KHL1's band (0.05 to 0.25).
- Expected word: the third. The lead's expected word was wrong in KHL1.
