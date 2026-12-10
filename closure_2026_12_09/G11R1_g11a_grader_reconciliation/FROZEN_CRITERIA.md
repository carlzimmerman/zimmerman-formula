# G11R1: reconcile the three G11a graders, then test one light-reading profile on G11a and G13a (frozen criteria, 2026-12-09)

Carl's decision (2026-12-09): keep researching.

Committed alone, before any G11R1 script or number. Information only: adopts nothing, changes no gate word. kappa = 1/2
and 5.41 FITTED. Cold dark energy is a gravitating field component. Footings (canonical, alt) never pooled. No network.

## 1. The conflict, as the lanes report it (logA = log10 data / model, CENTRAL)

| lane | grader it calls the record | G1M (0.5-1.1 Mpc) | G3M (1.3-2.7 Mpc) | chi2 |
|---|---|---|---|---|
| JLS1 (also EFG1, TAS1, WEB1) | FBR1 A2 `fbr1_g11a_audit.py` R6cX, via EFG1's prefix | +0.142 / +0.139 | -0.316 / -0.317 | 319.0 / 316.9 on 48 |
| GLX1 rung D6 (also LFX1) | ISO1 `iso1_g11a.py` R6cX | +0.185 / +0.181 | +0.273 / +0.272 | 199.1 / 195.8 on 48 |
| GLX1 rung D5 | ISO1 with neighbours inside r_ta at their full layout | +0.085 | +0.110 | 118.0 / 119.3 |
| Astra (audit JSON, no script) | ISO1's R6cX model on RAW11's raw K1000 stack, GRADE-S | +0.106 / +0.124 (D8, pair) | +0.084 / +0.106 | 58.7 / 63.0 on 44 |

What the record says before any G11R1 number (read, not computed):
- FRZ1 (`closure_2026_12_08/FRZ1_record_freeze/FREEZE.md`, row G11a) freezes the word FAILS / FAILS on FBR1's numbers
  (+0.142 / +0.139 at G1M) and describes 1.3-2.7 Mpc as an over-prediction "that depends on the neighbour term".
- ISO1 (`closure_2026_12_03/ISO1_g11a_isolation_selection/RESULT.md`) changed one input of that grader: the neighbour
  excess counts (a1) were SLS1's recount around its 40,667 host-free lenses; ISO1 recounts around the 181,477 isolated
  W10 lenses the grader stacks. G3M flips from -0.316 to +0.273. Word unchanged (FAILS).
- PRX1 (adopted) lists "the record's EMR1 / ISO1 corrections" as unchanged; LFX1 quotes form B's G11a as ISO1's 199 / 196.
- FBR1 A2's counted-once fix (neighbours inside r_ta carry baryons only) is rule 5 ("counted once; a halo is made of the
  charge its region brought"), as FBR1 `AMENDMENT_A2_G11A_AUDIT.md` states.
- RAW11's GRADE-S fits one level lambda_b per mass bin on 0.08-0.45 Mpc, then grades the shape on 48 points with 44
  degrees of freedom and a jackknife covariance (200 patches, Hartlap).

## 2. Step 1: the walk (one change per step; chi2, every group's logA and sigma, per footing)

One harness for every step: GLX1's joint-grid build of ISO1's harness (`glx1_core.py` executed up to its K0 block, as
`glx1_k1.py` loads it), layout C0 (rule 6, R6cX), CENTRAL corner, a1, c_F 0.013.

| step | change from the previous step | data / grade |
|---|---|---|
| W0 | none: SLS1 host-free counts (NCNT rebuilt from `sls1_nb.npz` with KRR1's own lines, swapped into the harness) | B21 Fig-3, KRR1 grade, 48 |
| W1 | counts -> ISO1's W10 recount (`iso1_nb_iso.npz`) | same |
| W1b (side) | W1 with neighbours inside r_ta at full layout (sup R6cY; GLX1 D5) | same |
| W2 | GRADE-S levels lambda_b fitted on B21's own data and covariance (no Hartlap, dof 44) | B21 data, B21 covariance |
| W3 | data mean -> RAW11 K1000 stack (D7 as published, then D8 reweighted), B21's covariance kept | raw mean, B21 covariance |
| W4 | covariance -> RAW11's jackknife + Hartlap (= RAW11 GRADE-S = Astra `midpoint`) | raw K1000 |
| W5 | point values -> pair-weighted bin averages (GLX1's pair weights) (= Astra `pairweighted`) | raw K1000 |
| W3' / W4' (info) | the same two data steps on LEGACY | raw LEGACY |
| W-A (info) | W4 with lambda_b = 1 (RAW11's GRADE-A): how much of W2-W4 is the level | raw K1000 |

The order W2 before W3 is fixed here; the reverse order (W3 on the KRR1 grade, then the levels) is also printed, to show
how much the attribution depends on order.

## 3. Step 2: which grader is the record's, and which choices are physics

Rules, fixed now:
- **The record's frozen G11a** is the row FRZ1 freezes: FBR1 A2's grader (W0). A lane "graded the frozen row" if it
  reproduces W0's chi2 to rel <= 1e-9; else it graded a variant, named by the walk step(s) it differs in.
- **Physics** = a choice that changes form B's predicted ESD for the same lenses under the adopted rules (rule 5 / 6
  layout, counted-once fix, neighbour layout). **Bookkeeping** = a choice that changes which lenses, which counts,
  which data vector, which covariance, levels, point vs bin-averaged model.
- **ERRATUM CANDIDATE** if a bookkeeping input of W0 contradicts the frozen row's own definition. The definition read
  here: a1 is the measured excess neighbours around the lenses being stacked (KRR1 / FBR1), and the stacked lenses are
  B21's isolated W10 sample (ISO1 section 2). If W0's counts come from a different lens sample than the stack and that
  moves a group by >= 0.02 dex (KRR1's MU1 line), the word is ERRATUM CANDIDATE, stated as a word for Carl. Otherwise
  RECORD ROW CORRECT AS FROZEN. The counted-once fix is rule 5 and is not an erratum by this rule.
- **GRADERS RECONCILED** if every lane's K0 passes AND the walk carries W0 into each other lane's number step by step
  (each end point equal to that lane's number within its K0 tolerance), so that the cause of every difference is
  named. Else NOT RECONCILED, with the unexplained remainder.

## 4. Step 3: the profile test (information only; no mechanism named)

**Grader.** Run on two chains, per footing: (A) the W1 chain (ISO1 counts, B21 data, KRR1 grade, CENTRAL), and (B) the
W0 chain (the frozen FBR1 grader). The headline uses chain A if section 3 returns ERRATUM CANDIDATE for the counts,
chain B otherwise; the other is printed beside. Astra's raw-stack grade (W5) is information.

**Residuals.** Per group and per mass bin, logA and sigma, and data / model at each radius, on both chains.

**Added light-reading mass.** Delta M_L(r), added to every body the harness builds from `M3_formB` (lens, neighbours
outside r_ta at their layout, host), the patch point JLS1 uses. Light reads it; dynamics does not (G11a and G13a are
both lensing rows, so no other term changes). Basis: six uniform-density shells, enclosed fraction
s_j(r) = clip((r^3 - r1^3) / (r2^3 - r1^3), 0, 1), edges e = [0.3, 0.5, 0.75, 1.1, 1.6, 2.3, 3.0].
Delta M_L(r) = M_b x sum_j a_j s_j(r), a_j >= 0, where M_b is the body's own baryon mass (the harness's Mb). Two
scalings, both fixed now:
- **L:** edges in Mpc (the same physical radii around every body);
- **T:** edges in units of the body's own r_ta / 1.0 Mpc, i.e. edges x r_ta / Mpc (r_ta from the record's layout node,
  variant c, as `jls1_core.shape_radii` key T does).
Clusters (G13a) get the same law: M_b = `mc_g13a.baryons_record`'s total (JLS1's `info[hk]["Mb"]`), r_ta its `rta`;
projected with `mc_g13a.dsig_M` as positive densities (JLS1's redistribution branch, lobe only). Canonical <-> h 0.672,
alt <-> h 0.686 (JLS1's `HK_OF`).

**Linear responses.** u_j (G11a model vector per unit a_j, per chain, scaling, footing) by one full harness call each;
linearity control: the call at a_j = 2 equals 2 u_j to rel <= 1e-9. G13a: per shell, the outer and mid band
coefficients as `jls1_core.g13_resp` returns them; Z_out(a) = (meas - pred (1 + sum a_j o_j / base)) / s, line
|Z_out| <= 2 (ZN4's G-OUT-M3, the record's G13a line). Z_mid printed beside.

**What closes G11a.** (i) NNLS on chi2 alone (the best G11a profile), then the full grade at that a; (ii) SLSQP:
minimise chi2 subject to a >= 0 and every group |A_g - 1| <= 2 sigma_g, from 22 starts (zero, the NNLS point, 20 random,
seed 20261209). Reported: the profile's Delta M_L(<r) / M_b at the shell edges, and per mass bin in Msun.

**Joint.** Per chain, scaling and footing: SLSQP as (ii) plus |Z_out(a)| <= 2, same 22 starts. Every candidate point is
re-graded by a fresh full harness call at that a (not the linear proxy) and a fresh G13a evaluation.
- **JOINT PROFILE EXISTS** (per chain and footing) if, under L or T, one a >= 0 passes the G11a CENTRAL grade (all five
  groups and p >= 0.01) AND |Z_out| <= 2, on re-grade.
- **DOES NOT** otherwise. Printed beside: the cluster amplitude factor k that the G11a-closing profile would need to be
  scaled by on clusters to reach Z_out = 0 (k = 1 means one profile serves both).
- Look-elsewhere: 6 free amplitudes x 2 scalings; stated, not corrected (information only).

## 5. Controls

- **K0** (exact reproduction from each lane's own code path):
  - JLS1 / FBR1: W0 CENTRAL chi2 319.0076962027 / 316.8995892535, rel <= 1e-9.
  - GLX1: W1 = 199.1117588282 / 195.8266541520 (ISO1), rel <= 1e-9; W1b = GLX1's D5 chi2 in `glx1_core.json`, rel <= 1e-9.
  - Astra: W4 midpoint vs `raw11_w10_pair_regrade.json` `midpoint`, K1000 and LEGACY, D7 and D8, both footings: chi2 rel
    <= 1e-6 and every group logA within 1e-6. Pair-weighted (W5): Astra shipped no script; GLX1's K1b tolerance (every
    group within 0.005 dex, chi2 within 1.0) is the line, and the residual is reported, not hidden.
  - G13a: zero added mass gives Z_out +4.408133798721 / +4.073680705868 (JLS1 K0), |dZ| <= 1e-9.
- **K1** (planted signal through each grader): data := the grader's own CENTRAL model with the G1M radii x 10^0.1 and the
  G3M radii x 10^-0.1; KRR1 grade on B21 covariance (W0 and W1 models) and GRADE-S on the raw K1000 covariance (W4)
  must recover +0.100 / -0.100 within 1e-6 at G1M / G3M and 0 within 1e-6 elsewhere (GRADE-S: levels fixed by the
  untouched inner radii, so the same). Plus, for the profile machinery: data := model + U a* for a known a* (0.5 in
  shell 3, 1.0 in shell 5); NNLS must return a* within 1e-6.
- **MUTATE:** (i) swapping the counts W1 -> W0 inside the profile machinery must move G3M by >= 0.1 dex (bites);
  (ii) with every G13a shell response set to 0 the joint word must read DOES NOT (Z_out stays +4.41 / +4.07);
  (iii) sign-flipped shells (a_j <= 0) for G11a must not pass on chain A (a removed mass cannot raise a low model).
- **Lean:** `G11R1.lean` certifies the words from the printed numbers (exit 0); `G11R1_MUTATE.lean` with one number
  flipped must fail (exit 1). It certifies the logic, not the physics.

## 6. Machine

Peak RSS under 4 GB (checked with `/usr/bin/time -l`); `nice -n 15`, BLAS threads 1; disk watchdog (pause below 15 GB
free, resume at 20 GB, keyed on disk only). No network, no git maintenance. The raw K1000 / LEGACY stage files are read
memory-mapped, member by member, as `glx1_k1.py` does.

## 7. By-hand guess (written before any G11R1 number)

- **GRADERS RECONCILED.** Two causes, both bookkeeping: (1) the neighbour counts (W0 -> W1) carry the whole sign flip at
  1.3-2.7 Mpc (-0.32 -> +0.27) and add about +0.04 at G1M; (2) the data vector (W1 -> W4) takes chi2 from about 199 to
  about 59: I expect the raw stack's own mean at 0.5-2.7 Mpc to sit 0.07-0.19 dex lower relative to its inner points
  than B21's processed profile, with the levels (W2) worth only about 0.03 dex and the jackknife covariance a further
  factor in chi2. Pair weights (W5) about 0.005 dex. GLX1's 118 (W1b) breaks rule 5 and is a variant.
- **ERRATUM CANDIDATE.** FRZ1's G11a numbers (+0.142, and "over-predicted at 1.3-2.7 Mpc") use SLS1's host-free counts
  with B21's isolated stack. ISO1's 199.1 / 195.8 are the numbers the frozen definition gives. Word stays FAILS.
- **JOINT PROFILE DOES NOT EXIST.** On chain A a non-negative profile can close G11a (the model is low at every outer
  radius), but it needs of order 10-30 M_b of extra light-reading mass inside 3 Mpc around a galaxy. Scaled by M_b onto
  clusters it overshoots G13a's +25 % (about 1.6 M_b) by an order of magnitude, under both L and T. I guess k of about
  0.05-0.2. On chain B nothing closes G11a (JLS1's sign argument holds there).
