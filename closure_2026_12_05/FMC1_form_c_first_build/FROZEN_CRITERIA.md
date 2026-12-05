# FMC1 frozen criteria: form C, first build (the action, its limits, the walls ledger, and the barrier sorting test)

- **Committed alone,** before any script of this lane and before any number it forms.
- **The ask.** The owner wrote "common bro.. we need to figure it out" and "ultrathink", then chose "Build form C
  (Recommended)". The decision is `closure_2026_12_05/OWNER_DECISION_2026-12-05_BUILD_FORM_C.md` (origin b3f427e8c7).
- **POST HOC, not blind.** The barrier speed is fixed to rule 6's v*(0), and v* was built to sort these same systems.
  So the sorting test checks that one energy barrier is consistent with the record's measured contents. It does not
  predict them.
- kappa = 1/2 and 5.41 FITTED. Footings never pooled: canonical a0 9.3603e-11, alt 1.1312e-10 m/s^2. Form B stays
  adopted. Rule 6 and P9 stay ADOPTED for form B. The cold field is a field, never a particle. Adopts nothing. No
  download.

## 1. What form C is (version 0, fixed here)

Form B's clock does two jobs: it is the CMB's cold share, and its charge is the law's halo. Form C splits the jobs
between two fields.

**Fields.** The metric g, plus the following.
1. **The law-clock tau,** with the v3s law sector of PAPER70 eq. (A): P, lambda, W, and the Pi^6 screen F.
   - It carries no cosmic charge: integration constant I0 = 0, so on FRW Q-bar = 1 and P = 0.
   - Its dust stiffness is mu_K = 0.1 per Mpc, v3s's adopted edge (P0). With I0 = 0 this gives no stiff background
     phase. The P0 failures of STF2 come from the charge I0 that form B's clock carries.
   - The law's phantom is still the clock's charge (Pi = D.P), but it is driven by the baryons' gravity through the
     clock's acceleration A. It is never made of the cold share. That is this lane's reading of "the law sourced by
     baryons".
2. **The cold field sigma,** a second shift-symmetric clock carrying the CMB's share.
   - Q_s = sqrt(-g^{mn} d_m sigma d_n sigma), with K_s(Q_s) = mu_s^2 (Q_s - 1)^2.
   - mu_s = 1e9 per Mpc (P9's value: pure dust), and its charge integration constant is the 5.41 share.
   - It has no P sector and no law.
3. **The barrier coupling,** S_bar = - Int sqrt(-g) rho_s U(|A|).
   - rho_s = mu_s^2 (Q_s - 1)/K is sigma's charge density. |A| is the law-clock's acceleration.
   - U(|A|) = (v_b^2 / 2) S(|A| / a_b), with S(y) = y^2 / (1 + y^2), so S(0) = S'(0) = 0 and S -> 1.
   - v_b = v*(0) = a0 / (10 (1 + X) H0), JNT2's speed with H0 = 67.4 km/s/Mpc: 668.5 / 807.9 km/s. It is a speed already
     in the record, not a new number.
   - a_b = a0 / 100. This is a new choice. a0 / 10 and a0 / 1000 are reported beside it.

**The idea being screened.**
- Where the law-clock stands (|A| > a_b), the cold field's energy per unit mass is raised by up to v_b^2 / 2.
- Cold field falling into a slow system meets a reflecting step and stays out. A fast system's infall pays the step.
- Cold field already inside when the step turns on is kicked by v_b. It stays bound only where the escape speed exceeds
  v_b.
- Nothing converts into the law's halo, so form B's switch price and its outlet are not needed.

## 2. Part A: the action and its limits (sympy, where stated)

| id | limit | what PASSES needs |
|---|---|---|
| A1 | FRW | On the homogeneous background the law-clock's unit normal is geodesic, so A = 0. sympy confirms U(0) = 0 and dU/d\|A\| at 0 = 0. The background is then GR + Lambda + baryons + radiation + sigma's dust at the 5.41 share, with the law-clock inert (Q-bar = 1, P = 0) |
| A2 | linear order | U = O(\|A\|^2) at small \|A\|. sympy shows S(y) - y^2 is O(y^4), so U's first-order variation about A = 0 vanishes. Linear cosmology is therefore P9's dust, plus whatever the law-clock's own linear response does (wall W-C1) |
| A3 | static, weak | the law-clock reproduces v3s's static limit, with sigma's density entering the source. sympy checks that a dust element's energy E = v^2/2 + Phi + U is conserved along static paths, so a step U is a reflecting barrier for E < U_max at the boundary |
| A4 | Solar System | inside the Sun's standing region \|A\| >> a_b, so U = v_b^2/2 (S within 1e-6 of 1). Arithmetic from the record's g at 1 AU. The cold field is then at most what the Milky Way holds (wall W-C3) |

## 3. Part B: the walls ledger (words fixed here)

Each wall gets one word, with its reason and, where the record gives one, its number.

**The record's four walls** (JCL1 section 5):

| wall | what it says | possible words |
|---|---|---|
| W1 | the law and the supply limit are one structure | BYPASSED BY CONSTRUCTION (the law is not limited by the cold share) / OPEN (the phantom's charge, with zero cosmic mean, must be compensated somewhere; H5 / E17 tested a compensation; state whether its premise applies) |
| W2 | one length | BYPASSED BY CONSTRUCTION, if exclusion is by U rather than by a stiffness, and U is off on the web. That last condition is W-C1 |
| W3 | the switch's price | PAYABLE IN BUDGET or NOT PAYABLE (see below) |
| W4 | no outlet | NOT NEEDED (the kicked cold field carries the energy as its own motion) |

W3's test:
- Compare the cost per volume, rho_s v_b^2 / 2, with the law-clock's standing energy density. That density is the
  phantom density Pi = rho_ph c^2 in the record's energy density n n T.
- Use the law's phantom at R_3 for the 4 B21 mass bins (the same layout node as RGK1).
- The ratio printed is (rho_s / rho_ph)(v_b / c)^2 / 2 with rho_s at the cosmic share's turnaround density.
- The word is PAYABLE IN BUDGET if the ratio is <= 1e-3 in every bin and on both footings. It says nothing about whether
  the coupled equations transfer that energy (TRANSFER NOT COMPUTED).

**Form C's own walls:**

| wall | what it says | possible words |
|---|---|---|
| W-C1 | the law and the barrier on the cosmic web | OPEN (decisive). The law-clock is not geodesic on the web below its Jeans length 1/mu_K (10 Mpc). There the law and U would both be on: the law would enhance growth, and U would expel the cold field from the web. Its size is not computed here |
| W-C2 | the cold field is single-valued | SHARED WITH FORM B. A single-stream scalar cannot multistream, so the clusters' collisionless reading (Bullet) is the same open question as for form B's reference layout |
| W-C3 | the Solar System | PASSES BY CONSTRUCTION if the Milky Way retains none of its cold share, from Part C's galaxy class (JDB1's band then has nothing to act on). Otherwise OPEN |
| W-C4 | new numbers | a_b is one new choice; v_b reuses v*(0). Stated, not graded |

## 4. Part C: the barrier sorting test

**Model.** A system retains its cold share if the escape speed from R_3 to its turnaround radius r_ta, in the law's
potential of its baryons, exceeds v_b:

    retain  iff  2 [Phi(r_ta) - Phi(R_3)] > v_b^2,   with  Phi(r_ta) - Phi(R_3) = Int_{R_3}^{r_ta} g(r) dr

- g is the law, g = g_N / mu(g / a0), with mu(x) = x / (1 + x) (form B's law), for a point baryonic mass M_b.
- R_3 = xset x r_M and r_ta = xta x r_M, both from the rule-6 layout node (`rgk1_layout.npz`, variant c, z = 0, nearest
  node in log M_b), with r_M = sqrt(G M_b / a0).
- Fallbacks:
  - At a mode-0 node (above v*) the law has no xset there. Use R_3 = 0.535 R_fold, the record's definition, with
    R_fold from the node (xf).
  - If xset >= xta, use R_3 = xta / 2.
  - Every fallback is counted and printed.

**Samples (all on disk):**

| class | sample | baryonic mass | the record's measured content |
|---|---|---|---|
| galaxies | SPARC (`SPARC_Lelli2016c.mrt`), all 175 with L[3.6] > 0 | 0.5 L[3.6] + 1.33 MHI (Upsilon 0.5) | none: f <= 0.33 / 0.19 in discs, nothing bound at 100-300 kpc |
| groups | Lovisari 2015 (`lovisari2015_groups.tsv`), all 20 | Mgas500 (stars left out; stars x 1.3 reported beside) | f 0.9-3.5, fragile |
| clusters | X-COP (`xcop/<name>/` gas and stellar profiles at R500 from `xcop_r500_ettori2019.json`), all 12 | MGAS + MSTAR at R500 (interpolated) | f 4.2 / 3.8 |

**Words, per footing.** A class is CONSISTENT when its retained fraction (the share of its members that retain) meets
the line below, and INCONSISTENT otherwise.

| class | CONSISTENT if the retained fraction is |
|---|---|
| galaxies | <= 0.05 |
| clusters | >= 0.80 |
| groups | between 0.10 and 0.90 (some, not all) |

**Lane word for Part C:**
- ONE BARRIER SORTS ALL THREE, if all three are CONSISTENT;
- ONE BARRIER SORTS <the classes that pass>, otherwise.
- a_b does not enter Part C (the model uses only potential depths). Fragility comes from the stars x 1.3 for groups,
  and from Upsilon 0.4 and 0.6 for SPARC. FRAGILE if either changes a class word.

## 5. Checks (any failure means NO VERDICT, with the would-be words printed)

| check | what it must show |
|---|---|
| KA-pot | the potential integral, computed numerically, equals the deep-MOND closed form v_L^2 ln(r_ta / R_3) to 1e-3 in the limit M_b -> 1e8 Msun (g << a0 across the interval), and the Newtonian closed form for a0 -> 0 |
| KA-node | the r_ta of one node equals ISO1's `r_ta` function (xta x rM_Mpc) at the same log M_b and footing, to 1e-9 |
| KA-v* | v*(0) recomputed from a0, X = 5.41 and H0 = 67.4 equals 668.5 / 807.9 km/s to 0.1 |
| Twin T-up | v_b x 10: no cluster retains, so clusters must read INCONSISTENT (bites) |
| Twin T-down | v_b / 10: every galaxy retains, so galaxies must read INCONSISTENT (bites) |
| Second route | for 3 systems (one per class) the escape speed is recomputed with scipy quad in SI, independently of the main grid, to 1e-4 |

## 6. Review and outputs

- **Review.** An independent Opus subagent, at medium effort, reads the script against these criteria and the record's
  sources. Its findings are departures D1... in `DEPARTURES.md`.
- **Outputs:**
  - `fmc1.py` -> `fmc1.out` / `fmc1.json`;
  - `RESULT.md`, with the lane's words: Part A per limit; Part B per wall; Part C per class and footing;
  - one paragraph on what form C needs next.
- **What this lane cannot say.** It cannot say that form C works. It screens whether form C's core idea, a reflecting
  step instead of a conversion, survives the record's own numbers. The decisive open wall, W-C1, is named and not
  computed.
