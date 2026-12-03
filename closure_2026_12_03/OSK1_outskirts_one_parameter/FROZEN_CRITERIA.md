# OSK1 FROZEN CRITERIA: one multiplier on the cold dark energy outside the third caustic

Committed alone, before any script or number of this lane. On 2026-12-03 the owner answered "Yes, run it" in this
session's chat to the question "Run the one-parameter outskirts test now?". The proposal behind that question: fit
one number on the KiDS galaxy lensing only, freeze it, then predict the cluster outskirts blind and check S8 with the
same number.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field
component, never a particle. Under the owner's rule of 12-03 ("i would like our theory to follow the data"), a lane like
this one ends in a frozen-rule RECOMMENDATION. Nothing is adopted without his dated decision.

**POST HOC, not blind.**
- The hypothesis was formed after G11a (ISO1) and G13a (RTG13) were read failing short. Every dataset below was
  already seen.
- What is new is the order. m is set on KiDS galaxy lensing alone and frozen. Only then are the cluster grader and the
  shear chain run with that m.
- Two facts were measured while reading, before this file, and are disclosed:
  1. R_3/r_ta has median 0.0728 / 0.0727 (canonical / alt) over RGK1's rule-6 grid, with range 0.063-0.075 across
     log M_b 7-13.
  2. Every KiDS lens node in log M 10-11.3, z 0.1-0.5 is mode 1 (settled).

## 1. The hypothesis H_m

Let C(r) be the cold enclosed mass of rule 6's layout. Rule 6 sets:
- C(r) inside the third caustic R_3 (`x_set`), the law's own halo unscaled;
- C(r) outside R_3, the reference shape scaled to the turnaround budget (`rgk1_layout_eval.M3` mode 1; XJ1's
  `exact_fn`).

H_m keeps everything inside R_3 and multiplies the cold mass added beyond it:

    C_m(r) = C(r)                          r <= R_3
    C_m(r) = C(R_3) + m [C(r) - C(R_3)]    r >  R_3   (the layout is flat beyond r_ta, so C_m is too)

- m = 1 is the adopted form.
- m != 1 changes the turnaround budget, C_m(r_ta) = C(R_3) + m [C(r_ta) - C(R_3)].
- Baryons are untouched.

**Transfer readings** (both run; TA is primary):
- **TA, rule 6's scope.** H_m acts wherever rule 6 acts: systems below v*(z), layout modes 1 and 2. Systems faster than
  v*(z) keep the reference unchanged, as rule 6 says.
  - Clusters are faster than v*(z) (`FBR1_form_b_rows_at_p9/FROZEN_CRITERIA.md:64`). So under TA the cluster
    prediction cannot move, and step 2 reads the TA word directly from RTG13's base run.
- **TB, universal outskirts.** H_m acts in every system.
  - Where a system keeps the reference layout (clusters; mode 0 nodes; halo-model halos above v*), R_3 = rho3 r_ta,
    with rho3 = 0.0728 (fact 1; one number for both footings, within 1e-4 of each).
  - Where rule 6 acts, R_3 is the layout's own x_set (TA's).

## 2. Step 1: the fit, on KiDS galaxy lensing only (G11a)

- **Harness.** ISO1's regrade, the current G11a reading: `closure_2026_12_03/ISO1_g11a_isolation_selection/iso1_g11a.py`
  `build()`. That means:
  - KRR1's harness exec'd to its first graded run;
  - rule 6's layout via `rgk1_layout_eval.M3`;
  - FBR1 A2's counted-once fix: neighbours inside r_ta carry baryons only;
  - isolated W10 lenses and `iso1_nb_iso.npz` (W 230);
  - variant c, sup R6cX.
- **The one change.** `M3_rule6` returns C_m in place of C. Neighbours outside r_ta are built with the same function, so
  they carry the same m. That is H_m applied consistently, not a second choice.
- **Statistic.** KRR1's `grade` chi^2 of the CENTRAL corner (full covariance, its n points), per footing.
  - m is scanned on a log grid from 0.25 to 8 (31 points, both transfers).
  - Then golden-section on [0.25, 8] to 1e-4 in m, for TA.
  - Reported: m-hat, the 1 sigma interval (Delta chi^2 = 1), chi^2_min / n, p with n - 1 degrees of freedom, group
    log A and sigma at m-hat, and UNCORRECTED and FAVOURABLE at m-hat (information).
- **Words per footing:**
  - FIT ADEQUATE: at m-hat, KRR1's pass rule holds on the CENTRAL corner (every group within 2 sigma of A = 1, and
    p >= 0.01 with n - 1 degrees of freedom).
  - FIT INADEQUATE: otherwise.
  - If the chi^2 minimum lies on a grid edge, the word is FIT AT EDGE, and steps 2-3 use the edge value for information
    only.
- **Checks:**
  - **KA1:** m = 1 reproduces ISO1's CENTRAL chi^2 (199.1118 / 195.8267 to 1e-9 relative).
  - **KA2:** C_m = C exactly for r <= R_3, at every m.
  - **Bite:** m = 2 moves the 1.3-2.7 Mpc group by more than 0.03 dex, or the check FAILS (the patch would not reach
    the data).
  - **Second route:** golden-section and grid agree on m-hat to within one grid step.

## 3. Step 2: the cluster prediction with m-hat frozen (G13a)

- **Harness.** RTG13's driver of ZN4's own grader (`RTG13_red_team_cluster_shear/rtg13_grade.py`: ZN1's `zn1_grade.py`
  with ZN4's substitutions and `zn4_shapes.json`), BASE gas (+0.005 dex), both f* (0.034, 0.0615), both h cells.
- **TB.** ZN1's cold-mass function `zn1_fn` is wrapped by a text appended after `zn3_def.py` in the grader's `_d`
  string: f_m(r) = f(r) for r <= R_3, else f(R_3) + m [f(r) - f(R_3)], with R_3 = rho3 * pp["rta"].
- **The m values.** m-hat per footing, and the ends of its 1 sigma interval. The footing's own m-hat is read on that
  footing's cells (the grader runs both footings from one run; they are read separately, never pooled).
- **TA.** No run is needed: clusters keep the reference, so Z equals RTG13's base cells (+4.408 / +4.407, and so on).
- **Statistic.** ZN4's Z = (A - pred)/s on G-OUT-M3 (the outer band of the heaviest tercile). The frozen line is
  |Z| <= 2 in both h cells at an f*.
- **Words per footing:**

  | word | when |
  |---|---|
  | REPAIRED | -2 <= Z <= 2 in both h cells at both f* |
  | F*-DEPENDENT | that holds at one f* |
  | OVERSHOOTS | Z < -2 in both h cells at both f*: the model now lies above the data |
  | NOT REPAIRED | otherwise |

  G-OUT-Mall, G-OUT-M1/M2 and G-IN cells are reported beside it as information.
- **Checks:**
  - **KA3:** m = 1 through the wrapper reproduces ZN4's committed Z exactly (max |d| <= 1e-9).
  - **Bite:** m = 2 moves G-OUT-M3's pred by more than 2 %.
  - **Second route:** pred is linear in m to good accuracy (the cold outskirts enter the stack linearly). Linear
    interpolation between m = 1 and m = 2 must give the m-hat pred within 1 % of the direct run, or the difference is
    reported and the direct run governs.

## 4. Step 3: S8 with the same number (the KiDS cosmic-shear amplitude)

- **Harness.** WLJ2's halo model (`closure_2026_11_14/WLJ2_power_and_lensing_amplitude_exact_junction/wlj2_hm.py`), case
  Ec3. That case is the law exact inside the third caustic, rule 6's layout.
- **The added case "Ec3m".** It is `lay_exact` with the branch beyond R_set multiplied by m:
  bar + CB[i] + m t (CR - CR[i]).
  - Under TA, halos above v* keep the reference.
  - Under TB, reference halos get C_m with R_3 = rho3 r_ta.
  - z = 0 ratios, held in z (WLJ2's primary).
- **Shear step.** WLJ2's shear step (`wlj2_shear.py`, CO2's P4 fit on raw KiDS-1000) gives
  T1 = pinned sigma8 minus KiDS's best sigma8, in KiDS widths, for Ec3 and for Ec3m at m-hat. The statistic is
  Delta T1 = T1(Ec3m) - T1(Ec3).
- **Words per footing (WLJ2's T1 floor, 0.02):**

  | word | when |
  |---|---|
  | S8 GAP WORSENS | Delta T1 > +0.02 |
  | S8 GAP EASES | Delta T1 < -0.02 |
  | LEAVES UNCHANGED | otherwise |

- **Mass budget (reported with the word).** The halo model's two-halo integral at k -> 0, I(k_min), with and without m.
  If I exceeds its m = 1 value by more than 1 %, the line reads MASS BUDGET EXCEEDED: H_m puts more cold mass in halos
  than the background holds at 5.41 times the baryons. This is a property of H_m, stated, not a separate gate.
- **Checks:**
  - **KA4:** Ec3 at m = 1 through the patched `lay_exact` reproduces `wlj2_hm.json`'s stored Ec3 ratios at z 0 to 1e-12,
    and T1(Ec3) reproduces WLJ2's stored value to 1e-3.
  - **Bite:** Ec3m at m = 2 moves R_tot at k = 1 h/Mpc by more than 1 %.

## 5. Lane word (per footing, never pooled; TA primary, TB reported beside it)

| word | when |
|---|---|
| ONE NUMBER WORKS (RECOMMENDATION TO THE OWNER, NOT ADOPTED) | FIT ADEQUATE, clusters REPAIRED or F*-DEPENDENT, S8 not WORSENS, and budget not exceeded |
| ONE NUMBER FIXES LENSING BUT BREAKS S8 | FIT ADEQUATE and clusters REPAIRED / F*-DEPENDENT, but S8 GAP WORSENS or MASS BUDGET EXCEEDED |
| ONE NUMBER DOES NOT CARRY TO CLUSTERS | FIT ADEQUATE, clusters NOT REPAIRED or OVERSHOOTS |
| ONE NUMBER CANNOT FIT KIDS | FIT INADEQUATE or FIT AT EDGE; steps 2-3 still run at m-hat, for information |

Under TA the cluster step cannot move (rule 6 leaves clusters alone). So TA can reach ONE NUMBER WORKS only if RTG13's
base is already repaired, which it is not. That is stated now, so TB carries the cluster question.

## 6. Compute, files, conduct

- **Compute:** nice 17, one thread, at most two processes. Heavy stages are checkpointed or restartable. The DR4CS1 and
  wide-binary lanes keep priority.
- **Files:** every output in this folder, prefix `osk1_`. Logs are redacted of local paths before commit.
- **Read-only:** frozen files of other lanes are imported or exec'd read-only and never edited.
- **Second look:** an independent subagent (Opus) reviews the three patches against their sources before the result
  is written.
- **Commits:** explicit paths. Pushed by replay.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
