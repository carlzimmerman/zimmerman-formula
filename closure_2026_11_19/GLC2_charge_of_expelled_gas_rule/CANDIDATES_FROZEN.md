# GLC2 frozen candidates: the cold charge of a cluster or group that has expelled gas

Lane GLC2, 2026-11-19. Written BEFORE any GLC2 grading script existed and BEFORE any GLC2 model-vs-data number. Hashes and UTC
time in `FROZEN_SHA256.txt`. Amendments go in `AMENDMENTS.md` before the result they affect.
The lane is not blind: CAG2, CAG3, CAG5, ESH1, GPC1, SBC1, K2B1, K2S1 results are known (numbers quoted below).
kappa = 1/2 and X FITTED. Cold dark energy is a gravitating field component, never a particle. Not theory closed.
Every candidate is a candidate, NOT ADOPTED. No rule is proposed for adoption. Nothing edits the scorecard, any row or
`project_apeiron`. Nothing is committed. Owner's rule of engagement: assume the law is right, build the better explanation,
same rules for LCDM.

## 1. Derivation from the record's own principles (theory side; no number from data)

**(a) What the record says the charge is.** THEORY_ASSEMBLED_2026-11-10 section 1, line 5 ("counted once"): "A halo is made
of the charge its region brought: for a galaxy the dust inside the Lagrangian sphere of its turnaround shell, 59.5 M_b at
every mass (PD1); for a hot system 5.41 times the baryons that fell in (RB1) ... A body that brought no charge has no halo."
Line 2: the charge is a conserved current. So the stated rule is C = X x B_in, with B_in = baryons that FELL IN, not baryons
retained.

**(b) What the galaxy branch already does.** PD1's share = rho_bar_d (4 pi / 3) x_ta^3 + R M_b: the cold dust of the whole
Lagrangian sphere of the turnaround shell (seed M_b (1 + R)). That dust is X times the baryons of the same sphere, about
59.5 / 5.41 = 11 times the retained central baryons. So the galaxy branch counts charge on every baryon the patch brought,
and only EXPRESSES it per retained central baryon (Xsh 59.49 / 59.50 at z 0, 55.72 at z >= 1; FRZ1, mass-budget handoff
2026-11-14). The forest / halo-list lanes (FRZ1, FZS1, JNT2) take the halo's total mass as input and lay out the cosmic
share (1 - FB) M_ta; they conserve the patch to 6.7e-16. There, B_in = FB M_ta is given by the input mass.

**(c) What the cluster path does instead.** Form B's cluster path (X73 `_gc2_ext`, ZN1 "fs" mode) sets the cold dark energy to
X_nat M_b(< R2) inside the fair-share R2 and X_nat M_b,tot at r_ta, with M_b = (1 + f*) M_gas built from the MEASURED,
RETAINED gas (K2S1: M_b,tot = 4.31 M_gas500, d ln M_b,tot / d ln M_gas = 1.18). That substitutes "retained" for "fell in".
The substitution is exact only for a closed box. RB1 gate 1 measures f_ret = X M_b,obs / (M_dyn - M_b,obs): X-COP 0.96-1.10
(at the ceiling), groups 0.60. So the record itself says rich clusters are closed and groups are not.

**(d) What happens to the charge when gas leaves (forced).**
1. Conservation (rule 5, line 2): the charge laid down at infall cannot be destroyed by moving baryons. Expelling gas after
   infall leaves C = X B_in. ("Debris that brought no charge: Newton" is the same rule read the other way: charge is set by
   what was brought, not by what is there now.)
2. Collisionless (Bullet, RB1 gate 4, CAG3 K2's principle): the charge does not follow the gas. Its radial layout is the
   layout of the patch at infall, i.e. the record's layout evaluated for the baryons that fell in. The response of a
   collisionless component to losing a gas fraction of a few per cent of the total mass is second order and is dropped.
3. The baryon term is what is there now (the retained gas and the stars).
4. Hence, with lambda = B_in / B_ret (on the record's layout, B_in taken to share the retained profile's shape):
   **M(< r) = M_b,ret(< r) + lambda x C_record(< r)**, C_record the record's cluster-path cold function. lambda >= 1 always
   (rule 5 inequality: a baryon cannot be retained without having fallen in). No new constant; lambda is a measured
   quantity, not a parameter. The galaxy branch is unchanged (it already counts B_in through the Lagrangian sphere).

**(e) The question is therefore purely observational: what fixes B_in for a real cluster?**
- B_in = stars + retained gas + expelled gas. Stars and retained gas are measured. The expelled gas is not: no census from
  R500 to r_ta exists for these clusters (the record's own open test, THEORY_ASSEMBLED section 5).
- Total mass: B_in = M_tot / (1 + X). Predicts lensing = the input mass. NOT PREDICTIVE.
- Stars: stars are collisionless and are not expelled. If the stellar share of fell-in baryons is the same in clusters that
  kept their gas and in those that lost it, B_in = M* / eps_c, eps_c fixed at the record's closed-box class (X-COP, RB1).
  That is a closure ASSUMPTION (no new free constant, but eps_c is measured on X-COP, which then is not an independent key).
- Energy / entropy: the expelled mass = injected energy / binding energy per unit mass needs a feedback efficiency (a new
  constant) or an entropy baseline calibrated on LCDM simulations (not record-native). Not forced.
- Chemistry (DG1's route for dwarfs): ICM metal mass vs the stars' yield gives the metal-rich gas that left. Needs per-cluster
  ICM abundances and a yield; none on disk for the graded samples.

## 2. Candidates (at most four; all NOT ADOPTED; code `glc2_rules.py`, mode "LAM", hook on zn1_fn "fs" mode only)

| id | B_in from | lambda | rationale | how it is judged |
|---|---|---|---|---|
| G1 FELLIN-MASS | total mass (lensing-calibrated or hydrostatic) | (M_tot / (1 + X)) / B_ret | closure on the patch's cosmic share (as FRZ1 / FZS1 / JNT2 do with halo-list masses) | **NOT PREDICTIVE** by definition: the lensing prediction is the input mass. Not graded. |
| G2 STAR-CLOSURE | measured stars, eps_c from X-COP | max(1, s / s_c), s = f* / (1 + f*) of the cluster, s_c = f*_XCOP / (1 + f*_XCOP) under the SAME stellar rule | stars are not expelled; X-COP is the record's closed-box class (RB1 f_ret ~ 1) | graded on every key below |
| G3 ENERGY | feedback energy / binding energy | needs an efficiency | expelled mass from energy | **NOT PREDICTIVE** (a new constant would be needed). Not graded. |
| G4 CHEMISTRY | ICM metal deficit vs stellar yield | needs per-cluster Z_ICM | DG1-type history | **NO VERDICT** (no data on disk). Not graded; named as a deciding observable. |

G2 details (frozen):
- s_c: primary 0.1211 / 1.1211 (SBC1 X-COP median `fs_primary`); for each bracket the X-COP median under that bracket's rule
  (icl0 `fs_A22_icl0` 0.1175; icl40 `fs_A22_icl40` 0.1645; IMF x 1.5 / x 1.78: primary x 1.5 / x 10^0.25; K18 reported:
  `fs_K18rel` 0.0902).
- At the record's stars (one f* 0.034 everywhere, X-COP file 0.0615): s <= s_c for every cluster, so lambda = 1 and G2 IS the
  record exactly. Stated from the definition; confirmed by one in-process HSC cell (f* 0.034 with s_c from 0.0615: diff 0).
- lambda per cluster from that cluster's own f* (the value the grader passes, read in-process from `NS["FSTAR_INJ"]`); in
  the record grader (one f* per job) lambda = lambda(job f*), with jobs run AT the reading f* values (no interpolation across
  the max() kink): KiDS median, M3 tercile, X-COP median, per bracket.
- MUTATE: the change applied with the opposite sign, cold = max((2 - lambda) C_record, 0) (CAG3's rule).

**Reported diagnostic D1 (post hoc by nature, never a word):** on ESH1's H-Z stack at primary stars, the uniform lambda that
would bring L_out to 0 (lambda grid 1.0, 1.25, 1.5, 1.75, 2.0, 2.5), and the same for LoCuSS / CCCP, to show what G1 would
need to be.

## 3. Keys (both footings canonical a0 9.3603e-11 / alt 1.1312e-10; both h 0.672 / 0.686; never pooled)
Verbatim K2S1's keys and words (K2S1 FROZEN_CRITERIA.md sections "Keys" and "Words per key"), with G2 in place of K2:
1. HSC (ESH1 grader, read only): H-Z combined L_out (1.9-3.05 Mpc), L_anc (0.5-1.4 Mpc), shape A; H-A all 63 cross-check.
2. CAG2: LoCuSS, CCCP, CLASH, XXL L_S. 3. CAG5: SPT x HST; eFEDS 2e14 and 5e13 at z 0.35.
4. Record grader (CAG3's KiDS driver, SBC1's A2 c_f-table path, this lane's rules file): all 15 KiDS keys at the X7 median f*
   (0.323), row 20 = G-OUT-M3 at the median AND at the heavy tercile's f* (0.222); X-COP |mean| <= 0.05, rms <= 0.10 at X-COP's
   median f*; groups |Z| <= 2; SPARC grader output byte-identical (sorted JSON) to SBC1's BASE_0.034 job.
5. Rows 35 / 37 and the galaxy branch: untouched if the hook is reachable only through zn1_fn "fs" mode (K2S1's grep, repeated).
Base-passing keys for BREAKS: as K2S1 (record law at both record f*, all cells). Base words for samples: CAG2 / CAG5 results.
Words per key, overall word, STRAINS qualifier and FRAGILE flag: K2S1's definitions verbatim. Overall word NO VERDICT if a
known-answer check fails or MUTATE does not bite (frozen: HSC L_out, every cell, mutant moves the opposite way by >= half).
Overall words available: CLOSES / PARTLY / BREAKS <keys> / NOT PREDICTIVE / NO VERDICT, FRAGILE flag.

**Independence flag:** for G2 the X-COP key is not independent (s_c is X-COP's own stellar share, lambda(f*_XCOP) = 1).
**Circularity flag:** where stars come from a relation in M500 (A22 for HSC, CCCP, CLASH, XXL, eFEDS, KiDS), B_in = M* / eps_c
carries M500^0.85 from a lensing-calibrated mass. Direct-star samples: LoCuSS (L_K), SPT (Chiu+18), X-COP (K18, 4 clusters).

## 4. Known-answer checks (frozen)
- KA1: hook mode off reproduces the record (HSC L_out at f* 0.034 = ESH1 +0.2392; |d| <= 1e-6).
- KA2: base at measured stars reproduces SBC1 (H, LoCuSS, CCCP, CLASH, XXL, SPT, eFEDS 2e14; |d| <= 1e-4); CAG2 LoCuSS
  base +0.0158 at f* 0.034 is part of SBC1's KA2.
- KA3: record grader, G2 job with lambda forced to 1 (mode off) at f* 0.30 equals SBC1's cached BASE_0.30 (max |dZ| <= 0.005,
  X-COP mean |d| <= 0.001); KiDS base G-OUT-M3 at 0.034 = +4.41 / +4.07 and X-COP +0.013 (from SBC1's BASE_0.034, quoted).
- KA4: G2 at record stars equals base (|d| <= 1e-6) on the HSC cell.

## 5. Hand estimate (before any run)
s_c = 0.108. HSC median f* 0.23: lambda ~ 1.7; cold is 82-87 % of the signal, so +0.20 dex on SBC1's +0.152 -> L_out ~ -0.05,
L_anc ~ -0.08 (overshoot, NO VERDICT over 2 or FAILS LOW). LoCuSS / CCCP / CLASH (f* 0.09-0.14): lambda 1.0-1.15 -> -0.03 to
-0.06, STRAINS likely. SPT ~ PASSES. XXL (f* 0.38): lambda ~2.5 -> about -0.35, FAILS LOW (base NO VERDICT, so not a BREAK).
eFEDS 2e14 (f* ~0.3): ~ 0.0, PASSES; 5e13 ~ PASSES. KiDS (f* 0.323): lambda 2.26 -> predictions up ~0.3 dex: G-OUT-all,
G-IN-all and the MID keys BREAK (Z << -2); row 20 overshoots. X-COP unchanged (PASSES, not independent).
**Expected: BREAKS KiDS G-OUT-all (and more KiDS keys); STRAINS LoCuSS / CCCP. Not FRAGILE on the BREAKS side.**
The stars rise toward low mass faster than the gas loss the lensing needs.
