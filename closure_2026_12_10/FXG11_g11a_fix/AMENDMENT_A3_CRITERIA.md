# FXG11 A3 FROZEN CRITERIA: the baryon-budget law (charge tied to the baryons a halo had before feedback)

2026-12-11. Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and
L* FITTED. Footings never pooled (canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2). Committed alone, before any A3
script, Lean file or graded number. The proposal is an outside suggestion (untrusted); it is graded, not adopted.

## 0. The proposal

Q(M) = Q_base(M_b,obs) * s / f_b,obs(M), with s = Omega_b / Omega_m and f_b,obs = M_b,obs / M_tot. The claim is that
it boosts groups 2-3.5x, tends to 1 for X-COP, moves no charge across r_ta, and leaves a1 and SPARC alone.

## 1. Checks before grading (read from the record before freezing; stated here, then proved or computed)

**(1) Derivable from (A) / rule 5?** Read before freezing:
- Rule 5 is postulate P15 (DRV1 SPINE S15): a hot system holds X times the baryons that fell into it. It is not a
  solution of action (A).
- Rule 6's region identity is used by FXG11 A2's budget and by FDP1: M_ta = (1 + 1/C) X M_b, with C = 5.41. With
  s = 1/(1 + C), this gives C s M_ta = X M_b. So rule 6 already charges each turnaround region with C times that
  region's cosmic-share (original) baryons. Lean will prove the identity.
- The proposal's premise is that charge is set by the original baryons at the cosmic share. That premise is already
  rule 6 at the region level, so it is not new physics.
- What is new is the factor on top of it, and which mass sets the original baryons. That is a new assumption, not
  derived from (A).
- Two readings are graded; neither is preferred:
  - **Reading A (literal).** Q = b Q_rule6, with b = s / f_b,obs. Lean will show that the charge per original baryon
    of the region is C b > C wherever b > 1. Against the halo's own original baryons b M_b it is X.
  - **Reading B (the premise at the halo).** Q_total = C s M_halo, i.e. C times the halo's original baryons. Lean
    will show that Q_B < X M_b whenever M_halo < M_ta, so the group charge falls below the record's.

**(2) f_b,obs on disk?** Read before freezing:
- **KiDS lenses and SPARC.** No baryon-fraction relation is on disk. Stellar-to-halo relations are: Moster 2013
  (M200c) and Behroozi 2013 (M_vir) are coded in `particle_path_a/PA7_forward_halo_compiler_sparc/pa7.py`
  (`lms_moster`, `lms_behroozi`, `mvir_of_m200` with c_rel "DM", h 0.674).
  - These are LCDM abundance matching. The record flags them as not framework-native (RETRACTIONS 2026-09-02). They
    are used here as the only relation on disk, and disclosed.
  - KiDS: M_b,obs is the harness's own, 10^(lmG_med + 0.095 + fe FIMF). The stellar part (without the 0.095 dex
    term) enters the SHMR. f_b,obs = M_b,obs / M200c.
  - SPARC: M_* = Upsilon L36 on QX8's Upsilon grid, M_b,obs = M_* + 1.33 MHI, f_b,obs = M_b,obs / M200c.
- **X-COP.** On disk (XCV1's loader, RB1's builder): `real_research/data/xcop/*_fgas_profile.fits` (MGAS),
  `*_mstar.fits` and `*_hydro_mass.fits` (M_FORW), with R500 from `xcop_r500_ettori2019.json`.
  f_b,obs(R500) = (M_gas + M_*)(R500) / M_HSE(R500), interpolated log-log. Clusters without a stellar file use gas
  only (disclosed).
- **Primary relation:** Moster 2013, read as M200c of PA7's code. The Behroozi 2013 bracket (M_vir to M200c through
  PA7's `mvir_of_m200`, "DM") is printed and carries no word.

## 2. Arms (no number fitted)

For each KiDS bin and footing, the record's rule-6 node gives (X, x_set, x_ta, C_in). The cold profile is C0(x) =
M0(r)/M_b - 1, with M0 = the harness's `M3_formB`. Two layouts:
- **T (total only).** The law stays local:
  - for x <= x_set, C = min(Mph(x), X_e);
  - for x > x_set, C = C_in' + (C0(x) - C0(x_set)) (X_e - C_in') / (X - C0(x_set)), with C_in' = min(Mph(x_set), X_e).

  The shape is rule 6's, the total is X_e, and r_ta is the record's.
- **P (profile).** C = (X_e / X) C0(x) everywhere, inner phantom included.

X_e = b X for reading A and X_e = C s M200c / M_b,obs for reading B. This gives four arms: A-T, A-P, B-T and B-P.

## 3. Grades (both footings, never pooled)

- **G11a.** KRR (B21) W1, registered: pass = all five groups (G100, G200, G300, G1M, G3M) inside 2 sigma and
  chi2 <= 73.68. Also printed: raw K1000 D7 W1, GRADE-S (line 68.71, p >= 0.01, groups); G1M and G3M; W0 cells as
  information.
- **G10a (SPARC), QX8 algebraic grader** as KGD1 ran it, Upsilon free per galaxy on QX8's grid. Prediction
  g = g_N (1 + k (nu - 1)), with:
  - k = X_e / X for P;
  - k = min(Mph(x), X_e) / Mph(x) for T, where x = R / r_M and r_M is from M_b,obs at that Upsilon (a point-mass
    reading of the cap; disclosed).

  Here X_e is per galaxy, at each Upsilon. Line: rms <= 0.0660 / 0.0658 and median Upsilon in [0.50, 0.80], or no
  further outside that band than the record's own (alt's record is 0.44). **G10a FAILS** if the arm breaks this
  where the record (K0: 0.0541 / 0.52, 0.0537 / 0.44) does not; otherwise PASSES.
- **Budget (FDP1, origin b5a2b2fa16).** BROKEN if the charge per original baryon of the region exceeds C in any graded
  system, otherwise WITHIN. Lean gives the word for each reading. The numbers are printed for the KiDS bins and SPARC.
- **X-COP.** b per cluster at R500 is printed. **UNMOVED** if every |b - 1| <= 0.10 (the cluster charge changes by
  10 % or less, so the record's word stands). Otherwise NOT EVALUABLE (no X-COP harness in this lane), with the
  median b.

## 4. Words

Per arm and footing:
- **BARYON-BUDGET LAW PASSES G11a** iff KRR W1 passes, the budget is WITHIN, and G10a passes.
- Otherwise **FAILS (rows)**, listing the failing rows among G11a (KRR W1), budget, G10a, and X-COP when it is not
  UNMOVED.

The overall word per footing is the best arm's: PASSES if any arm passes. Otherwise FAILS, with each arm's rows.
NOT EVALUABLE applies only if a needed relation is missing; none is, per (2).

## 5. Controls and twins

- K0: with b = 1 (X_e = X), arms A-T and A-P must reproduce chi2 199.1117588282 / 195.8266541520 to 1e-9, and the
  QX8 K0 values to 6e-4. PA7's SHMR tables must match the lane's copy exactly (exec of PA7's block).
- MUTATE (code, one-sided): replace b by 1 / b in A-T. The canonical KRR W1 chi2 must move by more than 1 from A-T's.
- Lean: the identities in (1), plus the words by `decide` from the printed numbers. Standard axioms, zero sorry.
- Lean MUTATE twin: A-T's canonical chi2 set one below the line. It must fail.
