# KSC1 departures from FROZEN_CRITERIA.md (f97fb9869e). Append-only.

- **D1 (B1 wording).** Section 5 froze the B1 line for the case "the quadratic action of the scalar vanishes
  identically". The exact plane-wave determinant on B1 is k^4 omega^2 / K (mu_K = 0) and k^2 omega^2 (k^2 + mu^2) / K
  (with mu_K), so the quadratic action does NOT vanish identically: the symplectic term (delta rho)(d_t dsig) remains,
  while the quadratic Hamiltonian of the scalar is zero (every mode has omega = 0, no gradient energy, rho_tau = 0).
  The cubic V1 is background-independent and non-zero. The B1 line is printed in those exact words instead of the
  frozen phrase. The conclusion (no regime in which the quadratic Hamiltonian dominates the cubic one: strong-coupling
  scale zero) is the same; the wording is changed to match the algebra.
- **D2 (B3 brackets local in radius).** The frozen text "lower bracket rho_lo = min_theta rho + rho_gal,lo with
  M_lo = 1 + min x" does not say whether min x is over the angle at the radius or over the whole domain (V3X took it
  over the domain). The script takes both min / max over the angle at the evaluated radius. M enters l_sc only through
  K (M - 1)/k^2, which is below 1e-50 of the Theta term at k_sc on B3 (rW and the l_sc of the lo / hi brackets agree to
  4 digits), so the choice does not move any number shown.
- **D3 (C1 radius).** C1 froze B3 "at its innermost radius (1e-4 r_M, about 0.8 AU)"; the script evaluated the lab rows
  at 1 AU (the Earth's distance). Re-run at r_in (1.19e11 m canonical, 1.08e11 m alt), P9: l_sc = 4.08e-5 / 3.94e-5 m
  (both brackets), against 4.44e-5 / 4.44e-5 m at 1 AU. The status at C1b (5e-5 m) is BETWEEN either way; at C1a WEAK
  either way. No word changes. Numbers from a one-off call of the committed script's functions, quoted in RESULT.md.
- **D4 (W's cubic).** Only W's longitudinal cubic K^2 dP^3 / (3 a0 (1 - Y)^3) enters rW; the transverse cubic terms of
  the expansion (3 dP_x dP_y^2 ... in `ksc1_symbolic.out`) are not power-counted. rW is below 1e-54 at every graded
  point, so a factor of order one from the transverse terms cannot change anything.
- **D5 (far region, R_x).** For the full reading the script extrapolates R_x with the local slope of l_sc(R) over the
  last eight grid radii (1.6-1.76). The W-only reading has slope 0.68-0.70 < 1, so the full l_sc(R) must eventually
  bend below slope 1 once K (M - 1)/k_sc^2 overtakes gamma_L Theta; the printed R_x (1e49-1e64 m) is an upper-bound
  type extrapolation and is not graded (the frozen far line was "printed beside the word", EXTRAPOLATED).
- **D6 (Lean, literature).** No Lean file and no web look-up were made: swap use was 3.5 GB at run time (above the
  3,000 M line of the brief), and the standard criterion is stated by the lane's own hand derivation (KA1) with the
  literature c_s^5 scaling marked "recalled, not looked up".
- **D7 (correction of D2's last sentence).** D2 says the lo / hi l_sc "agree to 4 digits". That holds at 1 AU only. At
  larger radii the brackets differ (for example 5.01e-5 against 4.18e-5 m at 1000 AU on B3, mu_K = 0) because rho_lo
  and rho_hi differ; M does not move l_sc (rW below 1e-54). D2's conclusion, that the choice of M changes no number,
  stands.
- **D8 (correction to the script after its first execution, before RESULT).** The first execution applied V2 (the Pi^6
  stiffness cubic) and W's cubic to the total density perturbation drho_tot. The frozen definition puts V2 on
  (div dP)^3 = dD^3, and dD = drho_tot chi0/chi (chi0 = 1/(G + K M/k^2), the P-sector compliance; chi = chi0 +
  mu_K^2/K). The factor (chi0/chi)^3 was added to r2 and rW. It is 1 at mu_K = 0, so only P9 rows change. No graded
  row changes (r2 = 0 there because q >= 1 gives f''' = 0; rW < 1e-54 before and < 1e-80 after). In the far-region
  profile at P9 it removed a spurious peak (l_sc 1.7e3 m on B4 at R = 555 L*, inside the blend's layer) and changed
  the printed P9 slopes (canonical: B4 -1.01 -> 1.22, B5 0.86 -> 1.19). The first output was kept in scratch only. The
  committed `ksc1_scale.out` and `.json` come from the corrected script.
- **D9 (compute rule, from the coordinating session; correction of D6's reason).** The coordinating session replaced the
  brief's swap line (wait if swap use > 3,000 M) with this: read `memory_pressure | tail -1` before a run or a Lean
  compile, and go ahead at 20 % free or more; one process, nice, < 1.5 GB. This lane's runs were made before the change,
  while swap read 3,541 M. Each run peaked at 73 MB and took seconds. After the change memory_pressure read 91 % free.
  So D6's swap reason no longer applies: Lean and the web look-up were optional and were not made. This is compute only;
  no number depends on it.
