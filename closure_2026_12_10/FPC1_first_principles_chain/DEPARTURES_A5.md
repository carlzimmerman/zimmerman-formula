# FPC1 addendum A5 — departures

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

1. **Ratio values (reading (ii)).** The reading's rough ~9e12 (P9) and ~7e8 (BBN floor) are a factor 2 high: they drop
   the 1/2 of the half-gap bound. Independent SI arithmetic gives 4.478e12 and 3.539e8; the Lean thresholds are
   4e12 and 3e8 (pi bounded by 3.15). The conclusion (many orders above the operator) is unchanged.
2. **The named condition is sharper than "C cancels at one radius only".** `L5_cold_iff_muK_zero`: for any field with
   Phi' > 0, ColdTermAbsent on r > 0 holds iff mu_K = 0; two radii with different Phi already force it
   (`L5_cold_forces_zero`). Reading (iii)'s condition is therefore "mu_K = 0 on the region", not a choice of C.
3. **P16 read.** `DRV1.P16Joint` does not contain the condition (proved: `L5_P16_not_enough`). The condition is rule 6
   (FORM6's wording) written at the static equation, a reading of P16, not a new physical assumption beyond rule 6;
   but its content inside (A) is switching (A)'s single constant mu_K off inside R_3, which (A) cannot do. A Lean
   bridge from P16Joint to the static equation would need a new field; none is added here.
4. **Stiffness dependence.** The obstruction holds at P9 and at the BBN floor; at the KiDS-host ceiling 0.063 per Mpc
   (v3s's own dust range) the same bound is 1.8e-8 of the operator (`L4_KiDS_ratio`), i.e. negligible. That range is
   excluded by BBN (RPS1: ACTION_ONLY EMPTY). Added as a control; not in the reading.
5. **Both branches at once.** L2 is stated with abs(Phi') and holds for every Phi (Mathlib `deriv` semantics), so the
   mirrored branch Phi' < 0 is covered; the explicit branch formula is given on Phi' > 0 (`aqual_flux_deriv_pos`).
6. **Function-level EL only.** The EL is dL/dPhi - d/dx(dL/dp) built from `deriv`. The stationarity of the integral
   action with the mass term (ELV1's `stationary_iff_EL` covers sources linear in Phi only) is not proved here.
7. **Background offset C** is carried in L_static (+mu_K^2 (Phi + C)^2/(2K)); J3 has C = 0. With C = 0 every statement
   reduces to J3's.
8. **Imports.** FPC1 imported from a scratch olean (`fpc1_a5_olean`), as A1 / A2 did; nothing re-proved locally
   except the instances.
