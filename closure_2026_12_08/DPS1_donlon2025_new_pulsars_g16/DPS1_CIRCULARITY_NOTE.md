# DPS1 circularity note (criteria section 3), committed before the sealed file is opened

Read in the paper's method text only (arXiv:2501.03409v2, PDF sections III and IV A, and the paragraph after Fig. 2);
no table or results paragraph was printed.

**Answer: C2 only (data-calibrated); no Galactic model in the subtraction; a Galactic model in the selection cut.**

- The spin-derived acceleration is a_los = c (Pdot_s,obs - Pdot_s,Shk - Pdot_s,B) / P_s. Pdot_s,B is taken from a
  linear fit Pdot_s,B = m B_surf + b (their eq. 12). The fit's input is the "directly computed" Pdot_s,B of the D24
  binary pulsars, their eq. 6: Pdot_s,B = Pdot_s,obs - (P_s / P_b)(Pdot_b,obs - Pdot_b,GR), i.e. each D24 pulsar's
  **measured orbital acceleration**. Section IV A opens: "Since we know the true value of Ṗ_s^B for the D24 pulsars".
  So the calibration uses the older pulsars' measured accelerations (C2). The D24 set is the 69 rows' Donlon+2024
  compilation (25 of its pulsars, J2043+1711 removed) plus three new binaries.
- No potential, rotation curve or Oort constant enters eq. 6 or eq. 12 (C1 is not met for the subtraction).
- **A Galactic model does enter the selection:** the validity cuts B_surf < 3e8 G and characteristic age > 5 Gyr were
  chosen where the spin-derived accelerations agree with the gala MilkyWayPotential2022 prediction (their Fig. 3 and
  the paragraph after Fig. 2). The cut is a threshold on B_surf and age, not on each pulsar's residual.

**How this couples to the grade (stated before unsealing).**

1. Frozen rule for C2: the word is read on all new rows (DPS1's PRIMARY set) and flagged **NOT INDEPENDENT OF THE 69
   ROWS**. The calibration-independent subset (new orbital-period values) is graded beside: J1518+4904 alone inside
   3 kpc; with J0218+4232 (3.15 kpc) beside that.
2. The intercept and slope of eq. 12 carry the D24 pulsars' accelerations into every spin value, as an error common
   to all of them (scaled by 1/P_s). PSR1 found those D24 accelerations near Newton's and the halo's values and 2 to 4
   sigma short of the exact field's vertical pull; a calibration that absorbs a Galactic-field offset averaged over
   D24 would move the new values toward whatever field D24 sits on. The catalogue's per-pulsar error includes the
   model term but the grade's chi2 treats errors as independent; the correlation is not modelled.
3. The model-based cut selected a regime where spin values match a standard Newtonian-plus-halo model in aggregate.
   If it biases anything it biases toward the halo and RM-v readings and away from the exact field.
Both couplings point the same way: an EXCLUDED for the exact field on the PRIMARY set is weaker evidence than its p
says; a NOT EXCLUDED for any reading is not weakened by them.

Adopts nothing.
