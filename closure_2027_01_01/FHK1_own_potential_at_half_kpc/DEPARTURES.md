# FHK1 departures

Frozen page: f7eedad79d.

- Count-only step (positions only, no velocity read): 131,182 rows in program P's base cylinder (R_c 0.4 kpc,
  |z| <= 0.7 kpc, approximate frame), 127,173 with a single-star RV; MPD6's K2 passes. The mock size of program P is
  N = 130,000 (page section 3).
- **D1 (clerical, program J, before the data).** The coverage line prints "on Ab" (NSJ1's family name) where the
  family is this lane's Lb; the line is computed on Lb as the page says. No number changes.
- Program J's mocks (`fhk1_nsj_mocks_SABOTAGE_none.out`) passed every frozen line as written (largest mean bias J1-Full
  4.30 % on Lb, J2-Full 6.37 % on Cw; Full H0 - L0 = 80.3 / 76.8; coverage PASS); the four required sabotages bite. The
  bending wave of NSJ1's calibrated pair gives |E_N - E_S| / truth = 0.153 on L (Seg to 0.5 kpc), printed.
- Program J, information lines of the data run: variants (c) M0 [-1, 0] and (l) d <= 0.7 kpc are NOT EVALUABLE (no valid
  slice at u_mid >= 0.6625 in a hemisphere) and are left out, as the page says. The mocks' "MPD6 pooled" information
  line compares MPD6's 0.4-kpc estimator with the 0.5-kpc truth and means nothing here.
- Program P: gate PASS; sabotage S1 does not bite, so program P is NOT SOUND for this lane (page section 3); see
  ADDENDUM_A1.md (committed alone before program P read any velocity) for the information-only run.
- **D2 (information, added after program J's data were read; cannot turn a word).** At the lead's request, RESULT.md
  prints beside the measured Phi(0.5) a shown-only row for another lane's model, ASC1 (angular stiffness of the cold
  field, lambda = 1/8 fitted; commits 778140cbca, 98078e9bf0): Phi(0.5) = 417.2 (canonical) / 416.3 (alt), with n, no vote.
