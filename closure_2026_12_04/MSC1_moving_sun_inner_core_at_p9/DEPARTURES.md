# MSC1 departures (append-only)

Criteria: FROZEN_CRITERIA.md (03bb40e66a).

- **N1 (note, not a departure; before any number).** The first core-mode launch (KA2 static, coarse) stopped at start-up
  with a Python error (a duplicated keyword `qw` in the run's info record). Renamed to `qw_used`; no step had run and
  no number existed. No frozen line touched.
- **N2 (note).** KA3 prints a numpy overflow warning: the finite-volume radial weight r^(l+3) overflows for l near 24
  on shells out at u x 230 Myr (3e11 R_A). Those shells are exterior to Saturn and their interior weight is never
  summed; the graded l = 2 value is unaffected (KA3 rel -4.6e-5).
- **D1 (twin T1 rung; after the first T1 grade was seen).** FROZEN_CRITERIA section 8 runs T1 "on coarse", but KA2's
  profile line (c) applies "on medium and fine" (section 7), so on coarse alone KA2 cannot fail through (c) and the
  first grade read KA2_T1 PASS although the planted core had collapsed (median |q / q_hs - 1| = 1.00 on coarse, against
  3.4e-4 for the base). T1 was therefore also run on medium (the KA2 configuration, where line (c) applies); there
  KA2_T1 FAILS (median 1.00). The base KA2 and every line are unchanged. `msc1_grade.py` ka2(T1) now reads coarse and
  medium.
