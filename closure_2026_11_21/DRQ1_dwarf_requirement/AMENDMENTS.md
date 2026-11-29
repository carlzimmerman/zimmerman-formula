# DRQ1 amendments (all POST HOC, after the first run of drq1_spec.py; none changes a rule, threshold or word)

- A1 (reporting only). After the first run, two reported lines were added to drq1_spec.py and the script re-run (outputs
  overwritten; every number printed in the first run is unchanged): (i) Delta log g at R_k/4 and R_k/2 from the
  frozen D(r) medians (section 4 asked for D(r) there; the g conversion is the same arithmetic as at R_k); (ii) the
  9.0 D_best for k = 1, 2, 3, built as the 9.0 k = 2 value times the CLA3 runs' D_k / D_2 ratio (flagged), because the
  frozen (e1) rule names 9.0 and no exact-kernel k = 1 value exists there.
- A2 (citation). drq1_words.py first cited SLR1 REQUIREMENTS.md:59-60 for "supply routes for the amount"; the phrase sits
  on lines 60-61. Corrected and re-run; no word changed.
- A3 (disclosure). drq1_words.py, which applies the frozen section-3 rules to drq1_spec.json, was written after the
  numbers existed. Its thresholds are the frozen ones (chi_ta <= 1, radius word, q <= 3, F_b floor 0.0909 and 0.01,
  0.794); record-line words carry their file:line.
