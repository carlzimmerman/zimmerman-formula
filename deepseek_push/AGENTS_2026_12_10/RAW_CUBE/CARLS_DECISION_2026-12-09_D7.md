# Carl's decision, 2026-12-09: RAW_CUBE flux reference (DEPARTURES D7)

Carl's words: "Use ALFALFA 0.96"

The frozen flux check (FROZEN_CRITERIA.md, S2) compares the cube's integrated flux with a
"published 0.73 +- 0.07 Jy km/s" that has no source in the record. By Carl's decision the
reference is the ALFALFA single-dish flux of AGC 114905, 0.96 Jy km/s (Leisman et al. 2017; RAW10
re-read 0.942, `closure_2026_12_09/RAW10_g10c_raw_hi/raw10.out`), with the frozen 20 % tolerance
unchanged. Every other frozen line, the decision rule and the footings are unchanged.

Effect: the CD cube's 0.933 Jy km/s is 0.97 x the reference (inside 20 %); the C2 cube's 0.961 is
1.00 x. The check PASSES, and the frozen word follows from the decision rule.
