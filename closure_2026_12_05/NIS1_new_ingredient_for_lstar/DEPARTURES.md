# NIS1 departures (2026-12-05; after the independent Opus review, before the first run)

Criteria `FROZEN_CRITERIA.md` (local 1437bfb205). The review found no formula bug: A1-A16, B1 and B2 match the
criteria, including order-one factors and units. Changes, none of which touches a formula or the word rule:

- D1 (review 3): the MUTATE run now prints whether the mutation was detected, and exits 0 only if K1 alone fails.
- D2 (review 5): K2 runs on both footings (A3 and the free-streaming length depend on the footing).
- D3 (review 6): K3 inverts both printed B1 masses (floor and 90 pc).
- D4 (review 7): B1's x2 coincidence band is labelled. It is equivalent to a quantum-Jeans length in about 15-127 pc,
  wider than the strict window, as the frozen x2 rule implies.
- D5 (review 9, 10): B2's line says the footing floor is applied to both Pal 4 and Pal 14 (the strictest reading). The
  "(screened)" label on the wide-binary prediction is dropped.
- D6 (review 12, 13): the look-elsewhere number uses the frozen 1.42 on both footings. It is labelled an expected
  number of chance hits, with P(>= 1) = 1 - exp(-N w / S) beside it.
- D7 (review 4): the per-footing words are marked provisional until the gates, and a closing line states whether they
  stand.
