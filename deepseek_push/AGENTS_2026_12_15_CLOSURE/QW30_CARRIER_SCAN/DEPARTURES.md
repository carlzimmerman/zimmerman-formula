# QW30_CARRIER_SCAN — DEPARTURES (open readings left by the frozen criteria)

- **D1.** "Each z-standardised with the Model E rows' mean and SD": for a candidate with NaN rows
  (maxsatm, meansatm, grsat when a group has no satellite, etc.) the mean and SD are taken over
  the candidate's own finite rows inside mE; the finite Model E covariates use the mE rows.
- **D2.** The T1 planted-absorber twin is run on the canonical footing only (as the criteria say
  "canonical footing" for the controls; the alt footing is reported like everything else).
- **D3.** `sq2` is z(s_q)^2 where z(s_q) is the standardised s_q (not re-standardised); the
  interactions are products of the standardised variables.
- **D4.** A candidate's Screen(g) row count n is the number of mE rows with g finite; the criteria
  allowed this ("a candidate with NaNs is screened on its own finite rows within mE").
