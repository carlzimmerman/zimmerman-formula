# TLT1 departures

Criteria: FROZEN_CRITERIA.md (local 43a1b8bf17; committed alone before any TLT1 code or number).

- **D1 (with the code, before any K2 number):** Iorio+2017's mean PA follows its own sense convention; FM v1's PA is
  the receding major axis east of north, bounded within 45 deg of the moment-1 PA. K2 (ii) therefore holds the PA at
  Iorio's value or Iorio's + 180 deg, whichever lies within 90 deg of the moment-1 receding PA (a sense choice only; the
  axis is Iorio's). The tilt is Iorio's mean inclination unchanged.

- **D2 (machine rule, after 14 calibration mocks and before any assembly):** each mock worker peaks at 2.2 GB RSS (2.1
  GB logged), so two workers could pass the 4 GB lane cap. The mock pool was stopped by SIGTERM (14 mocks
  checkpointed) and resumed with ONE worker; K2 (one process, LITTLE THINGS cubes) runs first, alone. Seeds are per
  mock, so no number depends on the worker count. Section 7's "two worker processes" is replaced by one.
- **D3 (information, from the data run):** the record's two AGC 114905 C+D cubes (CUBE_CD 1.2 mJy and RAW_CUBE) have
  different sha256 but give identical (a) and (b) readings to the printed digit; both are shown, neither enters a median.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
