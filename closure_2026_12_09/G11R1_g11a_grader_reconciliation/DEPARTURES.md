# G11R1 departures from FROZEN_CRITERIA.md

## D1 (post hoc, information only; written after the main run, before this script ran)

The main run (`g11r1.py`) found that on chain A no non-negative shell profile scaled by M_b closes G11a even alone
(best chi2 98.7 / 95.1 under T, 113.1 / 109.6 under L; G300 stays 2.4-3.1 sigma short). To say whether ANY profile closes
G11a on chain A, `g11r1_info_d1.py` adds one inner shell (0.1-0.3 Mpc) to the six frozen shells and frees the amplitudes
per lens mass bin (block-diagonal: bin b's rows depend only on bin b's stack, its neighbours and its host). L scaling,
chain W1, NNLS on chi2 alone. No word depends on it; the frozen words come from the main run.

## D2 (wording, no number changes)

The brief quoted G13a's need as "about +25 %". The record's ZN4 cell needs +49.9 % / +48.6 % in the outer shear to
reach Z_out = 0 and +27.3 % / +24.7 % to reach the line Z_out = +2 (need x (1 - 2 / Z_out,0)). Section 4's factor k is defined at Z_out = 0 as frozen;
the RESULT also prints k at the line (Z_out = +2), computed from the same linear coefficients.

## D3 (SLSQP)

The SLSQP solves in section 4 never found a point feasible under the linear proxy (the proxy chi2 floor, 98.7-113.1, is
above the p = 0.01 line 73.7 on 48 points), so each returned the lowest-chi2 start, which equals the NNLS point. The
words rest on the full-harness regrades of those points, as frozen.
