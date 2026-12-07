# VKZ2 stage 2 departures (PRE-RESULT, committed alone before any cube is fitted)

Criteria: `VKZ2_STAGE2_CRITERIA.md` (local 4b248c7a22, origin 8699c5b878). These are found while writing the code. No
cube has been fitted. The only check run so far is control C1 on a synthetic disc: max |model - particle cube| =
1.3 % of peak, line 3 %, PASS.

- **D1 inclination range.** F2 says i in [80, 90]. An edge-on disc tilted by 2 deg can have its near side above or
  below the plane, and the cube decides which, so i is fitted in [80, 100]. Values above 90 mean the same tilt with
  the near side flipped. The physical inclination is reported as 90 - |90 - i|. No other change.
- **D2 rotation sense.** The receding side can lie at +x or -x after the PA rotation. The sign is fixed once per
  galaxy, before pass 1, as the sign with the lower chi^2 at the pass-1 start values (SPARC V, NNLS Sigma, h = 0.3,
  sigma = 8). It carries no thickness information.
- **D3 optimiser.** F5 names scipy `least_squares` (trf). A dense Jacobian for NGC 891's fit box (about 2.2 M
  voxels x 54 parameters) is about 1 GB per fit in float64, so the same objective is minimised instead with a bounded
  Levenberg-Marquardt. It uses:
  - float32 Jacobian columns, accumulated into J^T J;
  - Marquardt scaling;
  - bounds by clipping;
  - lambda / 3 on an accepted step, lambda x 4 on a rejected one;
  - a stop at a relative chi^2 change < 1e-5 over 2 iterations, or 40 iterations per pass.

  The rule is the same for the data and every mock.
