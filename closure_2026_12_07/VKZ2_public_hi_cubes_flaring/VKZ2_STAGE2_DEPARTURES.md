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

## D4 (PRE-RESULT, committed alone before any mock or real pass 2; no h or sigma has been read from any cube)

- **Grid.** The frozen K1 grid of 240 x 96 FAILED its own control C2b: AQUAL h_pred was 6.4 % off at 360 x 144 on
  NGC 5229, against a 3 % line.
- **Diagnosis.** The miss is RADIAL. The grid spans ln(r_max / r_min) of about 12, and 240 cells is too coarse for it.
  Doubling theta at 240 radial changes nothing, while 360 and 480 radial agree to about 1 %. Even the Newtonian h moved
  by 4.6 %.
- **Change.** The K1 grid becomes 480 x 96, and the C2b ladder becomes 480 x 96 vs 720 x 144 (same 3 % line).
- **Result.** C2a (Kuzmin) passes at 0.06 % (line 3 %). C2b passes at 0.97 % on NGC 5229; a side check on NGC 891 gave
  0.44 %.
- **Planted layers rebuilt.** The planted P_A / P_H layers were recomputed on the 480 x 96 grid before any mock was
  fitted. Ring values moved by up to 0.08 kpc. The superseded 240 x 96 files are kept in the cache, unused.
