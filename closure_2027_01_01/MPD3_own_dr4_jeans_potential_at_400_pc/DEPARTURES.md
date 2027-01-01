# MPD3 departures

Frozen page: 2fbbb717b0.

- **D1 (written after the first mock run and before any DR4 star of this lane was read).** As frozen, K1 FAILS: mock A
  gives 267.6 against 300 (-10.8 %) and mock B 414.9 against 450 (-7.8 %); the separation passes (147 > 100). The run is
  kept as `mpd3_mocks_AS_FROZEN.out`. By the letter of the page the frozen estimator is NOT SOUND.
  Cause, found on mock A only (diagnostic scripts outside the lane, mocks only): KZD1's Monte Carlo effective volume
  draws 2e7 points in a 2,000 kpc^3 box, so the lowest 50-pc slices (0.004 and 0.017 kpc^3) get about 36 and 170
  points; the density there came out 22 % and 13 % low against the mock's truth, and the fit carried that into K_z near
  the plane (14.5 against the true 19.2 at 0.1 kpc). The dispersions and the density above 0.1 kpc were within the
  noise. KZD1's slices start at 0.2 kpc and were not touched by this.
  Change: the effective volume is computed slice by slice, 1e6 points drawn uniformly in a box that encloses each slice
  (both signs of z), with the same cuts (|b|, d_max, annulus, z_sun, hemisphere) applied through KZD1's `galactocentric`.
  Nothing else changes. Added before the rerun, as a further check not on the page: mock C, Phi(0.4) = 380 with
  D = 0.1 kpc (a sharper potential) and seed 3; it must also pass the 5 % line, and the floor is the largest bias of
  A, B and C. The word is read with D1 and stated beside "NOT SOUND as frozen".

- **D2 (written after D1's mock rerun and before any DR4 star of this lane was read).** With D1's volume the frozen
  estimator still fails K1: mock A -8.9 %, mock B -5.9 %, mock C -25 % (`mpd3_mocks_SABOTAGE_none.out` of the D1 run
  is replaced by the run below; its lines are kept here). Cause: the two-sech^2 fit cannot follow a potential that
  rises fast within 100 pc, and the lowest slice holds about 200 stars (|b| >= 20 deg leaves little volume near the
  plane), so any estimator of Phi from 0 to 0.1 kpc is noisy or biased. On mocks only (diagnostics outside the lane):
  even polynomials were worse; a form-free integration of dPhi = -dP/nu was nearly unbiased but noisy from 0 to 0.1 kpc.
  **Change.** The scored quantity becomes the segment Seg_J = Phi(0.4) - Phi(0.1), estimated form-free:
  Seg = -[s2(0.4) - s2(0.1)] - integral from 0.1 to 0.4 of s2(z) d ln nu/dz dz - integral of T dz, with s2 = <v_z^2>
  fitted by an even quartic over the valid slices with z_mid <= 0.8 kpc (weights 1/error), ln nu by a cubic in z over the
  slices with 0.025 <= z_mid <= 0.475 (weights sqrt(N)), T the tilt term as on the page. The model side is ODF1's same
  segment on all 25 of MPD2's way-S counts (`mpd3_models.py`, MPD2's program imported unchanged, f = 1): smallest
  341.6 (canonical) and 361.1 (alt), both the "high" row on McKee's count over the whole galaxy. Baryons alone:
  211.2 to 280.8.
  **Mock check (seen before this line was written; mocks only):** five seeds (11 to 15) each of A, B, C, truth of the
  segment 272.8 / 408.5 / 332.6: mean bias -0.7 %, +4.1 %, +8.2 %, scatter 10.0 %, 2.9 %, 6.9 %. The floor is the
  largest mean bias, 8.2 %. The program repeats these fifteen mocks before reading the data; the data are read only if
  every family's mean bias is within 10 % (a line set after seeing them, so it checks that the program reproduces them,
  not the estimator).
  **Words with D2**, per footing, n = (smallest ODF1 segment - Seg_J) / sigma_tot: > 3 EXCLUDES, < 2 ALLOWS, else
  CANNOT TELL. Systematics as the page's (a) to (i), with (e) and (f) replaced for this estimator: (e) s2 by an even
  sextic and ln nu by a quadratic; (f) s2 fitted up to 0.6 and 1.2 kpc. The frozen estimator's full Phi400 (form F1,
  D1's volume) is printed beside as information, with its own mock floor.
  Sabotages on this estimator (seed 11 of each family): S1 the s2 difference term dropped, S2 the volume not applied,
  S3 velocities x 1.2; each must move a family's result beyond 10 %.
  The lane's words are stated twice: **NOT SOUND as frozen** (the page's estimator fails its mocks), and the reading
  with D1 and D2.

- **D3 (after the data run; no number changed).** The clean D2 mock families were run inside the data run (they gate
  the data) and are in `mpd3.out`; the separate clean mock run was stopped to save time. The program's floor is 7.37 %
  (mean biases -0.84 %, +3.51 %, +7.37 %); the diagnostic run behind D2 gave 8.2 % because its density fit did not drop
  the invalid slices. The D1-only mock run is kept as `mpd3_mocks_D1_volume_only.out`. The screen log of the data run
  (which carried only a pandas warning) was not kept; `mpd3.out` is the program's own log of the same run.
