# BL2D1 result: NOT DECIDED (KNOWN ANSWER FAILED: T0, the first J <= 0 event, in the window after the J <= 1/2 event)

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. Cold dark energy is
a gravitating field component, never a particle. **This lane changes no gate word** (G8b and its limit L5 stay as
recorded). Criteria: FROZEN_CRITERIA.md (a46dddc20e, committed alone), departures D1-D3 in
DEPARTURES.md. Footing-independent: the harness has no a0, so the word is the same on both footings, and nothing is
pooled.

## The word, and why

- **Lane word: NOT DECIDED (KNOWN ANSWER FAILED).** On the sphere (eps = 0) the new 2-D code reproduces every jump
  statistic of BL3 and every T_half. It does not reproduce BL3's first J <= 0 time at N = 1600 and 3200. The frozen
  section 4 makes that a known-answer failure. The word was fixed in D3 (commit 5d02a9051a) before any deformed
  number existed.
- **Cause (D3 diagnostic, sphere only).** After the J <= 1/2 event, the angular deviation of J grows from round-off
  (about 1e-11) exponentially, in the compressing cells just outside the switch:
  - its pattern is grid scale, a period of about 4 alpha cells, largest next to the axes;
  - its rate is 236, 403 and 832 per unit time at N = 800, 1600 and 3200, so about proportional to 1 / d(alpha);
  - it reaches J <= 0 in one cell before the spherical solution does.

  A 1-D code cannot carry this growth, so BL3 could not see it. This lane does not settle whether it is an artefact
  of the scheme or a property of the continuum flow in that window. The scheme has no artificial viscosity, uses an
  averaged nodal gradient and has no hourglass control. The window is the one BL3 and AC20 call stiff-side shock
  formation, a weak-solution matter.
- **What the frozen lines read in the deformed geometries (INFORMATION ONLY, because the known answer failed).**
  - Both l1 and l2 read `WELL-POSED ON THE LADDER` on the frozen lines. Every control holds, the twin bites, and
    form_b0.8 and form_b0.4 pass C1, C2 and C3 at all 33 rays.
  - The jump statistics are measured at t_meas = 0.01, and T_half at 0.03-0.23. Both come before the growth window,
    and both reproduce BL3 on the sphere.
  - The crossing-zero line (sigma_0) in l1 and l2 is contaminated by the same grid-scale growth. Its pass carries no
    weight.

## Known answers on the sphere (eps = 0)

- **KA-a, reproduction of BL3** (`bl2d1_grade.out`, worst deviation / tolerance per row): m4 0.0028, m5 0.0013,
  m6 0.0033, n3 0.0005, v3smax 5e-7, form_b0.4 0.0001, form_b0.8 0.0026.
  - The tolerance is max(1e-3 relative, 1e-4 x yardstick).
  - It holds at every rung 800-12800 and every one of the 33 rays; the spread across rays is at round-off.
  - T_half equals BL3's bit for bit on every E row.
- **KA-a failures (T0 only):**

| row | N | BL2D1 T0 | BL3 T0 |
|---|---|---|---|
| m6 | 1600 | 0.2903 | 0.3087 |
| m6 | 3200 | 0.2632 | 0.3003 |
| form_b0.8 | 1600 | 0.1334 | 0.1394 |
| form_b0.8 | 3200 | 0.1037 | 0.1412 |
| form_b0.4 | 3200 | 0.0943 | 0.1049 |

  At N = 800 every T0 matches BL3's exactly.
- **KA-b, BL3's verdicts on this ladder: all hold.**
  - m5 holds a finite D3_inf of -12.68, which is 0.994 of the analytic -12.75, with r3 1.00. It passes C1 and C2,
    so it fails C3 as the count says.
  - m6 passes C1, C2 and C3: D3_inf 2.4e-4, r3 2.00.
  - n3 keeps its kink: D_inf -0.138, r 1.00.
  - m4 holds a finite D2_inf of -1.173, which is 0.993 of the analytic value.
  - The v3s max form collapses: sigma_half -0.505, sigma_0 -0.501, and D diverges.
  - form_b0.8 and form_b0.4 pass C1, C2 and C3.
  - The twin fails C3.

## Ladder table

The ladder is N 800 / 1600 / 3200 / 6400 / 12800, with N_theta 32 / 64 / 128 / 256 / 256. Events use N 800 / 1600 /
3200. Each entry is the worst of the 33 rays.

| geom | row | max abs D_inf | p | max abs D2_inf | r2 | max abs D3_inf | r3 | sigma_half | sigma_0 (flagged) |
|---|---|---|---|---|---|---|---|---|---|
| sph | form_b0.8 | 1.35e-6 | 1.04 | 7.10e-3 | 4.00 | 9.45e-3 | 2.00 | -0.036 | -0.265 |
| l1 | form_b0.8 | 1.37e-6 | 1.04 | 7.20e-3 | 4.00 | 1.04e-2 | 2.00 | -0.039 | -0.227 |
| l2 | form_b0.8 | 1.38e-6 | 1.04 | 7.33e-3 | 4.00 | 1.15e-2 | 2.00 | -0.036 | -0.168 |
| sph | form_b0.4 | 2.16e-5 | 1.50 | 0.1136 | 4.00 | 0.119 | 2.00 | -0.099 | -0.160 |
| l1 | form_b0.4 | 2.19e-5 | 1.50 | 0.1153 | 4.00 | 0.133 | 2.00 | -0.102 | -0.155 |
| l2 | form_b0.4 | 2.21e-5 | 1.50 | 0.1172 | 4.00 | 0.150 | 2.00 | -0.102 | -0.189 |
| sph | m6 | 3.4e-8 | 1.00 | 1.77e-4 | 3.96 | 2.4e-4 | 2.00 | -0.006 | -0.111 |
| l1 | m6 | 3.4e-8 | 1.00 | 1.79e-4 | 3.96 | 2.7e-4 | 2.00 | -0.005 | -0.083 |
| l2 | m6 | 3.4e-8 | 1.00 | 1.82e-4 | 3.96 | 2.9e-4 | 2.00 | -0.007 | -0.025 |
| sph / l1 / l2 | m5 (boundary) | 3.6-3.7e-6 | 1.05 | 3-4e-6 | 2.00 | **12.68 / 12.94 / 13.23 (finite)** | 1.00 | - | - |
| sph / l1 / l2 | m4 | <= 2.4e-8 | 1.00 | **1.173 / 1.191 / 1.211 (finite)** | 1.00 | - | - | - | - |
| sph / l1 / l2 | n3 | **0.138 / 0.140 / 0.141 (finite)** | 0.97 | - | - | - | - | - | - |
| sph / l1 / l2 | v3s max form | 9.7 / 9.9 / 10.2 (diverges) | -2.18 | - | - | - | - | **-0.505 / -0.502 / -0.505** | -0.50 |
| sph / l1 / l2 | twin_b0.8 | 5.0e-6 | 1.09 | 7.1-7.3e-3 | 2.46 | **12.69 / 12.95 / 13.24 (FAILS C3)** | 1.43 | - | - |

- **Lines.** Every yardstick comes from the same geometry and the same ray.
  - C1 jump line: 0.1 |D_n3|, about 0.014.
  - C2 line: 0.1 |D2_inf(m4)|, 0.117-0.121.
  - C3 line: 0.1 |D3_inf(m5)|, 1.27-1.32.
- **Margins.** The tightest is form_b0.4 on C2 in every geometry, at 97 % of the line. This is the known resolution
  limit, disclosed in the criteria before the run: D2 falls at second order (r2 4.00). For form_b0.8 the largest
  C2 use is 6 % of the line, and the largest C3 use is 1 %.
- **The count is seen across the deformed switch.** m5's D3 jump stays finite and within 0.6 % of the per-ray
  analytic -t 24 s_n^4. That includes the l2 rays where the normal slope is steepened by the tilt (ratio 0.994-0.995).
  m6 and both blend rows keep D3 going to zero at r3 = 2.00. So on the non-spherical switch the first velocity jump
  still sits at order m - 2, the same as on the sphere.
- **Deformation effect.** The deformation shifts the jump statistics by 1-26 % in the rows that converge to zero
  (largest for D3_inf of form_b0.4 under l2), and leaves every ladder order (p, r2, r3) unchanged.
- **Events.** T_half and sigma_half barely move with the deformation (|sigma_half| <= 0.10 for the blend). The T0
  values come earlier in l2 than on the sphere (form_b0.8 at 3200: 0.092 against 0.104), but they carry the same
  grid-scale growth as the sphere and are not graded.

## Twin

twin_b0.8 is the adopted blend plus Pi^4, which lowers its order near Pi = 0 to the boundary case m = 5. It FAILS C3
in all three geometries: D3_inf is -12.69, -12.95 and -13.24 against a line of 1.27-1.32. The statistic is not blind.

## Compute

- Machine use:
  - 108 graded jobs: 83.5 min of job wall time, plus about 5 min of interpreter start-up;
  - the discarded zero-force pass (D2): about 1 min;
  - the timing benchmark and the D3 diagnostic: about 4 min.

  Total: about 94 min, one process at a time, nice 17.
- Peak RSS was 0.84 GB, at E 3200 and D 6400 / 12800.
- Memory free stayed at 92-93 %. D1 replaced the swap line with a memory_pressure line, on the coordinator's
  instruction.

## What would decide it

The known answer has to hold for the J <= 0 event on the sphere first. Two routes are possible:

- **(a) Repair the scheme and re-freeze the KA.** Keep the 2-D scheme and add an angular hourglass control or a
  tensor artificial viscosity. Either is inactive on exactly spherical data, so it keeps BL3's reduction. This is a
  new frozen lane. In it, the sphere's T0 must match BL3's within 2 dt at N 1600 and 3200 before any deformed run.
- **(b) Settle the cause first.** Pin down whether the grid-scale growth is a scheme artefact or a continuum
  property, with a linear stability analysis of the semi-discrete scheme about the compressing spherical state.

Route (a) would cost the same as this lane, about 1.5 h. The jump-order question is the core of H2N3's L5 and of
AC21's count, and on this ladder it reads the same on the deformed switch as on the sphere. That reading is
information only, because the lane's known answer failed.

## Not covered

- Finite time only (t <= 0.5), local in time.
- One amplitude, eps = 0.1, and l = 1, 2 only. l = 1 is a displaced sphere to first order.
- Axisymmetry only; no azimuthal m != 0 modes.
- The PN stiffness-only charge-velocity system, with transverse data of one shape and a radial initial velocity.
- Shocks and soft-side folds are not treated. The post-J <= 1/2 window is exactly where this 2-D code shows
  grid-scale growth.
- The dimension count m > d + 2 itself stays AC21's analytic map.
- The ladder is short: D to 12800 (alpha to 256), E to 3200 (alpha to 128), against BL3's 51200. b = 0.2 was left
  out for resolution.

## Commits (in order)

a46dddc20e criteria (alone); 75b8945c9d code + D1; b884c8b42c D2 volume-sign fix + runner; 2dfb60217b known-answer
outputs (sphere); 5d02a9051a D3 diagnosis (word fixed before any deformed run); then the deformed outputs with this
file.
