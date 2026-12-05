# SHK1 result: 1-D NOT CONVERGED in all six (row, closure) cells (no breakdown); 2-D NOT DECIDED (TWIN BLIND), with every graded configuration reading BOUNDED AND CONVERGED

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. Cold dark energy is
a gravitating field component, never a particle. **This lane changes no gate word and adopts nothing**: G8b and its
limit L5 stay as the owner recorded them. **Footing-independent**: the harness has no a0, so every reading below is
the same on both footings.

- Criteria: FROZEN_CRITERIA.md (3e06b62bc3), committed alone.
- Departures, each committed alone before use:
  - compute notes C1-C4 (disk floor and work cap set by the coordinator; two information runs dropped for compute);
  - D1: m6 2-D grids one level coarser, lines unchanged;
  - D2, D3, D4: information runs only.
- Lane id: an unrelated "SHK1" of 2026-11-22 exists (`PMX1_phase_mixed_held_halo/`). This lane is named by its folder.

## The words

| | closure A (charge + momentum) | closure B (charge + Bernoulli) |
|---|---|---|
| 1-D form b0.8 | NOT CONVERGED (t1 Delta_v; t2 Delta_v, Pi ratio) | NOT CONVERGED (t1 Delta_v; t2 Pi ratio) |
| 1-D form b0.4 | NOT CONVERGED (T_half_w; t1 Delta_v, Pi ratio; t2 Delta_v, Pi ratio) | NOT CONVERGED (T_half_w; t1 Delta_v, Pi ratio; t2 Pi ratio) |
| 1-D m6 | NOT CONVERGED (t1 Delta_v, Pi ratio) | NOT CONVERGED (t1 Delta_v, Pi ratio) |
| 2-D, each row, l1 and l2 at eps 0.1 | BOUNDED AND CONVERGED (all 6) | BOUNDED AND CONVERGED (all 6) |
| 2-D lane word | NOT DECIDED (TWIN BLIND) | NOT DECIDED (TWIN BLIND) |

No cell reads BREAKS DOWN. In every run of both ladders, in both dimensions and under both closures:
- no non-finite value, and Pi >= -2e-22 (round-off);
- the charged speed is at most 0.80, against a runaway line of 5 s0 (6.5-13.9);
- exactly one vacuum/charged transition on every ray (the switch front stays single-valued, no vacuum opens). The one
  exception is the coarsest angular rung of b0.4 A l2 (dr 1e-3, N_theta 32), where a ray at some output shows 3
  transitions. The flag line reads only the two finest rungs, and the extra transitions are absent at N_theta 64 and
  128;
- no concentration: C(t_end) is bounded and settles.

**What fails the frozen lines (read from the ladders):**

1. **The leading shock's strength at BL3's T_half time (t1).**
   - At t1 the shock is young: m6 0.003 after t_b; form rows about 0.005 after the second (C-) breaking that BL2D3
     put at the T_half label.
   - The 12-cell Delta_v still carries the steep smooth flank. It falls at order 0.4-0.5 (m6 0.257, 0.219, 0.192,
     then 0.173 on the information rung) and has not settled.
   - The shock position does converge, to 1e-5.
2. **The Pi ratio across a shock next to the vacuum edge (t2).**
   - At t_end the form rows' leading shock is 0.003-0.008 outside the front, where Pi_0 -> 0.
   - The ahead state is near-vacuum, so the ratio is not a well-posed quantity: b0.4 A reads 5e5, 3e5, 7e5.
   - This is the detector's definition meeting the switch. The scheme itself shows nothing singular there.
3. **b0.4's T_half_w.**
   - The grids read 0.05794, 0.05650, 0.05569; d23 = 1.4 % against a 1 % line.
   - It is converging at about first order (Richardson 0.0547).
4. **b0.8 A's Delta_v at t_end** rises by 1 % per rung (0.702, 0.710, 0.717; information rung 0.720) without
   meeting the shrink rule.

What converges, on the same ladders:
- every shock position (d23 at most 2e-4);
- C(t_end);
- the m6 shock strength and Pi ratio at t_end;
- the L1 Cauchy differences of Pi and v, at order 0.5-1.3.

## Known answers (`ka.out`; all hold)

- **KA1, isentropic gamma = 1.4 Sod.**
  - A against the closed form, B against B's own Lax solution. Both are first order, with L1 3.1e-4 / 3.3e-4 at
    N 3200.
  - The convex-hull solver reproduces the closed-form middle state to 3e-11.
  - The closures' middle states differ: Pi* 0.3792 (A) against 0.4040 (B).
- **KA2, blend b0.8, exact Riemann solutions by the convex hull (Liu) for A.**
  - R1 (Pi 0.78 | 0.36) has a composite 1-wave (94 % shock, 6 % attached rarefaction), with the star state
    Pi/b = 0.545 inside the band.
  - R2 (colliding, v +-0.3) has composite waves in both families.
  - Closure A converges to them at first order (L1 1.3e-4 / 5.1e-4 at N 3200).
  - Closure B on R1 converges to a different solution. Against A's exact solution it stays at 0.33 % in Pi and
    1.2 % in v at every N.
  - No exact B solution was constructed where a B wave crosses the band: the B Hugoniot is not a chord of one
    function, so the hull construction does not apply, and Liu's E-condition for B was not worked out. The other
    B problems are genuinely nonlinear: R3 (m6) and R4 (blend, q >= 1) both pass for A and B.
- **KA3, before breaking.**
  - (a) An own implementation of BL3's Lagrangian scheme reproduces BL3's D and T_half at N 800 and 1600 bit for
    bit.
  - (b) At 0.9 t_b the FV solution equals that classical solution in L1 to 3-5e-7 (Pi) and 0.7-4.7e-6 (v), at
    second order, in all rows and both closures.
  - (c) m6: the compressive gradient's ratio finest / previous is 1.00 at 0.9 t_b and 1.80 (A) / 2.06 (B) at
    1.25 t_b. This brackets BL2D3's t_b = 0.225545.
  - Form rows (information): the ratio stays 1.00 even at 1.25 t_b. Their first (C+) crossing, inside the band
    where the blend is not genuinely nonlinear, makes no resolvable gradient that early.
- **KA4, homologous expansion.**
  - It never shocks, including the blend run through the band down to Pi/b 0.16.
  - Error 4e-7 (A) and 6e-8 (B) at dr 1e-3, and second order.
  - The 2-D run: no compression, v_theta exactly 0.
- **KA5, conservation.**
  - Planar periodic, with shocks formed: charge 2e-16; A momentum 1.4e-16; B int v 5e-17.
  - Spherical, with boundary fluxes: charge 0-2e-16; A momentum balance 7e-15.
- **2-D sphere = 1-D:** bit for bit (difference 0.0, v_theta 0.0) in all three rows under both closures.

## 1-D graded numbers (finest rung dr 1.25e-4; full ladders in `grade.out`)

| row | closure | T_half_w (label) | leading shock at t_end: r_s, Delta_v, Pi ratio | front at t_end | C(t_end) | max charged speed |
|---|---|---|---|---|---|---|
| b0.8 | A | 0.0815 (1.065) | 1.0291, 0.717, 21 | 1.0210 | 4.89 | 0.567 |
| b0.8 | B | 0.0810 (1.066) | 1.0363, 0.540, 10.9 | 1.0210 | 6.10 | 0.391 |
| b0.4 | A | 0.0557 (1.032) | 1.0158, 0.560, (edge) | 1.0153 | 2.50 | 0.410 |
| b0.4 | B | 0.0553 (1.033) | 1.0208, 0.384, 25.6 | 1.0153 | 3.08 | 0.234 |
| m6 | A | 0.2357 (1.137) | 1.0867, 0.920, 7.75 | 1.0465 | 6.53 | 0.770 |
| m6 | B | 0.2351 (1.138) | 1.0966, 0.749, 7.14 | 1.0465 | 6.23 | 0.600 |

**BL3's events as weak-solution events.**
- The J <= 1/2 event exists in the weak solution under both closures. It comes later than BL3's undissipated scheme
  placed it:
  - b0.8: 0.0815 against BL3 0.0677;
  - b0.4: 0.0557 against 0.0449;
  - m6: 0.2357 against 0.2282.
- **No J <= 0 event exists** in either closure by 1.1 x BL3's T0. The compression stays at most 6.5 (J >= 0.15) and
  converges.
- BL3's T0 (0.14 / 0.10 / 0.30) is therefore a property of its node-crossing scheme, not of a weak solution. That is
  what BL2D3 inferred; here it is computed.

## 2-D graded numbers (finest radial rung; both ladders in `grade.out`)

| row | closure / geometry | G_ns | G_F | S_l / eps | mean shock radius | K over N_theta 32 / 64 / 128 |
|---|---|---|---|---|---|---|
| b0.8 | A l1 / l2 | 1.321 / 1.299 | 1.000 / 0.996 | 0.998 / 0.994 | 1.029 / 1.054 | falls 2.2x per doubling |
| b0.8 | B l1 / l2 | 1.338 / 1.318 | 1.000 / 1.006 | 0.999 / 0.996 | 1.036 / 1.061 | same |
| b0.4 | A l1 / l2 | 1.037 / 1.047 | 0.997 / 0.949 | 1.003 / 1.008 | 1.015 / 1.040 | same |
| b0.4 | B l1 / l2 | 1.043 / 1.055 | 1.000 / 1.006 | 1.000 / 1.002 | 1.021 / 1.046 | same |
| m6 (D1 grids) | A l1 / l2 | 0.808 / 0.769 | 1.000 / 1.006 | 0.998 / 0.973 | 1.086 / 1.110 | same |
| m6 (D1 grids) | B l1 / l2 | 0.836 / 0.803 | 1.000 / 1.006 | 0.998 / 0.984 | 1.096 / 1.121 | same |

Reading the table:
- The non-spherical part of Pi ends at 0.77-1.34 times its start.
- The switch's own deformation keeps its size: G_F = 0.95-1.01 eps.
- The shock surface inherits the deformation one for one: S_l = 0.97-1.01 eps.
- The response is linear in eps: eps 0.05 gives G_ns within 1-4 % of eps 0.1.
- Each quantity converges under radial and angular refinement taken separately. G_ns moves by at most 0.008 per
  rung on either ladder.
- No grid mode: K falls by about 2.2x per angular doubling in every graded configuration.
- The l2 symmetry guard holds (P_1 of the front at most 5e-16 eps).
- The 2-D mean shock radius equals the 1-D shock radius (b0.8 A 1.029 against 1.0291).

**Why the lane word is still NOT DECIDED.** As frozen, neither twin bites:
- T-EOS (h - 0.5 Pi) is elliptic only in the thin layer q < 0.28 next to the vacuum edge. It reads BOUNDED, NOT
  CONVERGED (angular G_ns).
- T-GRID (central theta flux plus a 1e-6 checkerboard) carries no GRID MODE flag. The undissipated angular flux gives
  the same G_ns as HLL within 1 % (1.313 against 1.299 at dr 5e-4) and K falls 2.2x per doubling. The data never build grid-scale angular
  content in this window, so removing angular dissipation changes nothing.
- The control C-SEED reads BOUNDED AND CONVERGED.

**Information twins (D3; not graded; reduced ladders per C2 and C4):**
- T-EOS2 (h - 2 Pi, elliptic in the bulk) fragments:
  - vacuum/charged transitions 45 -> 95 from dr 2e-3 to 1e-3;
  - charged speed 4.0 -> 14.2.

  These are the breakdown flags rising with resolution. Yet G_ns only goes 7.9 -> 8.6 and K 0.44 -> 0.52. An L1
  norm of Pi cannot exceed about twice the charge, so G_ns saturates when the gas fragments.
- T-GRID2 (anti-diffusive theta flux):
  - charged speed 25 -> 147 on the radial ladder (32 at N_theta 32);
  - Pi < 0 (-3e-4);
  - the l = 1 guard broken (P_1 1.2e-5 eps at N_theta 64, 0.15 eps at N_theta 32).

  G_ns stays at 1.33-1.34.
- **So the breakdown flags and the symmetry guard detect both planted instabilities. The frozen growth measure G_ns
  and the K index do not.** This bears on the 2-D readings: they rest on G_ns, G_F and S_l converging and on the
  flags staying clear. The flags stayed clear in all 12 graded configurations (charged speed at most 0.80, one
  transition, Pi >= 0, guard at round-off).

## The two closures (section 6 comparison, finest 1-D rung)

**Before and at BL3's T_half time they cannot be told apart:**
- T_half_w differs by 0.3-0.7 %;
- the t1 shock positions by at most 1e-4;
- the t1 strengths by 0.5-1.2 %.

This is expected: closure differences are third order in shock strength.

**By t_end they are MATERIALLY DIFFERENT:**
- Leading-shock strength: A exceeds B by 19 % (m6), 25 % (b0.8) and 32 % (b0.4).
- Shock position: B's shock sits 0.005-0.010 further out.
- Edge compression C(t_end): B is 25 % higher in b0.8 (6.10 against 4.89) and 24 % in b0.4. In m6 they are not
  distinguished (6.23 against 6.53).
- In 2-D: G_ns is 1-4 % higher under B, and G_F and S_l are equal to 1 %.

**Past t_end (D4, information; dr 2.5e-4 and 1.25e-4 agree to 0.002 in front radius):** the closures give different
switch dynamics.
- Under A, the leading shock reaches the vacuum edge and breaks out:
  - b0.8 at t of about 0.165, b0.4 at about 0.11, m6 at about 0.38;
  - the front then reverses and runs into the soft side. b0.8: 1.021 -> 0.911 by t 0.305. m6: 1.05 -> 0.68 by
    0.645, with the charged speed rising steadily to 1.54 (0.55 s0, converged between rungs: 1.542 against 1.545).
- Under B, the shock attaches to the edge and rides it (shock within 0.0006 of the front):
  - the front recedes more slowly (b0.8 0.965 at 0.305; m6 0.85 at 0.645);
  - charged speed 0.58 / 0.86;
  - a bounded pile-up at the edge: m6 C about 15 at both rungs, no concentration.
- **In neither closure is there a blow-up, a vacuum opening or a loss of hyperbolicity to 2 t_end.** c^2 >= 0 holds
  by construction (f'' >= 0, BL2D3), and Pi stays non-negative.

## What the action's conservation laws point to (information; D2 b; dr 2.5e-4, leading shock only)

The action has three Noether currents: charge, momentum and energy. A barotropic shock keeps two.

| row | A: energy removed at the shock (/ initial kinetic energy) | A: phase jump [theta] at t_end | B: energy removed | B: momentum made (per sr; / int abs(Pi v)) |
|---|---|---|---|---|
| b0.8 | 4.1 % | +9.2e-3 | 7.1 % | 2.3e-3 (0.7 %) |
| b0.4 | 0.41 % | +4.1e-3 | 0.76 % | 5.1e-4 (0.17 %) |
| m6 | 27.7 % | +1.7e-2 | 53.6 % | 1.24e-2 (1.9 %) |

The control columns are each closure's own conserved quantity, read by the same estimator, and they stay small:
- B's phase jump: 5e-5 to 6e-4 (28-190 times below A's);
- A's momentum: 1.4e-4 to 8.7e-4 (7-16 times below B's).

The shock-only numbers agree with the global bookkeeping:
- m6 A loses 4.1e-3 per sr of energy globally against 4.5e-3 at the shock;
- m6 B makes +1.74 % momentum globally against 1.9 % at the shock.

**Closure A** keeps two of the action's Noether currents (charge, momentum). The third, energy, is removed at the
shock, which is the admissible sign (energy is the convex entropy). The price is that the khronon phase becomes
discontinuous at the shock:
- the clock acquires a jump [theta] growing to 0.017 (m6), about 3 % of the phase variation v r over the shocked
  region;
- in 2-D, curved A-shocks then also carry vorticity (not measured here).

**Closure B** keeps charge and a single-valued, continuous phase (the field's own equation in Hamilton-Jacobi form).
It is not a Noether current of the action's symmetries. It loses both other currents:
- it makes momentum (0.17-1.9 % of int |Pi v|);
- it removes about twice the energy A does.

**Reading.** The action's own conservation laws point to A: it keeps two of its three currents and loses the third
with the entropy sign. A single-valued clock points to B. No pair keeps everything. The difference is small at and
before BL3's events and reaches 19-32 % in shock strength, and a qualitatively different switch motion, by
1.1-2 x BL3's T0. The record has to choose if it wants post-breaking numbers. This lane chooses nothing.

## PROPOSED wording for limit L5 (information; not applied; at most 6 lines)

> L5. Spherical and axisymmetric nonlinear test, PN stiffness-only harness (SHK1). BL3's data break before J <= 1/2
> (BL2D3); conservative shock-capturing under either unchosen jump pair (charge + momentum, or charge + Bernoulli)
> stays bounded and single-valued through the switch to 1.1-2 x BL3's T0: no J <= 0 event, no vacuum runaway, one
> front. l = 1, 2 deformations (eps 0.1) keep their size (front 0.95-1.01 eps, shock 0.97-1.01 eps) on radial and
> angular grids, but the 2-D word is NOT DECIDED (frozen twins blind). Late shock strengths differ by 19-32 % between
> the closures; the 1-D ladders do not meet their convergence lines.

## Controls and twins, in one place

- Known answers: all hold (above).
- 1-D: KA3c is the breaking-time control (bites on m6). The breakdown flags never fire in graded runs.
- 2-D:
  - the frozen twins T-EOS and T-GRID are BLIND;
  - the control C-SEED is clean;
  - the information twins T-EOS2 and T-GRID2 are caught by the flags and the l = 1 guard, not by G_ns or K;
  - the l2 symmetry guard holds in every graded run.

## Departures and checks against the framework

- **D1** coarsens only the m6 2-D grids. The m6 2-D words rest on dr 4e-3 ... 1e-3 and N_theta 32 ... 128 at
  dr 2e-3.
- **D2-D4** are information only.
- **C1-C4** are compute notes. Information runs dropped for compute:
  - T-EOS2 at (5e-4, 64) and (1e-3, 128);
  - T-GRID2 at (5e-4, 64);
  - T-GRID2 at (1e-3, 128): still running at the 18:35 UTC deadline set in C4 (33 min), so it was stopped and is
    missing.
- **Smoke test.** One run of run1d.py at dr 4e-3 (off the ladder, output discarded) was made after the code was
  written and before the known-answer commit, to test the pipeline.
- **Verified against the framework as hard as for it:**
  - The 2-D "BOUNDED AND CONVERGED" readings are given a weight limited by the blind twins.
  - The information twins show that G_ns saturates under fragmentation, so the 2-D readings lean on the flags as
    much as on G_ns.
  - The 1-D NOT CONVERGED words stand as frozen, even though the failing quantities are a nascent-shock strength
    and an ill-defined ratio at the vacuum edge.

## Not covered

- PN stiffness-only harness, one data shape, finite time (to 1.1 x BL3's T0 graded, 2 x information).
- Axisymmetry only; no m != 0 modes. l = 1, 2 at eps 0.1 and 0.05.
- One admissibility rule per closure: HLL's vanishing viscosity on each closure's conserved pair. Dispersive or
  kinetic-relation completions (non-classical shocks in the blend's non-convex band) are not computed.
- No exact B Riemann solution across the band.
- The khronon's vorticity under A in 2-D is not measured.
- The AC2q rows and b0.2 are not run.

## Compute

- About 4.7 h of process time, at most two processes, nice 17, wall 15:20-18:40 UTC:
  - known answers: about 40 min;
  - graded 1-D: 11 min;
  - graded 2-D: 113 min;
  - frozen twins: 47 min;
  - information twins: about 50 min;
  - fifth rung: 26 min;
  - info1d: 6 min;
  - long 1-D runs: 15 min.
- Memory free stayed at or above 20 % at every job start.
- Free disk 155-169 GB. It went under the 157 GB floor once (another lane's swap). The information runs paused,
  the coordinator was told and set the floor to 152 GB.
- The lane's folder is under 4 MB. work/ (t_end profiles read by grade.py) is 3.2 MB and is not committed.
