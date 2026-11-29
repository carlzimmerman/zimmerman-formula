# PMX1 RESULT: does the law need the charge at rest? A phase-mixed held halo (2026-11-22/23)

Scratch lane, untracked (commit freeze until Gaia DR4); nothing committed or pushed; nothing downloaded; no existing
file edited (every script is new or a modified copy here). Criteria `FROZEN_CRITERIA.md`, sha256
8843c9b3875ae3ce710bb6503f6404846fc91651a844b10d05d7605d0f735a34, frozen 2026-11-23T02:33:42Z (UTC), after
INVENTORY.md and before any physics script or number. Six amendments (`AMENDMENTS.md`): A1 before any number; A2-A6
POST HOC (dust diagnostics, step floor, process and wall budget). Cold dark energy is a gravitating field component,
never a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled; every word below is the
same on both footings.

## 1. Words

| reading | canonical | alt |
|---|---|---|
| **Lane word (CA, the STP1 switch rule), as frozen** | **NOT EVALUABLE** (KA-D fails) | **NOT EVALUABLE** |
| Dwarf end (9.4), lane | NOT EVALUABLE | NOT EVALUABLE |
| ALREADY CLOSED? | no (INVENTORY.md B): CPF1 (b1) is a dust mean-frame clock; this is the held phase itself | no |
| **Held phase alone** (H arms: all held, started off the law, no dust stage), A = 0.03, 0.1, 0.3 coherent and 0.3 incoherent | **PHASE MIXING SUFFICES** | **PHASE MIXING SUFFICES** |
| Held phase alone, dwarf end (9.4) | PHASE MIXING SUFFICES | PHASE MIXING SUFFICES |
| Held phase, A = 1.0 incoherent | NOT EVALUABLE (not finished inside the wall rule, A6) | NOT EVALUABLE |
| Q1 tolerance, graded f_osc,max (max of F1, F2) | >= 3 (F2 never reaches the line) | >= 3 |
| Q1, F1 (sigma^2 = f v_c^2) all / deep / transition | 0.58-0.66 / 0.53-0.57 / 1.07-1.09 | 0.57-0.64 / 0.52-0.56 / 1.07-1.09 |
| Q3, STP1's switch (f_osc 0.09-0.31, ungraded, KA-C failed there) | BELOW f_osc,max (also below F1) | BELOW |
| Q3, this lane's CA / CP | not completed (A4, A5); NOT EVALUABLE under KA-D | same |
| SHK1 C1 (MAIN, supply S1), pressure-supported | STATIONARY OFF THE LAYOUT (also dwarf end) | STATIONARY OFF THE LAYOUT |
| MUTATE | MT1 same period BITES; MT2 f x 3 DOES NOT BITE (caveat); MT3 push off BITES; A6 and the Lean twin fail as they must | same |

Said plainly:
- **The law does not need the charge at rest, in the held dynamics tested here.** Held charge started off the law
  and left to move settles, coarse-grained, onto the law within 0.001-0.013 dex, stationary and with D_k 0.90-1.03.
  That holds at both masses, both footings and the dwarf end. But it is shown only for oscillation energies
  f_osc <= 0.011, ten to thirty times below what STP1's switch left (0.09-0.31).
- **Why the tolerance is wide.** At the law the push cancels the held charge's own gravity, and what is left,
  s^2/(1 - s) - y, is zero. So a held halo feels no net force, and a dispersion with a flat pressure costs nothing.
  Only the pressure's gradient moves the layout, and the balance with support reads s^2/(1 - s) = y - delta. In the
  deep regime that gives Delta log g -> (1/2) log10(1 - delta/y), and the 0.054 dex line is delta/y <= 0.22.
- **What is not shown.** The whole lane word rests on the dust stage, and it fails its known answer. Even with the
  centre fixed (energy conserved to 5e-4 to 2.2e-3), the first-passage stream reaches 1.48-1.83 x_ta against 0.5.
  Halving every step does not move it (1.66). Shells gain energy from each other on the way out, in this 1D set-up
  (radial orbits, started from a compact ball). So what the switch leaves in this model cannot be graded, and
  STP1's f_osc numbers are ungraded too.
- **The switch's energy is unpaid.** Nothing here pays it; MDF1 tests a payment.
- **SHK1's fluid misses for another reason.** It is stationary, and its thermal support (f_th 0.25-0.30) is below
  f_osc,max. Still it sits 0.10-0.27 dex above the law, because about half of its charge is never held and has no
  push. Dispersion is not what breaks it.

## 2. Q1: the tolerance (pmx1_derive.out, pmx1_tolerance.out; sympy residuals 0)

- A1: A(s) - g = s^2/(1 - s) - y. A2: stationary 1D Vlasov for radial shells gives dPi/dr = lambda (A(s_bar) - g)
  (integration by parts, and a Maxwellian check).
- A3: with support delta = -(1/lambda) dPi/dr, s_bar^2/(1 - s_bar) = y - delta. There is one root in [0, 1) iff
  delta <= y, and it falls as delta rises. **The support that held charge can carry is bounded by the baryonic pull y,
  not by g.**
- A4: deep limit Delta log10 g -> (1/2) log10(1 - delta/y); line delta/y <= 1 - 10^-0.108 = 0.2202. With sigma^2 = f v_c^2
  and n = -dln Pi/dln r, delta = n f g, so f <= 0.22 (g_bar/g)/n. In the deep law, lambda is flat and v_c^2 ~ v_f^2, so
  n ~ r_M/(2r) and f <= ~0.44: the small g_bar/g is offset by the small gradient.
- A5 (point mass): (a/r_eq)^2 = f X and T_osc/t_circ = sqrt(X/2). So f = 0.1 at X = 10 means swings of order r_eq.
- A6 MUTATE (push off): A - g = -(y + s) < 0, no held balance at all (FAIL, as it must).
- Lean `PMX1.lean` (exit 0): L1 the balance root rises with c = y - delta; L2 no balance for delta > y; L3 the net-force
  identity. Twin `PMX1_MUTATE.lean` (L1 reversed) fails (exit 1), as it must.

| cell (k = 2 ; k = 3) | F1 all / tr / deep | F2 | M_mix | T_osc at x_k, periods in t0 = 12.8 Gyr |
|---|---|---|---|---|
| canonical 9.4 | 0.58 / 1.09 / 0.53 ; 0.60 / 1.08 / 0.54 | >= 3 | 0.49 ; 0.63 | 11.3 Gyr, 1.14 ; 7.8 Gyr, 1.65 |
| canonical 10.45 | 0.62 / 1.09 / 0.55 ; 0.66 / 1.07 / 0.57 | >= 3 | 0.50 ; 0.64 | 11.2, 1.15 ; 7.7, 1.66 |
| alt 9.4 | 0.57 / 1.08 / 0.52 ; 0.59 / 1.09 / 0.53 | >= 3 | 0.49 ; 0.63 | 11.3, 1.13 ; 7.8, 1.64 |
| alt 10.45 | 0.61 / 1.07 / 0.54 ; 0.64 / 1.07 / 0.56 | >= 3 | 0.50 ; 0.64 | 11.2, 1.14 ; 7.7, 1.66 |

- f values are in measured units (STP1's f_osc = Sum dq v^2 / Sum dq g r inside x_k). F2 (isothermal) reaches the cap of
  3 because the law's lambda is flat beyond r_M, so an isothermal pressure has almost no gradient inside x_k.
- The A7 mixing clock says small-amplitude dephasing alone mixes only the charge inside 0.50-0.66 x_k within t0. The
  runs mix faster than that (section 3).
- The self-consistent re-solve did not converge in any cell (the damped fixed point is ill-posed: delta needs a second
  derivative of Q). Only the first-order numbers are graded; the runs' Jeans check (section 3) stands in for it.

## 3. Q2: held shell dynamics (pmx1_grade.out; 1000 shells, conservative, the push the exact derivative of E_W)

**Held phase alone (H arms).** All shells held on the exact discrete law equilibrium, moved to r_eq e^(A u) at rest
(u = 1 coherent, u uniform in [-1, 1] incoherent), run for the cell's t0 (12.8 Gyr).

| arm (A) | f_osc (W2) | layout L (dex) | D_k | drift S1 (dex) | coherence C | fluct. W2/W0 |
|---|---|---|---|---|---|---|
| Hcoh 0.03 | 0.0004-0.0006 | 0.001-0.004 | 0.97-1.03 | 0.002-0.005 | 0.19-0.27 | 0.44-0.49 |
| Hcoh 0.1 | 0.002-0.006 | 0.001-0.008 | 0.90-0.98 | 0.003-0.010 | 0.16-0.23 | 0.26-0.38 |
| Hcoh 0.3 | 0.003-0.010 | 0.002-0.013 | 0.96-1.01 | 0.004-0.014 | 0.15-0.22 | 0.21-0.41 |
| Hinc 0.3 | 0.0003-0.0006 | 0.001 | 0.96-1.02 | 0.002 | 0.29-0.44 | 0.39-0.51 |
| Hinc 1.0 | not finished (A6) | - | - | - | - | - |

(Ranges over both footings, log M_b 9.4 and 10.45, k = 2 and 3. Lines: L <= 0.054, D_k in [0.794, 1.26], S1 <= 0.02,
C <= 2.)

- **It phase-mixes.** C < 1 everywhere: the late fluctuation of the enclosed charge is smaller than independent shells
  would give, while the shells keep crossing. The absolute fluctuation is 0.004-0.011 dex, and it fell by 2-5 times
  from the first 2 Gyr. This is faster than the A7 clock predicts. Shell crossings exchange energy and spread phases.
- **It lands on the law.** The Jeans closure check (A3 with the measured W2 pressure) predicts the measured held s to
  0.000-0.010 dex. So the tolerance relation of Q1 holds in the dynamics.
- **Known answers.** KA-S: max |r/r0 - 1| = 4.6e-11 to 1.2e-10 to t0 (PASS); layout of the discrete law 0.0006-0.0009
  dex. KA-E: drift <= 3e-5 in every H run (MT3 <= 3.2e-3). Clip <= 5.7e-4 of held shell-steps (line 1e-2).
- **The open gap.** f_osc stays <= 0.011, and it does not grow as A^2 (A = 0.3 gives only 2x A = 0.1). Larger
  amplitudes push shells across the s -> 1 edge or through the centre (A4, A5). So the regime where STP1's switch
  sits (0.09-0.31) is covered only by the Q1 tolerance, not by a run.

**The switch arms (CA, CP).**
- KA-D fails as frozen (R1/x_ta 1.48-1.83, line 0.5; R2/R1 0.72-1.07 and R3/R1 0.76-0.96 against Bertschinger's
  0.682 / 0.535). The total energy is conserved to 5e-4 to 2.2e-3, so the softened centre removed STP1's drift, but
  not the far stream.
- The A2/A3 diagnostic (canonical 10.45): the far stream is shells Q 8-26 that passed the centre once at t/t0 0.11-0.65
  and are now unbound (specific energy +0.9 to +1.1). Halving every step leaves R1/x_ta at 1.66 and cuts the gain
  across the passage itself from +0.18 to +0.06. So most of the gain comes on the way out, from other shells. It is a
  property of this 1D cold set-up, not step error.
- CA runs did not finish inside the wall rule: a held shell that falls through the centre on a clipped push stalls
  the global step (A4, A5). CP was dropped (A4). Both are NOT EVALUABLE under KA-D in any case. Q3 is therefore read
  from STP1's ungraded control numbers: f_osc 0.09-0.31, which is below f_osc,max (>= 3 graded, 0.57-0.66 on F1).

## 4. SHK1 C1 comparison (pmx1_shk1_fluid.py; KA-SHK: final D_2 identical to SHK1's, relative difference 0)

| cell | L (dex, signed) | S1 / C | D_k (k2, k3) | f_osc kin + f_th |
|---|---|---|---|---|
| canonical 9.4 | +0.135 / +0.138 | 0.002 / 0.65-0.72 | 1.02, 1.11 | 0.0001 + 0.27-0.29 |
| canonical 10.45 | +0.261 / +0.266 | 0.002 / 0.66-1.00 | 1.53, 1.67 | 0.0001 + 0.25-0.26 |
| alt 9.4 | +0.102 / +0.108 | 0.002 / 0.61-0.64 | 0.93, 1.00 | 0.0001 + 0.28-0.30 |
| alt 10.45 | +0.231 / +0.234 | 0.002 / 0.81-0.88 | 1.40, 1.50 | 0.0001 + 0.26-0.28 |

- Stationary, off the layout, support below f_osc,max: **STATIONARY OFF THE LAYOUT** on both footings and at the dwarf
  end. The excess is positive (too much charge inside), the opposite sign to what dispersion does (A3: support lowers
  s). It comes from the half of SHK1's charge that is never held.

## 5. MUTATE

- MT1 same period (no dephasing): C 16-19 in every cell, fluctuation W2/W0 1.02-1.04 (no decay): DOES NOT PHASE-MIX.
  **BITES.**
- MT2 f x 3 (A = 0.1 sqrt 3): L ratio to Hcoh 0.1 is 0.67-1.73 (needs >= 1.5 in 3 of 4): **DOES NOT BITE.** The
  measured f_osc rose only 1.4-2.3x, and L sits near the discreteness floor (KA-S 0.0006-0.0009 dex). Caveat: in this
  regime the layout is not sensitive enough to resolve a threefold change of f_osc.
- MT3 push off: the charge falls through the centre as dust; L 0.20-0.32 dex, S1 0.02-0.09, f_osc ~1. **BITES.**
- A6 (analytic, push off): no held balance. Lean twin fails.

## 6. Limits and caveats

- kappa = 1/2 FITTED; not theory closed. Adopts nothing. Nothing committed. Cold dark energy is a gravitating field
  component, never a particle.
- The STP1-type switch is an explicit gate whose energy is unpaid; MDF1 (parallel lane, not touched) tests a payment.
- Newtonian order, spherical, radial orbits only, Plummer baryons b = 0.3 r_M (STP1's), 1000 shells. Real halos
  have angular momentum; the 1D dust stage's energy exchange may be a radial-orbit artefact, and it is what blocks
  the lane word.
- The H arms start the held phase at t = 0 with the whole age to mix; a switch that happens late leaves less time.
- The tolerance is first order on the law layout; its self-consistent version did not converge (reported).
- The data are not said to favour the framework over LCDM; nothing here touches data.
- Compute: CPU only, nice 19, Python processes < 50 MB each, at most 4 at a time; total wall 02:35-03:59 UTC (1 h 24 min). Lean maps Mathlib's .olean files (5.8 GB resident,
  file-backed). Process notes in AMENDMENTS A2, A4, A5: two launches were stopped (no output used), and one orphaned
  worker pool ran for about 5 minutes before it was killed. The Hinc 1.0 runs were stopped at the wall limit (A6).

## 7. Hand estimate (frozen section 7)

- HIT: deep tolerance tighter than the transition's (F1 0.52-0.57 against 1.07-1.09); H-inc stationary at 0.3; SHK1
  stationary off the layout; MT1 and MT3 bite; Lean compiles and the twin fails; words the same on both footings.
- MISS: f_osc,max is not 0.005-0.08 but 0.57-0.66 (F1) and >= 3 (F2); KA-D still fails with the softened centre;
  H-coh DOES phase-mix (predicted not to); MT2 does not bite; CA could not be graded or finished (predicted not to
  suffice); CP was not run.

Files: INVENTORY.md, FROZEN_CRITERIA.md, FROZEN_SHA256.txt, AMENDMENTS.md, pmx1_derive.py/.out/.json (+ _MUTATE),
pmx1_tolerance.py/.out/.json, PMX1.lean, PMX1_MUTATE.lean, compile.txt, compile_MUTATE.txt, pmx1_shells.py, runs/,
pmx1_dust_diag.py, diag/, pmx1_shk1_fluid.py, run_shk1.sh, shk1_runs/, pmx1_grade.py/.out/.json, run_commands.txt,
run_shells_*.txt.
