# FXG13 A5: A4's finite-mu runs, decided with a shock-capturing carrier fluid

**Verdict, both footings: FALLS SHORT.** Every run is valid: V1, V2, K0, K1, K2, K4 and K5 pass, and 144 of 144 grid
runs are valid.
- No (mu, phi) brings any of the five KiDS clusters to U-shape at z = 0.
- **Best case (mu = 3 per Mpc, phi = 1).** The median lift is short by 0.34 / 0.33 at 1.42 / 3.0 Mpc:

  | footing | lift at 1.42 / 3.0 Mpc | needed |
  |---|---|---|
  | canonical | +0.096 / -0.065 | +0.439 / +0.269 |
  | alt | +0.090 / -0.068 | +0.433 / +0.263 |

- **Time inside U-shape's layout: 0 Gyr for every KiDS cluster** in every run.
- Nothing reached U-shape, so the frozen grading (step 3) was not triggered.

Information only: this adopts nothing and changes no gate word. The card stays at 10 / 4 / 2 / 1.
- kappa = 1/2, 5.41 and L* are FITTED. Footings are never pooled.
- Criteria: `FROZEN_CRITERIA.md`, committed alone first. Departures D1 and D2 are in `DEPARTURES.md`.
- Carl's decision (2026-12-11): keep pushing; the data decide.

## The model

- **Carrier fluid.** Each accreted cold shell puts a fraction phi into a barotropic carrier fluid with Gamma = 2,
  P = (K/2m) rho_c^2 (the lock's push). It is solved by a 1-D spherical MUSCL-Hancock + HLL scheme on 384 log cells
  from 0.005 to 3 r_ta.
- **Collisionless rest.** The rest, 1 - phi, stays as A4's collisionless shells.
- **Unchanged from A4:** the gas is held, there is no Lambda, and the history (EdS point-seed infall), the core and the
  targets are A4's.
- **phi is a bracket (1 and 0.5).** With a phantom fixed by the law at each instant, a non-negative carrier is
  impossible at the record's total: the baryons alone give about 21 M_b,t inside r_ta, against the record's 4.4.

## Validation (before any record number)

- **V1, Gamma = 2 dam break** against the exact solution (h* = 0.72692, shock speed 0.94439): L1 = 0.0014 (line 0.02).
- **V2, static n = 1 polytrope** at mu = 1 per Mpc, after 3 sound-crossing times: L1 = 0.0012 (line 0.03); the
  half-mass radius held to 4e-6.

## Numbers: median over the five KiDS clusters at t0 (`fxg13a5.json`)

| footing | mu (per Mpc) | phi | C(<1.42), C(<3.0) / C_tot | lift | KiDS reach | fluid escaped past 3 r_ta |
|---|---|---|---|---|---|---|
| canonical | 3 | 1 | 0.612 / 0.685 | +0.096 / -0.065 | 0 of 5 | 0.024 |
| canonical | 3 | 0.5 | 0.581 / 0.716 | +0.021 / -0.034 | 0 | 0.007 |
| canonical | 1 | 1 | 0.267 / 0.572 | -0.255 / -0.160 | 0 | 0.080 |
| canonical | 1 | 0.5 | 0.515 / 0.680 | -0.046 / -0.070 | 0 | 0.027 |
| canonical | 0.3 | 1 | 0.039 / 0.134 | -0.485 / -0.615 | 0 | 0.211 |
| canonical | 0.3 | 0.5 | 0.298 / 0.510 | -0.263 / -0.240 | 0 | 0.079 |

Alt agrees within 0.01 in every cell. The best alt case is mu = 3, phi = 1 at +0.090 / -0.068.

U-shape needs 1.000 / 1.000 in four of the five KiDS clusters, and 0.538 (canonical) / 0.618 (alt) at 1.42 Mpc in the
fifth.

## Reading

- **The pressure caps the carrier at about pi/mu.** At mu = 3 the core (about 1.05 Mpc) sits inside 1.42 Mpc, so the
  carrier settles there: about 0.61 of C_tot, a positive lift at 1.42 Mpc.
  - The cold beyond, out to 3 Mpc, is short of the record. Late shells are still infalling, as in A4, and the shocked
    fluid stops at about pi/mu rather than orbiting through.
- **At mu = 1 and 0.3 the core (3.1 and 10.5 Mpc) is larger than the band.** The carrier is held out, and 8-21 % of it
  is blown past 3 r_ta. This is the analytic reading A4 stated, now integrated.
- **The dissipative fluid goes further in than collisionless free fall, but only where pressure is weak.** MUTATE
  (pressure off at mu = 1, phi = 1) gives 0.66 at 1.42 Mpc against 0.30 with pressure, and A4's free fall gave 0.49.
  Even the pressureless fluid does not fill 3 Mpc: the accretion history leaves the latest shells outside.
- **X-COP (beside, in no word).** U-shape's X-COP lift at 1.42 Mpc is small or negative, so its targets are close to
  the record.
  - At mu = 3, phi = 1 two canonical clusters (X-COP 2 and 3) reach, for 2.4 and 4.1 Gyr; at mu = 1 they reach for 0.3
    and 2.2 Gyr. At mu = 3, phi = 0.5 one reaches, for 0.5 Gyr.
  - Alt: one cluster (X-COP 3) at mu = 3, phi = 1, for 1.5 Gyr.

## Lean (`FXG13A5.lean`; exit 0, standard axioms, zero sorry)

- `helmholtz_core`: sin(mu r) has s'' = -mu^2 s (HasDerivAt), so r rho = A sin(mu r) is the n = 1 hydrostatic carrier.
- `core_radius`: sin(mu (pi/mu)) = 0, and sin is positive on (0, pi/mu). The core ends at pi/mu.
- `pressure_inward_iff`: with rho > 0, the pressure acceleration is inward if and only if P rises outward.
- `sound_speed_gamma2`: dP/drho = (K/m) rho.
- Words by `decide`: `word_canonical` and `word_alt` are both 1 (FALLS SHORT). `short_*`: 96 < 439, -65 < 269
  canonical; 90 < 433, -68 < 263 alt.
- **MUTATE twin:** s'' = +mu^2 s fails to build (exit 1).

## Controls

- **K0:** chain base unchanged.
- **K1:** point-mass collapse to 6e-11.
- **K2:** charge to 3e-15 over every run, escaped fluid counted outside.
- **K4:** phi = 0 reproduces A4's free fall exactly (difference 0.0).
- **K5:** lift at 1.42 Mpc -0.2606 (192 cells) against -0.2614 (384 cells).
- **MUTATE (numbers):** pressure off moves C(<1.42) by +0.360 canonical and +0.359 alt, so it bites.
- **Memory:** peak RSS at most 0.70 GB per job (6 jobs in parallel).

## What this closes

- A4's NOT DECIDED is now **FALLS SHORT**.
- Within the record's accretion history, with the gas held, no transient of (A) reaches U-shape at z = 0. That holds
  for a collisionless cold (A4), for a Gamma = 2 carrier fluid at mu = 3, 1, 0.3, and for any mix of the two tried
  (phi = 1, 0.5).
- The lift at 3 Mpc is negative in every KiDS run. U-shape's flat zone (all charge inside about 0.2 r_ta) is out of
  reach while the cluster is still accreting.

## Files and how to rerun

- `fxg13a5.py`, in modes V, RUN <foot> <phi>, CTRL, MUTATE and WORDS. Parts go to `parts/`; the full set takes about
  15 min on 6 processes.
- `fxg13a5_make_lean.py` writes `FXG13A5.lean` and `FXG13A5_MUTATE.lean`. Build with `lake env lean <path>` from
  `fable_independent_2026/lean_2026`.
- Outputs: `fxg13a5.json` / `.out`, `fxg13a5_MUTATE.*`, `run_*.txt`, `parts/*`, `*_lean.out`.
