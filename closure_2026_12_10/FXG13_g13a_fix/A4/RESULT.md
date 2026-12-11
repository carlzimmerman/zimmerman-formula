# FXG13 A4: can a transient of action (A) hold U-shape's inward layout at z = 0?

**Verdict, both footings: NOT DECIDED by the frozen word rule.**
- Every finite-stiffness run on the frozen grid (mu = 3, 1, 0.3 per Mpc) is numerically invalid: the push expels the
  innermost shells.
- **No valid run comes near U-shape.** Every valid run falls short, most of them below even the record's layout.
- **The strongest case is pure free fall in the held gas well (no push).** The median lift of the five KiDS clusters
  is -0.072 / -0.026 of C_tot at 1.42 / 3.0 Mpc (canonical), against the needed +0.439 / +0.269. That is short by 0.51
  / 0.29. Alt: -0.064 / -0.029 against +0.433 / +0.263.
- **Time inside U-shape's layout:** 0 Gyr in every run, over [t0/2, t0].
- Nothing reached U-shape, so nothing was graded on the keys, X-COP or G11a (step 3 not triggered).

Information only: this adopts nothing and changes no gate word. The card stays at 10 / 4 / 2 / 1.
- kappa = 1/2, 5.41 and L* are FITTED. Footings are never pooled.
- Criteria: `FROZEN_CRITERIA.md`, committed alone first. Departures D1-D3 are in `DEPARTURES.md`.
- Carl's decision (2026-12-11): keep pushing; the data decide and Lean certifies.

## The model

- **Lagrangian cold shells** obey a_c = g + S_x, with S_x = -(K/m) rho_x (FDP1 A1). The carrier comes from FDP1 A2's
  split of the instantaneous C(r).
- **The gas is held** at the chain's z = 0 profile from the start, and there is no Lambda. Both choices favour inward
  motion.
- **The accretion history is the record's EdS point-seed secondary infall:** r_q = r_ta q^(4/3), t_q = t0 q^(3/2),
  and the total at r_ta is the record's.
- **Clusters:** five KiDS clusters at the M_b,t quantiles and seven X-COP clusters per footing, from ZN4's chain.

## What U-shape needs

U-shape needs **all** the cold inside 1.42 Mpc (T = 1.000) in four of the five KiDS clusters. The fifth (q 0.9) needs
0.54 canonical and 0.62 alt. The needed lift over the record's layout is +0.33 to +0.71 at 1.42 Mpc and +0.14 to +0.47
at 3.0 Mpc.

## Numbers: C(<1.42 Mpc), C(<3.0 Mpc) over C_tot at t0, canonical (`fxg13a4.json`)

| KiDS quantile | record | U-shape | free fall (mu inf) | mu 10 (valid) | stalled history (bracket) |
|---|---|---|---|---|---|
| 0.1 | 0.291 / 0.529 | 1 / 1 | 0.697 / 0.951 | 0.517 / 0.877 | 0.788 / 1.000 |
| 0.3 | 0.673 / 0.860 | 1 / 1 | 0.592 / 0.802 | 0.496 / 0.738 | 0.638 / 0.927 |
| 0.5 | 0.561 / 0.750 | 1 / 1 | 0.488 / 0.724 | 0.437 / 0.649 | 0.547 / 0.819 |
| 0.7 | 0.522 / 0.731 | 1 / 1 | 0.418 / 0.632 | 0.405 / 0.606 | 0.424 / 0.692 |
| 0.9 | 0.439 / 0.640 | 0.538 / 1 | 0.432 / 0.671 | 0.407 / 0.618 | 0.483 / 0.726 |

- **Alt agrees within about 0.02.**
- **X-COP:** free fall gives 0.26-0.32 / 0.42-0.50 against the record's 0.28-0.36 / 0.50-0.56, also below the
  record. X-COP's own U-shape lift at 1.42 Mpc is small or negative, so X-COP sits close to the record's layout and
  stays there.

## Why it falls short (kinematics, not a fitted number)

- **Late-accreted cold is still falling in.** In the record's history the shells accreted in the last half of t0 (q
  above about 0.62) have not reached pericentre by z = 0: K3's latest post-pericentre shell is q = 0.624. So about 40 %
  of the charge is between the splashback and r_ta. A layout that puts all of it inside 0.2 r_ta needs it to fall
  faster than free fall.
- **Free fall is the most inward a non-inward push allows.** `push_slows_infall`: if S_x >= 0, then a_c >= g.
- **An inward drive needs a carrier that rises outward.** `inward_drive_iff`: S_x < 0 exactly where rho_x > 0. Held
  zones never have one (`held_no_inward_drive`).
- **The stalled bracket does not reach either.** If every shell had turned around by t0/2 (an old, quiet cluster), it
  still reaches 0 of 5; the median lift is -0.01 / +0.07. Free fall in the held well spreads the cold over its orbits
  (splashback near 0.36 r_ta). It does not pile it up inside 0.2 r_ta.
- **The push, where it can be integrated, moves the cold outward.** mu = 10 lowers every KiDS cluster's C(<1.42) by
  0.01-0.18 relative to free fall.

## Why the finite-mu runs are invalid (and what they mean)

- **The push is a Gamma = 2 pressure on the carrier** (`push_is_gamma2_pressure`): rho a_S = -dP/dx with
  P = (K/2m) rho^2.
- **A collisionless shell code cannot carry a pressure through shell crossings.** At mu <= 3 per Mpc the innermost
  shells (q ≈ 0.04, turnaround at 0.012 r_ta) are kicked to 2,300-52,000 km/s at the centre and leave past 3 r_ta.
- **The frozen rule calls that NOT DECIDED.** A hydrodynamic (shock-capturing) scheme for the carrier would decide it.
- **Analytic reading, not certified here:** a Gamma = 2 (n = 1) self-gravitating carrier has a core radius of pi/mu:
  1.05 / 3.1 / 10.5 Mpc at mu = 3 / 1 / 0.3. The carrier part of the cold cannot be squeezed inside U-shape's switch
  (about 1.2 Mpc) at mu <= 3. Only the phantom part escapes the push.

## Lean (`FXG13A4.lean`; exit 0, standard axioms, zero sorry)

- `inward_drive_iff`: S_x < 0 if and only if rho_x > 0 (K, m > 0).
- `held_no_inward_drive`: in a held zone S_x = Phi_x >= 0.
- `push_slows_infall`: S_x >= 0 implies a_c >= g.
- `gain_iff_inflow`: the enclosed charge at fixed R grows if and only if v < 0.
- `push_is_gamma2_pressure`.
- Words by `decide`: `word_canonical` and `word_alt` are both 2 (NOT DECIDED). `short_*` gives the per-mille shortfall
  (-72 < 439, -26 < 269 canonical; -64 < 433, -29 < 263 alt).
- **MUTATE twin:** the lock sign is flipped and the build fails (exit 1).

## Controls

- **K0:** chain base unchanged (X-COP 0.012893).
- **K1:** point-mass collapse time to 6e-11.
- **K2:** charge conserved to 2e-16.
- **K3: FAILS as frozen** (0.624 r_ta). The bulk matches: 90th percentile 0.362 / 0.343 / 0.335 at 1500 / 3000 / 6000
  shells. See D3.
- **MUTATE (numbers):** flipping the push sign at mu = 1 moves C(<1.42) by -0.095 canonical and -0.096 alt, so it
  bites. The flipped runs also blow up.
- **Memory:** peak RSS 0.65 GB main, 0.63 GB MUTATE; wall time 303 s and 45 s.

## Reading

- **No transient of (A) in the record's history reaches U-shape at z = 0, among the runs that can be integrated.** The
  best, pure free fall in the held well, falls about 0.5 of C_tot short at 1.42 Mpc and ends below the record's own
  layout.
- **The only open door is a strong inward drive.** That needs a carrier piling up outward (rho_x > 0) over most of the
  infall. At mu <= 3 it needs a hydrodynamic scheme to test, and the n = 1 core radius pi/mu argues against it for the
  carrier.

## Files and how to rerun

- `fxg13a4.py`: `nice -n 15 python3 -I -B fxg13a4.py` (or with `MUTATE`); about 5 min, read-only chain.
- `fxg13a4_make_lean.py` writes `FXG13A4.lean` and `FXG13A4_MUTATE.lean`. Build with `lake env lean <path>` from
  `fable_independent_2026/lean_2026`.
- Outputs: `fxg13a4.json` / `.out`, `fxg13a4_MUTATE.*`, `run_*.txt`, `*_lean.out`.
