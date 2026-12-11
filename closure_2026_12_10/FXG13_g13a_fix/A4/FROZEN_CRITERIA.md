# FXG13 A4 FROZEN CRITERIA: can a transient of action (A) hold U-shape's inward layout at z = 0?

Carl's decision (2026-12-11): keep pushing; the data decide and Lean certifies. This file is committed alone, before
any A4 script, Lean file or number. **Information only: adopts nothing and changes no gate word** (card 10 / 4 / 2 / 1).
kappa = 1/2, 5.41 and L* are FITTED. Footings (canonical a0 9.3603e-11, alt 1.1312e-10) are never pooled.

## The question

- FXG13 A3 (`../A3/`) needs U-shape's layout: the cold charge enclosed within 1.42 / 3.0 Mpc is +0.44 / +0.29 of the
  counted-once total C_tot above the record's (KiDS medians, canonical), with the switch at about 0.2 r_ta.
- FDP1 A2 (ab662959fe): U-shape is not a held static state.
- FDP1 A1 (6f9eac78fa): relative to free-falling matter the inward shift is forbidden for any W. The Eulerian path with
  the gas held is open.
- A4 integrates (A)'s 1-D cold dynamics with the gas held, through the record's spherical-infall accretion history, to
  z = 0. It then asks whether the enclosed charge reaches U-shape's, and for how long.

## The dynamics (FDP1 A1's hypotheses, spherical)

- **Cold charge N** is carried by Lagrangian shells; continuity is exact because each shell keeps its charge.
- **Shell acceleration:** a_c = g + S_x, where:
  - g = -G (M_b(r) + C(<r)) / r^2, the total that free-falling matter feels, phantom included;
  - S_x = -(K/m) rho_x (FDP1 A1 `rel_any_W`; K = 4 pi G, m = mu^2, uniform in space);
  - rho is the carrier from FDP1 A2's split of the instantaneous C(r): u = G(M_b + C)/(r^2 a0), y = u^2/(u+1),
    M_rho = r^2 a0 y / G - M_b, rho = M_rho' / (4 pi r^2). a0 enters only here.
- **Gas held:** the chain's z = 0 baryon profile M_b(r) is static for the whole run. This is generous to inward
  motion: the full gas well is there from the start.
- **No Lambda term.** Lambda pulls outward, so dropping it is also generous to inward motion.

## The accretion history (the record's: EdS point-seed secondary infall)

- This is FXG11's frozen beta history (EdS, point seed), whose collisionless splashback is the record's 0.364 r_ta
  (SHP20).
- Cold shell q (enclosed cold-charge fraction, 0 < q <= 1) turns around at rest:
  - radius r_q = r_ta q^(4/3);
  - time t_q = t0 q^(3/2) (so M_ta proportional to t^(2/3) and r_ta proportional to t^(8/9));
  - t0 = pi sqrt(r_ta^3 / (8 G (M_b,t + C_tot))), where r_ta, M_b,t and C_tot = M_c,rec(r_ta) are per cluster from
    ZN4's chain.
- The shell q = 1 is at turnaround at t0 = z = 0, so the budget is the record's by construction.
- The innermost q < 0.02 is held fixed in the record's layout, min(C_rec(r), 0.02 C_tot), which is generous.
- Shells: 1500, uniform in q on (0.02, 1].
- Global leapfrog: dt = 0.02 min over active shells of sqrt(r^3 / (G M_enc)); r floored at 0.01 r_ta (softening);
  reflection at the centre.
- The carrier and its gradient are computed on 80 log bins from 0.01 to 1.5 r_ta, smoothed over 5 bins.

## Runs

- **Clusters (ZN4's chain via OTA1's driver, read-only, f* 0.034):**
  - KiDS at the footing's h cell (h0672 canonical, h0686 alt): the five clusters at the M_b,t quantiles 0.1, 0.3,
    0.5, 0.7 and 0.9;
  - all 7 X-COP clusters, reported beside.
- **Stiffness:** mu = infinity (no push, pure free fall in the held well), 3, 1 and 0.3 per Mpc. mu is FITTED in the
  record; the grid is a bracket.
- **Targets per cluster:**
  - T(R) = C_S(R) / C_tot, U-shape's own (A3's definition);
  - Rec(R) = C_rec(R) / C_tot;
  - R = 1.42 and 3.0 Mpc;
  - the needed lift is T - Rec.
- **Reach:** the shells' C(<R, t0) / C_tot >= T(R) at both R. "How long": the time span within [t0/2, t0] where
  C(<R, t) / C_tot >= T(R) at both R.
- **Brackets, in no word:** a stalled history in which every shell has turned around by t0/2 (t_q = t0 q^(3/2) / 2),
  at mu = infinity. This shows what accretion history U-shape would need.

## Words (per footing)

- **TRANSIENT REACHES U-SHAPE** if, at some mu, at least 3 of the 5 KiDS clusters reach at t0, with every check
  valid.
  - Then (step 3) grade the reached layout: C(r)/C_tot as a function of r/r_ta, interpolated in M_b,t over the five
    clusters and applied to every cluster. Grade all 15 keys in all four cells, X-COP, and G11a on FXG11's harness
    (read-only), in A3's code.
- **FALLS SHORT** if no mu reaches. Report by how much: the best lift achieved (median of the five, over mu) against
  the needed T - Rec at 1.42 and 3.0 Mpc.
- **NOT DECIDED** if no valid run reaches but some run is numerically invalid: charge not conserved, a NaN, or a
  shell beyond 3 r_ta.

## Controls

- **K0:** the chain base is unchanged (X-COP mean 0.0129 to 1e-4).
- **K1:** one shell from rest on a point mass collapses at pi sqrt(r^3 / (8 G M)), to 1e-3.
- **K2:** total charge is conserved: the sum over shells plus the inner core equals C_tot to 1e-12.
- **K3 (gas-free, collisionless, mu = infinity):** all mass follows the history. The outermost shell that has passed
  pericentre at t0 lies at 0.364 r_ta +- 10 %, which checks the history against the record's splashback.
- **MUTATE (numbers):** the sign of S_x is flipped at mu = 1 per Mpc on the median cluster. The enclosed fraction at
  1.42 Mpc must change by more than 0.01 (the push bites).
- **MUTATE (Lean):** see below.
- **Memory:** peak RSS at most 6 GB.

## Lean (`FXG13A4.lean`, standard axioms only, zero sorry)

1. `inward_drive_iff`: with K > 0, m > 0 and S_x = -(K/m) rho_x, S_x < 0 if and only if rho_x > 0. S_x drives the
   cold inward, relative to gravity and with the gas held, exactly where the carrier rises outward (a pile-up).
2. `held_no_inward_drive`: in a held zone (rho_x = -(m/K) Phi_x, Phi_x >= 0), S_x >= 0. There is no inward drive.
3. `push_slows_infall`: with S_x >= 0, a_c >= g. The push never makes the cold fall faster than free fall.
4. `gain_iff_inflow`: dC/dt at R = -4 pi R^2 N v, with N > 0 and R > 0, is positive if and only if v < 0.
5. The words by `decide`, from the per-mille numbers measured.

**MUTATE twin `FXG13A4_MUTATE.lean`:** `inward_drive_iff` with the sign of the lock flipped (S_x = +(K/m) rho_x) and
the same conclusion. It must fail to build.

## Guess written before any number (not used in any word)

FALLS SHORT. In this history the shells accreted in the last half of t0 (q > 0.63) have not finished falling in.
Pure free fall should give C(<1.42) / C_tot of about 0.6, against the needed 1.0.
