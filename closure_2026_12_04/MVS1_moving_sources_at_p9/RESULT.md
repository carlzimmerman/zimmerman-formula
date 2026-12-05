# MVS1 RESULT: which passing rows rest on a static solution, and does the answer change for a moving source at P9

2026-12-04. Criteria `FROZEN_CRITERIA.md` (2dfb60217b), committed alone first. Inventory `INVENTORY.md`. Departures
D1-D4 (`DEPARTURES.md`; D3 applied the frozen rule order to the F-own cells after the words of the second run were
seen; no row word moved). Script `mvs1.py` -> `mvs1.out` / `mvs1.json`; twins `mvs1_T1.*`, `mvs1_T2.*`; earlier runs
kept as `mvs1_RUN1.*`, `mvs1_RUN2.*`. Information only: this lane changes no gate word and adopts nothing; what follows
from a `CHANGED BY MOTION` is the owner's decision. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9
stay ADOPTED. Cold dark energy is a gravitating field component, never a particle.

> **CHANGED BY MOTION, number only (the row's word would not change):**
> - **G1** (both footings). The Sun's quadrupole, static 3.6e-8 / 3.0e-8 of Park's line (C6), becomes, for the Sun
>   moving through the Milky Way's clock with mu_K in the operator, the wake's Q_eff 8.5e-33 / 9.8e-33 s^-2 (46 / 62
>   times the static value) plus a nonlinear core bounded at <= 5.1e-3 / 5.9e-3 of the line. Still far under the line:
>   PASSES would not change. The core bound sits within a factor 1.2-2 of this lane's 1e-2 line (8.0e-3 at 220 km/s alt).
> - **G6** (both footings). An outer globular moving through the Milky Way's clock at 50-300 km/s is hypersonic
>   (Mach >= 81.7 at mu_K = 0; dust branch at P9) and its law boost is not carried: the sigma excess over Newton goes from
>   +0.32 (Pal 4) / +0.61 (Pal 14) at L* 24 pc (static, D10) to <= 4.4e-4. The row still PASSES (Newton fits, D10 "No
>   finite L★ beats Newton"), but **on this reading its L* floor (21.68 / 22.85 pc), which G1, G2 and G3 import, no
>   longer follows from it.**
>
> **STATIC ONLY, MOTION NOT TESTED:**
> - **G3** and **G9** (both footings). With mu_K in the operator, the core that collects around the Sun as it moves
>   through the Milky Way's clock is not bounded under the lines: MS3's own Bernoulli cap is 2.9e8 times larger at P9,
>   so the core is limited only by supply, up to 8.0e21 / 9.2e21 kg in 4.57 Gyr. Counted as the record's grader counts
>   it (monopole), that is 7.3e3 / 8.4e3 times Mars's line (43 / 49 times for the l >= 2 part alone); as an
>   alpha2-equivalent at 1 AU it is 380 / 440 times the line. With the Sun at rest, Jupiter's own core at P9 reaches 3.2
>   times Mars's line (monopole). The record's moving-Sun solution (MS3) is at mu_K = 0 only.
> - **G2** (both footings). With the binary's centre of mass at rest in its own clock, each star moves through its
>   partner's static configuration at validity ratio 2.0 (transonic at mu_K = 0, hypersonic at P9): beyond linear
>   order. The row's FAILS could move only if gamma_v - 1 rose by about 2e4, to the band.
>
> **STATIC ONLY, UNCHANGED BY MOTION:** **G12** (both footings).

## Words, per footing

| row | canonical | alt | beside (rule-held reading) |
|---|---|---|---|
| G1 | **CHANGED BY MOTION** (number; PASSES unchanged) | **CHANGED BY MOTION** (number; PASSES unchanged) | UNCHANGED BY RULE |
| G2 | **STATIC ONLY, MOTION NOT TESTED** | **STATIC ONLY, MOTION NOT TESTED** | UNCHANGED BY RULE |
| G3 | **STATIC ONLY, MOTION NOT TESTED** | **STATIC ONLY, MOTION NOT TESTED** | UNCHANGED BY RULE |
| G6 | **CHANGED BY MOTION** (number; PASSES unchanged; floor not implied) | **CHANGED BY MOTION** (same) | UNCHANGED BY RULE |
| G9 | **STATIC ONLY, MOTION NOT TESTED** | **STATIC ONLY, MOTION NOT TESTED** | UNCHANGED BY RULE |
| G12 | STATIC ONLY, UNCHANGED BY MOTION | STATIC ONLY, UNCHANGED BY MOTION | UNCHANGED BY RULE |

No row is FRAGILE: the 220 / 369 km/s cells and the four globular speeds give the same words. No gate word changes.

### Cells (the same words on both footings; numbers canonical / alt)

| row | F-own x free | F-own x op | F-R3 x free | F-R3 x op |
|---|---|---|---|---|
| G1 | UNCHANGED (planets' cores: Q_eff <= 1.5e-9 of Park) | NOT TESTED (Jupiter's own core: Q_eff 0.44 of Park, monopole counted) | ALREADY MOVING (MS3, Cassini <= 0.063) | **CHANGED** (above) |
| G2 | NOT TESTED (validity 2.0) | NOT TESTED (validity 2.0) | ALREADY MOVING (CQ2 V3S-MOVE; uncovered wake + cores 4.9e-8 / 5.7e-8) | ALREADY MOVING (V3S-MOVE is mu_K-free, KA3; 5.2e-8 / 6.0e-8) |
| G3 | UNCHANGED (worst 1.1e-8 of a line) | NOT TESTED (Jupiter's core 3.2 x Mars's line) | ALREADY MOVING (MS3, Mars <= 0.617) | NOT TESTED (Sun's core 7.3e3 / 8.4e3 x Mars's line) |
| G6 | UNCHANGED (stars subsonic, Mach 0.27-0.43; 7e-7 of the phantom) | NOT TESTED (stars Mach 4.6e3-7.3e3 collect 17-73 % of the phantom onto their own cores) | **CHANGED** | **CHANGED** |
| G9 | UNCHANGED (w = 0) | UNCHANGED (w = 0) | ALREADY MOVING (X15 / G9P1 + wake 3.5e-12, cap core 9.9e-12) | NOT TESTED (core 9.2e-5 / 1.06e-4 against 2.4e-7) |
| G12 | UNCHANGED (stars collect 4e-16 of their mass) | UNCHANGED (4.0e-9 / 4.6e-9) | (= own) | (= own) |

## Which rows rest on a static solution (INVENTORY.md)

Every deciding number was computed for a source at rest in the khronon frame, and none at P9: G1 (C6, static O(eps)
in a uniform Galactic field, mu_K = 0), G2 (C6's hedgehog, gamma_v - 1 = 8.1e-6), G3 (V3W PPN at O(GM), mu_K < 0.1 per
Mpc; C6's Mars 0.173), G6 (D10, static Plummer clusters), G12 (the static law inside R_3). G9's alpha1 = alpha2 = 0 is
a moving-source result (X15 S0-5; G9P1 today, mu_K symbolic), linear and without background charge. Beside G1 and G3
the record has a nonlinear moving Sun (AC15, MS1-MS3), at mu_K = 0. FBR1 carried these rows to P9 without recomputing
them.

## The calculation

**Linear response (Part A, sympy, from the record's quadratic action).** For a point mass M_b moving at u through a
uniform background (charge rho, operator chi(k), V = 1/chi - K/k^2, phase speed v^2 = rho V):

    dphi = -(K rho_b / k^2) (omega^2 - rho k^2/chi) / (omega^2 - rho k^2/chi + K rho),   omega = k.u

which is a barotropic fluid with self-gravity; its pole is KSC1's dispersion. The non-Newtonian part is
K^2 rho_b rho / (k^2 (omega^2 - rho V k^2)). With V constant:

| Mach u/v | abeam / static hedgehog | on the axis | far field |
|---|---|---|---|
| 0 | 1 | 1 | static hedgehog |
| 0.3 / 0.9 / 0.99 | 1.024 / 1.393 / 1.753 | 1.048 / 2.05 / 4.00 | squashed hedgehog, both sides, no wake |
| 1.01 / 2 / 10 | 1.96 / 0.5 / 0.02 | wake | Mach cone 82 / 30 / 5.7 deg, nothing upstream |
| 1e2 / 1e4 / 1e6 / 1e7 | 2e-4 / 2e-8 / 2e-12 / 2e-14 | wake | cone 0.57 deg ... 6e-6 deg |

Exactly: abeam 2/(1 + sqrt(1 - Mach^2)) below Mach 1, 2/Mach^2 above (checked by direct cone quadrature to 1e-4);
the wake's line density is lambda(T) = K M_b rho T / (u^2 - v^2) -> 4 pi G M_b rho T / u^2. **So a hypersonic source
carries no hedgehog: what is left is the pressureless focusing wake, whose size depends on the ambient charge rho and
on u, not on the stiffness.** At P9 on the Jeans branch (scales above 1/mu_K = 206 AU) there is no propagating mode at
all and the moving response is the same pressureless one. **At linear order P9 and mu_K = 0 give the same moving
response; they differ only in the static one.**

**Mach numbers (Part B).**

| setting | v, mu_K = 0 | v, P9 | Mach of the relevant speed |
|---|---|---|---|
| Sun's own hedgehog, 1 AU (F-own) | 29.8 km/s | 1.76 m/s | Earth's orbit: 1 / 1.7e4 |
| Galactic ambient at the Sun (0.0447 / 0.0514 Msun/pc^3) | 834 / 895 m/s | 0.049 / 0.053 m/s | Sun at 229.8 km/s: 276 / 257 and 4.7e6 / 4.4e6 |
| wide binary, 20 kAU, own hedgehog | 211 m/s | dust branch | relative orbit 258 m/s: 1.22 / infinite |
| outer globulars in the Milky Way's phantom | <= 0.6 km/s | dust branch | 50-300 km/s: >= 82 (alt Pal 14) / infinite |
| inside Pal 4 / Pal 14 (own phantom, F-own) | 3.25 / 1.64 km/s | 0.19 / 0.10 m/s | stars at sigma: 0.27 / 0.43 and 4.6e3 / 7.3e3 |

**Where linear response fails (KSC1's criterion GM/(r max(u^2, v^2)) >= 1).** Around every moving body inside
r_nl = GM/u^2 (the Sun at 229.8 km/s: 0.017 AU; R_A = 0.034 AU); for an equal-mass binary at rest in its own clock, at
the orbit itself (ratio 2.0); and inside the Mach cone, whose density contrast exceeds one wherever the cone is narrow
(at P9 the whole wake is a nonlinear needle). Outside the cone the field depends only on the wake's line mass. At the
rows' separations the ratio is small in every F-R3 cell: planets 1.7e-3 to 1.8e-2, wide binary 1.3e-6, globulars
<= 3.3e-3.

**At the rows' separations (F-R3, the Sun at 229.8 km/s; canonical / alt).**
- Wake: relative acceleration 7.3e-19 / 8.4e-19 m/s^2 at 1-10 AU (Mars 5.2e-4 / 6.0e-4 of its line; Earth 8.4e-5;
  Saturn 1.0e-4); Q_eff at Saturn 8.5e-33 / 9.8e-33 s^-2; alpha2-equivalent at 1 AU 3.5e-12 / 4.0e-12. The same at
  mu_K = 0 and at P9.
- Core: mu_K = 0, MS3's Bernoulli cap, 8.5e14 kg (KA6 reproduces AC15's tabulated G1 from it); P9 with mu_K in the
  operator, cap 2.5e23 kg (2.9e8 times larger), supply 8.0e21 / 9.2e21 kg (4.57 Gyr; 230 Myr gives 20 times less):
  monopole at Mars 7.3e3 / 8.4e3 of the line (230 Myr: 367 / 422), l >= 2 43 / 49; Q_eff at Saturn 5.1e-3 / 5.9e-3 of
  Park's line; alpha2-equivalent 9.2e-5 / 1.06e-4 (230 Myr 4.6e-6 / 5.3e-6) against 2.4e-7.
- Wide binary (CoM at 229.8 km/s): gamma_v - 1 = 4.9e-8 / 5.7e-8 from the ambient wake, plus 3.0e-9 from the stars'
  cores at P9, against the static 8.1e-6 and the band's 0.16.
- Outer globulars: sigma excess over Newton <= 2.2e-4 (x2 bracket 4.4e-4) at 50 km/s, falling as u^-2.

## Known answers and twins

| check | result |
|---|---|
| KA1, the record's L2 with a moving source | PASS: equals the fluid form, residual 0; pole = rho(k^2/chi - K) |
| KA2, static limit | PASS: X15 S0-5's U_N = K(L^2 k^2 + 2)/(L^2 k^4), residual 0; Mach 0 gives G M/L^2; P9 static gives JDB1's G M mu^2/2 = 6.969e-8 m/s^2 (6.97e-8) |
| KA3, the record's moving result (X15 S0-5, CQ2 V3S-MOVE) | PASS: rho -> 0 at omega != 0 gives Newton for every mu_K; omega -> 0 first keeps the hedgehog |
| KA4, pressureless limit and drag | PASS: cone, nothing upstream, lambda -> +4 pi G M rho T/u^2; drag = X15 3c's 4 pi G GM rho lnLambda / w^2 |
| KA5, KSC1's phase speeds | PASS: 29.78 km/s, 1.755 m/s, 0.317 m/s (29.8e3, 1.8, 0.32) |
| KA6, AC15's core cap | PASS: G1 Earth 4.28e-4 (1.02 of 4.2e-4), Mars 1.14e-3 (0.95 of 1.2e-3) |
| C-CONE, second route | PASS: 2/Mach^2 to 7e-5 (Mach 2) and 1e-4 (Mach 10) |
| **T1** (omega^2 sign flipped) | **bites**: KA4 fails (no cone; lambda negative); every word NO VERDICT |
| **T2** (mu_K x 1e3) | **bites**: KA5 and KA2c fail; every word NO VERDICT |

Compute: one process, `caffeinate -i nice -n 17 python3 -I -B`, a few minutes, 263 MB peak (first run); memory free 93 % before
each run. No network.

## What is assumed

- **Frame.** F-own (source at rest in its own clock; FN1's assertion) and F-R3 (moving through the clock of the
  enclosing R_3 system, here the Milky Way's, taken at rest in the Milky Way's static frame: a potential flow cannot
  co-rotate). Speeds stated, not data: 229.8 km/s (220 and 369 beside); globulars 50-300 km/s.
- **Uniform motion.** Crossing times (30 AU at 229.8 km/s: 0.6 yr; 0.1 pc: 430 yr) are short against every orbit,
  so the wake is quasi-steady; the wake length u x 230 Myr enters only logarithms. The Galactic orbit turns the wind,
  so the 4.57 Gyr supply is an upper bound for a lopsided core.
- **Rule 6.** The ambient inside R_3 is the law's phantom (0.0447 / 0.0514 Msun/pc^3 at the Sun); the cold
  component's P9 static halo (JDB1 Case A) is excluded by rule and appears only in KA2c.
- **Frozen coefficients.** Uniform background on the scale of each separation; the point-mass wake used for the
  clusters (an extended source gives less); the planets' own cores in the Sun's mu_K = 0 hedgehog at L* 24 pc.
- **The record's grader convention**: the core counted as a monopole at the planets (AC15 does so for its cap).

## Two readings, at equal strength

- **Operator inside R_3.** Rule 6 fixes the layout of the cold component; it does not say whether mu_K acts in the
  khronon's operator inside R_3. With it (KSC1's reading), the moving Sun's core is supply-limited and not bounded
  under G3's and G9's lines. Without it, MS3 applies as it stands (moving Sun PASS, scoped). The algebra does not
  decide; it is the same open question as rule 6 versus the action (G0b).
- **Frame.** If the Sun is at rest in the clock, the static rows stand for the Sun's field, but the planets plough
  through its hedgehog at Mach 1 (mu_K = 0) or 1.7e4 (P9) with cores of their own. If the Sun moves through the Milky
  Way's clock (which rule 6's construction suggests: a star has no R_3 of its own, JDB1), no hedgehog is carried at
  all, and the planetary anomaly and the quadrupole become the wake's and the core's.
- **Monopole counted or absorbed.** A constant core monopole is indistinguishable from the Sun's mass; its growth
  (about 6e4 kg/s, 1e-18 per year) is far below any bound. Absorbed, the l >= 2 part still reaches 43 / 49 times Mars's
  line over 4.57 Gyr for a fully lopsided core, about 2 times over 230 Myr: the bound does not close either way.
- **Rule-held.** Read as a rule on the dynamics too, rule 6 makes everything inside R_3 the static law's halo and no
  row can change by motion (printed beside every row).

## What a nonlinear treatment would need

An axisymmetric Euler solve like MS3's with the P9 equation of state (h = rho / chi_inf, 2.9e8 times softer than at
mu_K = 0), a shock-capturing scheme at Mach 4e6-8e6 that resolves the downstream needle (width about R_A / Mach), an
inner boundary that conserves the khronon charge (the core is supply-limited, not cap-limited, so its history matters),
the wind turning over a Galactic orbit, and the grader with the monopole both counted and absorbed. The same for the
planets' own cores (Jupiter, Saturn), for the stars inside an outer globular at rest in its own clock (where 17-73 % of
the phantom would collect onto stars in 4.57 Gyr, so the static boost is not a stationary state at P9), and the
two-body flow of a wide binary at rest in its own clock.

## Files

`FROZEN_CRITERIA.md`, `INVENTORY.md`, `DEPARTURES.md`, `mvs1.py`, `mvs1.out` / `.json` (graded run),
`mvs1_T1.*`, `mvs1_T2.*` (twins), `mvs1_RUN1.*`, `mvs1_RUN2.*` (earlier runs, D1, D3).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
