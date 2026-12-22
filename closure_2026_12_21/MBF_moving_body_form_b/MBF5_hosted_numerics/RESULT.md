# MBF5 RESULT: a body hosted by the Milky Way, time-dependent non-linear numerics

Information only. Nothing is adopted and no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. The two footings
(canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2) were run separately and are never pooled. The clock's charge is cold
dark energy, a gravitating field component, never a particle. Nothing here says the data favour the framework.
Set-up: `CANDIDATES.md` (committed alone first, 5d97869769). Departures: `DEPARTURES.md`. Numbers:
`mbf5_aggregate.out`, `F_TABLE.tsv`, `SYSTEMS.tsv`, `runs/*.json`.

## 1. Words (H5), per reading and per footing

| reading | canonical | alt |
|---|---|---|
| multi-stream (MS) | **HOSTED-LAW-STRIPPED** | **HOSTED-LAW-STRIPPED** |
| single-stream (SS, HJ viscosity) | **STRIPPED on the 8 systems that could be evaluated; NOT EVALUABLE for Pyxis** (hold solve lost at 0.76 t_M; section 4) | **STRIPPED on 7; NOT EVALUABLE for Pyxis and the wide binary** (hold solve lost at 0.74-0.88 t_M) |
| single-stream, sticky bracket (SSm) | STRIPPED on all 9 systems, Pyxis included | STRIPPED on the 8 systems run (Segue 1 stopped at the cut-off), Pyxis and the wide binary included |
| lane word | **HOSTED-LAW-STRIPPED** (MS), with no reading keeping the law, so not SPLIT-BY-READING | the same |

These words are for the physical case, both host effects together, body plunging with g_ext along its motion
(sign +1), S-EFE start, mu_K = 0. Every named system where the static extra pull exceeds 10 per cent of Newton reads
STRIPPED (f_EFE < 0.5) on both footings and both readings, except the SS runs that lost the hold solve (NOT
EVALUABLE there, section 4).

**Why.** Effect (c) of H2 is the whole cause:
- In the held state the force on the charge, grad(Xi - phi), is zero everywhere.
- The host's pull accelerates the baryons and not the charge (Xi_host - phi_host is constant), so in the body frame the
  whole charge feels -a_body.
- A rigid shift of the charge against the baryons meets almost no restoring force: a point mass pulls a charge shell
  around it with no net force. So the charge falls behind and leaves, outer shells first. Compression is resisted
  where the field is near-Newtonian (section 8), and that charge goes last.
- The time to settle is t_f ~ 2-2.6 sqrt(2 r / g_ext) for every system (Sun 0.34-0.57 Myr at 5-30 kAU; clusters 15-32
  Myr at r_h; Draco 82 Myr).
- Removing the pseudo-force (mutation 2) keeps f = 1.000 at every radius for 10 t_M, so nothing else in the code
  strips.
- The host stream (effect i) changes nothing in MS (f = 1 to round-off; section 5). In SS with sign +1 it only speeds
  the same end state up (Sun t_f 0.085 Myr against 0.34).

**Against the expectations written before any number (H1).**
- SS: STRIPPED, as KSD1 expected. (In SS the swept charge also piles up in front of the core and can break the hold
  solve; section 4.)
- MS: the law is NOT kept inside the T3 radius r_t = sqrt(G M_b / g_ext) (5776 AU for the Sun, canonical, 1.778e-10).
  - At 5000 AU, f_EFE = 0.33 with the 0.3 r_M core.
  - It is 0.11 with a 0.15 r_M core and 0.05 with a 0.1 r_M core.
  - The share left at every resolved radius is the rigid core's own held charge (section 6).
- So the MS expectation fails. The drain does not stop at r_t.

**Two checks that could have saved the law, and did not.**
- **Back-reaction.** The lagging charge pulls the baryons back. The variant "selfb" uses the baryon-weighted pull of
  the charge, minus its static value. In it, Pal 4's acceleration drops to 26 per cent of g_ext around 12 t_M, then
  recovers as the charge leaves. Pal 4 still ends at f_EFE = 0.000 at r_h; Pal 3 and Draco too; the Sun is unchanged.
  The cruder centre-point variant ("self") kept Pal 4 at 0.92 / 0.63. It is wrong for an extended body: at t = 0 it
  already gave the body a pull of 64 per cent of g_ext from its own static charge. A static body in AQUAL feels none,
  by the Bekenstein-Milgrom momentum theorem (DEPARTURES 21).
- **Start.** From S-ISO the effect (ii) runs reach the same end state as from S-EFE.

## 2. Controls (H4)

**H-C1, host off: PASS.** MBF3's 1e11 Msun, 230 km/s case, rerun in scaled units:
- MS: f = 1.0000 at 10 / 30 / 100 kpc; max |delta f| = 5.4e-11.
- SS: 0.9625 / 0.3693 / 0.1247 against MBF3's identical numbers; max |delta f| = 1.3e-14.
- Mutation 1 (drop +grad Xi): the hold solve fails at t = 0.068 t_M, as in MBF3.

**H-C2, stream off, field on, body held at rest.**

| start | Sun canonical | Sun alt | Pal 4 canonical | Pal 4 alt |
|---|---|---|---|---|
| S-EFE, MS and SS | REPRODUCES-STATIC, max abs(f - 1) = 0.000 | the same | the same | the same |
| S-ISO, MS and SS | DIFFERS-FROM-STATIC, f 0.87 / 0.77 / 0.82 / 0.85 at 5 / 10 / 20 / 30 kAU (max 0.234) | DIFFERS, max 0.216 | DIFFERS, 1.05 / 0.86 at r_h / 2 r_h (max 0.140), not settled at 60 t_M | DIFFERS, max 0.161 |

- The S-EFE start is a steady state of the time-dependent system to round-off. The static truncation the hosted rows
  were graded with is therefore a solution of the dynamics.
- The S-ISO start is not. Placed in the field it holds about 2000 M of isolated charge in the box against 0.27 M held
  in the EFE state. That charge flows and has not all left by 30-60 t_M.
- Checks (section 6):
  - Pal 4's DIFFERS is slowness only: by 180 t_M (226 Myr) it reads 1.004 / 0.992, REPRODUCES-STATIC.
  - The Sun's DIFFERS (about 0.23) is stable over three resolutions and settled. The box check failed to start.
  - So for a point mass started from the isolated state, the dynamics settles about 15-25 per cent below the static
    EFE pull at 5-30 kAU.
  - This bears only on the S-ISO start. The S-EFE start is exact.
- Mutation 1 twins: the Sun loses the hold solve at once; Pal 4 drifts to 1.18 / 1.04 and loses it at t = 2. The
  mutation bites.

**H-C2b, free fall (effect ii alone): the share of the static EFE pull that survives, and when.**
- Point masses (Sun, wide binary): with the 0.3 r_M core, 0.33-0.41 at 5 kAU and 0.19-0.24 at 10-30 kAU, by 0.34-0.9
  Myr. Every surviving per cent is the rigid core's held charge: f scales with that charge (0.47 / 0.24 / 0.075 / 0.04
  / 0.03 at r >= 1 r_M for cores of 0.45 / 0.3 / 0.15 / 0.1 / 0.05 r_M). The core-free limit is 0.
- Clusters and dwarfs: 0.000-0.002 at r_h and 2 r_h, settled, t_f 15-32 Myr (Draco 76-82 Myr). Segue 1: 0.027-0.032,
  t_f 16-19 Myr.
- MS = SS to 3 decimals; S-ISO = S-EFE.

**H-C3** (free-fall transformation in sympy and Lean) is MBF4's, not run here.

## 3. Named systems (H3), S-EFE start, settled share at the graded radii

| system | footing | r | static extra / Newton | MS both (= ii) | SS ii | SS both +1 | SS both -1 | SSm both +1 | t_f MS (Myr) | r_s MS | word MS / SS both +1 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Sun | canonical | 5000 AU | 0.275 | 0.327 | 0.326 | 0.326 | 0.326 (not settled) | 0.326 | 0.339 | 3622 AU | STRIPPED / STRIPPED |
| Sun | canonical | 10000 AU | 0.379 | 0.240 | 0.240 | 0.240 | 0.240 (not settled) | 0.240 | 0.339 | 3622 AU | STRIPPED / STRIPPED |
| Sun | canonical | 20000 AU | 0.384 | 0.235 | 0.234 | 0.234 | 0.238 (not settled) | 0.235 | 0.452 | 3622 AU | STRIPPED / STRIPPED |
| Sun | canonical | 30000 AU | 0.384 | 0.232 | 0.232 | 0.232 | 0.243 (not settled) | 0.232 | 0.565 | 3622 AU | STRIPPED / STRIPPED |
| WB | canonical | 5000 AU | 0.203 | 0.411 | 0.410 | 0.410 | 0.410 | 0.410 | 0.375 | 4436 AU | STRIPPED / STRIPPED |
| WB | canonical | 10000 AU | 0.370 | 0.237 | 0.237 | 0.237 | 0.237 | 0.237 | 0.375 | 4436 AU | STRIPPED / STRIPPED |
| WB | canonical | 20000 AU | 0.383 | 0.236 | 0.235 | 0.235 | 0.237 | 0.235 | 0.5 | 4436 AU | STRIPPED / STRIPPED |
| WB | canonical | 30000 AU | 0.378 | 0.225 | 0.224 | 0.224 | 0.231 | 0.225 | 0.5 | 4436 AU | STRIPPED / STRIPPED |
| Pal3 | canonical | 20.2 pc | 5.343 | 0.000 | 0.000 | 0.000 | 0.564 (not settled) | 0.000 | 26.4 | 1.9 pc | STRIPPED / STRIPPED |
| Pal3 | canonical | 40.4 pc | 6.889 | 0.000 | 0.000 | 0.000 | 1.281 (not settled) | 0.000 | 31.6 | 1.9 pc | STRIPPED / STRIPPED |
| Pal4 | canonical | 15.9 pc | 4.750 | -0.000 | -0.000 | -0.000 | 0.000 | -0.000 (not settled) | 25.1 | 1.5 pc | STRIPPED / STRIPPED |
| Pal4 | canonical | 31.8 pc | 6.469 | 0.000 | 0.000 | 0.000 | 1.399 | 0.000 (not settled) | 27.7 | 1.5 pc | STRIPPED / STRIPPED |
| Pal14 | canonical | 27.6 pc | 5.195 | 0.000 | 0.000 | 0.000 | 1.269 (not settled) | 0.000 | 23.9 | 3.1 pc | STRIPPED / STRIPPED |
| Pal14 | canonical | 55.2 pc | 5.388 | 0.001 | 0.001 | 0.001 | 0.614 (not settled) | 0.001 | 31.9 | 3.1 pc | STRIPPED / STRIPPED |
| Crater | canonical | 19.6 pc | 6.752 | 0.000 | 0.000 | 0.000 | 0.000 | 0.008 (not settled) | 30.8 | 1.8 pc | STRIPPED / STRIPPED |
| Pyxis | canonical | 17.1 pc | 2.701 | -0.001 | -0.001 | 1.037 (lost t 0.76) | 1.349 (not settled) | -0.001 | 15.1 | 1.8 pc | STRIPPED / NOT EVALUABLE (hold solve lost at t 0.758 t_M) |
| Draco | canonical | 257.0 pc | 6.454 | 0.002 | 0.002 | 0.002 | 1.138 (not settled) | 0.002 | 81.8 | 32.3 pc | STRIPPED / STRIPPED |
| Segue1 | canonical | 23.9 pc | 2.108 | 0.031 | 0.027 | 0.021 | 0.025 | 0.021 | 17.6 | 6.5 pc | STRIPPED / STRIPPED |
| Sun | alt | 5000 AU | 0.323 | 0.281 | 0.281 | 0.281 | 0.281 (not settled) | 0.281 | 0.392 | 3294 AU | STRIPPED / STRIPPED |
| Sun | alt | 10000 AU | 0.455 | 0.197 | 0.197 | 0.197 | 0.198 (not settled) | 0.197 | 0.392 | 3294 AU | STRIPPED / STRIPPED |
| Sun | alt | 20000 AU | 0.462 | 0.188 | 0.188 | 0.188 | 0.196 (not settled) | 0.188 | 0.392 | 3294 AU | STRIPPED / STRIPPED |
| Sun | alt | 30000 AU | 0.469 | 0.194 | 0.194 | 0.194 | 0.219 (not settled) | 0.194 | 0.49 | 3294 AU | STRIPPED / STRIPPED |
| WB | alt | 5000 AU | 0.244 | 0.362 | 0.362 | 0.717 (lost t 0.74) | 0.362 (not settled) | 0.362 | 0.434 | 4035 AU | STRIPPED / NOT EVALUABLE (hold solve lost at t 0.742 t_M) |
| WB | alt | 10000 AU | 0.448 | 0.202 | 0.202 | 0.659 (lost t 0.74) | 0.202 (not settled) | 0.202 | 0.434 | 4035 AU | STRIPPED / NOT EVALUABLE (hold solve lost at t 0.742 t_M) |
| WB | alt | 20000 AU | 0.465 | 0.195 | 0.195 | 0.835 (lost t 0.74) | 0.199 (not settled) | 0.195 | 0.434 | 4035 AU | STRIPPED / NOT EVALUABLE (hold solve lost at t 0.742 t_M) |
| WB | alt | 30000 AU | 0.463 | 0.188 | 0.188 | 0.961 (lost t 0.74) | 0.202 (not settled) | 0.188 | 0.543 | 4035 AU | STRIPPED / NOT EVALUABLE (hold solve lost at t 0.742 t_M) |
| Pal3 | alt | 20.2 pc | 5.912 | 0.000 | 0.000 | 0.000 | 0.089 (not settled) | 0.000 (not settled) | 25.2 | 1.9 pc | STRIPPED / STRIPPED |
| Pal3 | alt | 40.4 pc | 7.613 | 0.000 | 0.000 | 0.000 | 1.303 (not settled) | 0.002 (not settled) | 29.7 | 1.9 pc | STRIPPED / STRIPPED |
| Pal4 | alt | 15.9 pc | 5.256 | 0.000 | -0.000 | -0.000 | 0.000 | -0.000 (not settled) | 21.8 | 1.5 pc | STRIPPED / STRIPPED |
| Pal4 | alt | 31.8 pc | 7.136 | 0.000 | 0.000 | 0.000 | 1.393 | 0.002 (not settled) | 28.4 | 1.5 pc | STRIPPED / STRIPPED |
| Pal14 | alt | 27.6 pc | 5.732 | 0.001 | 0.001 | 0.001 | 1.444 (not settled) | 0.001 | 23.1 | 3.0 pc | STRIPPED / STRIPPED |
| Pal14 | alt | 55.2 pc | 5.942 | 0.001 | 0.001 | 0.001 | 0.705 (not settled) | 0.001 | 30 | 3.0 pc | STRIPPED / STRIPPED |
| Crater | alt | 19.6 pc | 7.464 | 0.001 | 0.001 | 0.000 | 0.000 | 0.235 (not settled) | 28.8 | 1.8 pc | STRIPPED / STRIPPED |
| Pyxis | alt | 17.1 pc | 3.005 | -0.001 | -0.001 | 1.025 (lost t 0.88) | 1.543 (not settled) | -0.001 | 15.8 | 1.8 pc | STRIPPED / NOT EVALUABLE (hold solve lost at t 0.884 t_M) |
| Draco | alt | 257.0 pc | 7.136 | 0.002 | 0.002 | 0.002 | 0.976 (not settled) | 0.002 | 76.4 | 31.9 pc | STRIPPED / STRIPPED |
| Segue1 | alt | 23.9 pc | 2.356 | 0.032 | 0.029 | 0.021 | 0.024 | not run | 16.2 | 6.3 pc | STRIPPED / STRIPPED |

Notes:
- **Sun and wide-binary values are upper bounds.** They are set by the 0.3 r_M rigid core's held charge; the core-free
  limit is 0 (section 6).
- **MS both.** For the point masses this column is the effect (ii) run. The MS run with the stream at the record's W
  matches it to the stated amount over the time it ran (DEPARTURES 8).
- **r_s** is where f_EFE first drops below 0.5, read out to five times the largest graded radius. For the point masses
  it sits at about 1.5 core radii and falls with the core. Beyond that range, charge falling in from upstream lifts f
  (DEPARTURES 20).
- **t_f** is the time after which f stays within 0.02 of its final value.

## 4. Single-stream with the stream: where the hold solve is lost

- With MBF3's reflecting core, the swept charge piles up on the core's upstream face. The hold equation then has no
  solution: the monopole flux needed plus the host's share passes the cap a0.
  - Sun and wide binary: lost at 0.54-0.86 t_M.
  - Clusters: lost at 0.76-7.2 t_M.
  - f at that moment is 0.85-1.5.
- Kept as a variant, listed in `mbf5_aggregate.out`.
- The graded runs let charge that reaches the core pass downstream (DEPARTURES 6). With that:
  - all clusters and dwarfs strip to 0.000-0.021 by 12 t_M;
  - Sun and wide binary (sign +1) strip to the effect (ii) values;
  - Pyxis (both footings) and the alt wide binary still lose the hold solve at 0.74-0.88 t_M, with f 0.66-1.04. They
    are NOT EVALUABLE in SS with the stream.
  - Sign -1 (the body accelerating against its motion): the Sun and wide binary reach the effect (ii) values by 4 t_M;
    the clusters are in sections 5 and 9.

## 5. Effects alone and the bracket

Per reading. Words are by the H5 lines over the systems run. Every row is S-EFE, mu_K = 0.

| reading | effect (i) alone, the stream | effect (ii) alone, free fall | both, sign +1 | both, sign -1 (bracket) |
|---|---|---|---|---|
| MS | KEPT: max abs(f - 1) = 4.1e-5 (Pal 4, 60 t_M, both footings), 5.4e-4 (Sun, 3 t_M at W = 688). In the held state the uniform host stream feels no force and stays uniform | STRIPPED, all 9 systems, both footings | Pal 4 (both footings, 60 t_M) and Sun (3 t_M) equal effect (ii) to <= 0.001: STRIPPED | Pal 4 equals effect (ii): STRIPPED |
| SS | Pal 3, Pal 4, Pal 14, Crater, Draco, Segue 1: STRIPPED. Sun, wide binary, Pyxis: hold solve lost at 0.71-0.93 t_M, with f 0.99-1.26 at that moment | STRIPPED, all 9 systems; identical to MS | STRIPPED, except Pyxis (both footings) and the alt wide binary, which lost the hold solve | Sun and wide binary (4 t_M), Crater: STRIPPED. Pal 4: 0.000 at r_h but 1.40 at 2 r_h (WEAKENED). Pal 3 0.56 / 0.09, Pal 14 1.27 / 1.44, Pyxis 1.35 / 1.54, Draco 1.14 / 0.98 (canonical / alt): not settled at 60 t_M. Segue 1: 0.02 at 12 t_M, STRIPPED (the 60 t_M runs were stopped at the cut-off) |
| SSm (sticky) | not run | not run | STRIPPED on every system run (canonical all 9; alt 8 of 9, Segue 1 stopped at the cut-off), Pyxis included | not run |

- **Single-stream sign -1.** The pseudo-force slows the incoming stream in the body frame, and in one fluid the host
  charge piles up around the body. Swept charge then adds to the pull at 2 r_h (section 9).
- **The perpendicular case** (a circular orbit) is not run. In MS both signs strip where both were run (Pal 4, and effect (ii), which does not depend on the sign), so the bracket is tight: STRIPPED.
  In SS the + sign strips and the - sign leaves the clusters unsettled at 60 t_M, so for clusters the SS bracket is
  open.

## 6. Checks (convergence, box, core, back-reaction, mu_K, mutations)

All are multi-stream, effect (ii), canonical, S-EFE. "Point" is the Sun-like point mass; numbers are f_EFE at the Sun's
5 / 10 / 20 / 30 kAU unless stated.

| check | result |
|---|---|
| resolution, point: lo / xlo / hi (dln r 0.08 / 0.12 / 0.053) | 0.314 / 0.231 / 0.226 / 0.226; 0.327 / 0.240 / 0.235 / 0.232; 0.311 / 0.226 / 0.222 / 0.222. Spread <= 0.016 |
| resolution, Pal 4 at r_h | 0.001 / -0.000 / 0.001 |
| box 2000 -> 4000 r_M | point: changes <= 0.002; Pal 4: 0.000 -> 0.000 |
| rigid core, point (f at r >= 1 r_M) | r_in 0.45 / 0.3 / 0.15 / 0.1 / 0.05 r_M: 0.47 / 0.23 / 0.075 / 0.04 / 0.03 (the last at 3 t_M, still falling). Core charge 0.173 / 0.083 / 0.022 / 0.0099 / 0.0025 M. f follows the core charge; core-free limit 0 |
| rigid core, Pal 4 at r_h | r_in 0.02 a / 0.05 a / 0.15 a: -0.001 / 0.000 / 0.015 |
| back-reaction "selfb" (DEPARTURES 21) | point 0.326 / 0.240 / 0.235 / 0.233, the same as fixed. Pal 4: 0.000, lowest a_body 26 per cent of g_ext. Pal 3: 0.000, 47 per cent. Draco: 0.002, 92 per cent. Segue 1: 0.031, 100 per cent |
| centre-point "self" (a record of an error, DEPARTURES 21) | Pal 4 0.92 / 0.63, not settled; a static self-pull of 64 per cent of g_ext at t = 0 |
| mu_K = 0.1 per Mpc | point 0.326 / 0.240 / 0.235 / 0.233 at 8 t_M, the same as mu_K = 0. Pal 4: 0.000 |
| mutation 2 (pseudo-force dropped) | f = 1.000 at every radius for 10 t_M: the drain has no other cause |
| mutation 1 (+grad Xi dropped) | the hold solve fails at 0.075 t_M |
| systems mutation (Newton for the law) | the x_e checks against PAL1 FAIL (Pal 4 0.0078 against 0.092) |
| controls mutation | the zero-force check C1z fails at 1.0 (2e-15 / 7e-14 unmutated) |
| controls K line (mu_K static change < 1e-6) | FAILS as drawn: 1.4e-4 for Draco (2e-5 relative). Left failing (DEPARTURES 14) |
| H-C2 S-ISO, Pal 4: lo / hi / 180 t_M | 1.05 / 0.86; 1.059 / 0.859; **1.004 / 0.992 (REPRODUCES-STATIC at 180 t_M)** |
| H-C2 S-ISO, Sun: box 4000 / resolution | box 4000: START FAILED (hold solve, residual 3.7e-3); resolution xlo / lo / hi: 0.86 / 0.74 / 0.80 / 0.82; 0.87 / 0.77 / 0.82 / 0.85; 0.885 / 0.770 / 0.831 / 0.849. The Sun's DIFFERS is stable with resolution, settled at 30 t_M (3.4 Myr) |

## 7. Wide binaries (H5a)

gamma_pred = 1 + f_EFE x (static extra / Newton) at the graded separation. DR4: 1.1375 +- 0.0475 (canonical), 1.1575 +-
0.0487 (alt). Values are at 10 kAU; 5, 20 and 30 kAU are in `mbf5_aggregate.out`.

| footing | static EFE, no screen | hosted, 0.3 r_M core | hosted, 0.15 r_M core | core-free limit |
|---|---|---|---|---|
| canonical | 1.370 (+4.9 sigma, EXCLUDED) | 1.088 (-1.0 sigma, CONSISTENT) | 1.03 (-2.3 sigma, TENSION) | **1.000 (-2.9 sigma, TENSION)** |
| alt | 1.448 (+6.0 sigma, EXCLUDED) | 1.090 (-1.4 sigma, CONSISTENT) | not run | **1.000 (-3.2 sigma, EXCLUDED)** |

- **The wide binary is HOSTED-LAW-STRIPPED** on both readings and footings, in a state reached in 0.4-0.9 Myr.
- The CONSISTENT values come from the rigid core's held charge and fall with the core (section 6). They are not a
  prediction.
- The core-free hosted solution is Newton. That is G2's present reading, FAILS, unchanged: TENSION on canonical,
  EXCLUDED on alt.
- **30 km/s sensitivity** (canonical): MS 0.412 / 0.238 / 0.236 / 0.225, the same as the effect (ii) run; SS 0.410 / 0.237 / 0.235 / 0.224.
  The answer does not depend on w.
- **No sealed DR5 number:** there is no survivor (H5f).

## 8. Solar System, 1-200 AU (H5b)

**Word: NOT EVALUABLE on both readings.** 1-159 AU lies inside the smallest rigid core that ran, and that run stopped at
0.12 Myr. What was reached (canonical, multi-stream, effect ii):
- **0.02 r_M core (159 AU).**
  - f stayed 1.000 at 200 AU, 0.999 at 400 AU and 0.997 at 800 AU until the hold solve was lost at 1.05 t_M (0.12 Myr).
  - Over the same time it fell to 0.94 / 0.57 / 0.54 at 2000 / 4000 / 8000 AU.
  - The drain runs from outside in.
- **0.05 r_M core (398 AU).** f was 0.75 at 480 AU and 0.54 at 800 AU after 0.34 Myr, still falling.
- **Inner charge.** Where the field is near-Newtonian the charge resists compression: (1 - mu) is small, so the hold
  response to any change in density is large. The numbers above do not show that charge leaving in the time reached.
- **Size of what is at stake.** The static EFE extra at 200 AU (the truncation without the screen) is 7.1e-3 of
  Newton. That is about 300 times Cassini's gamma - 1 line (2.3e-5). Up to 0.12 Myr the hosted solution leaves it in
  place at 200 AU. On what was reached, the stabiliser is still needed.
- **Park's Q2.** Not computed: no l = 2 term was taken from the dynamic field at the Sun.
- **Single-stream.** The capture radius 2 r_M / W^2 is 0.034 AU. The runs stop at the 2400 AU core, so they say
  nothing at 1-200 AU.
- **What is missing.** A run that resolves 1-200 AU (a core <= 1 AU) to Myr times. The hold solve near such a core is
  stiff; the 0.02 r_M run already lost it.

## 9. Clusters (H5c), POST HOC

POST HOC: the needed ordering was known from HSX5 before this lane.

**DOES-NOT-ORDER on every reading and footing that could be evaluated.**
- f_EFE at r_h in the settled state is 0.000-0.001 for Pal 3, Pal 4, Pal 14, Crater and Pyxis. That holds for MS, SS
  effect (ii) and SS both (+1).
- The state is reached in 15-32 Myr, so it also holds "after 10 Gyr" in a uniform field.
- Pal 3 would need >= 0.5.
- At the pericentre field (multi-stream, effect ii, x_e(peri)):
  - Pal 3, Pal 4, Crater and Pyxis read 0.000 at r_h on both footings.
  - Pal 14 (x_e 2.69 / 2.32) drains to 0.07 by 6 t_M. Then charge falling in from upstream collects in its rigid core
    (core charge x30), f climbs to 0.92 / 1.0, and the hold solve is lost at 42-50 t_M. That rise is an artefact of the
    core (DEPARTURES 20). The physical reading is the drained 0.07.
- Time to strip, MS canonical (information): Pyxis 15 < Pal 14 24 < Pal 4 25 < Pal 3 26 < Crater 31 Myr.
- The swept-charge ratio along the orbit and Lambda_N at pericentre were not computed here (MBF4).
- **Single-stream with sign -1** (bracket), at 60 t_M, canonical / alt:
  - f at r_h: Pal 3 0.56 / 0.09, Pal 4 0.000 / 0.000, Pal 14 1.27 / 1.44, Crater 0.000 / 0.000, Pyxis 1.35 / 1.54;
  - at 2 r_h, Pal 3 and Pal 4 read 1.28-1.40. That is swept host charge piling up around the body;
  - Pal 3, Pal 14 and Pyxis are not settled.
  - Word: NOT EVALUABLE (Pal 3 and Pal 14 not settled). The canonical values, taken as they stand, would not order
    either: Pal 14 is above 0.5.

## 10. Dwarfs, L* and the survivor (H5d-H5f): information for MBF4 and the lead

This lane does not grade H5d-H5f (`CANDIDATES.md`, known departure 7).
- **H5d input.** The settled pull at r_h implies sigma ratios sqrt(g / g_static,EFE) of:
  - Draco: -0.43 dex (canonical), -0.45 dex (alt);
  - Segue 1: -0.23 / -0.25 dex;
  - clusters: -0.28 to -0.46 dex.
  A STRIPPED dwarf is Newtonian. Whether that is BETTER or WORSE than the record's class-median misfit is for the lead.
- **H5e, information.** Both readings remove the clusters' law-driven excess, the one that fixed L* (the pattern H5e
  calls CONTRADICTED, as MVS1 found). At 1-200 AU this lane cannot say whether the hosted solution replaces L* (section
  8).
- **H5f.** No reading on either footing keeps the wide binary's law, so there is no survivor.

## 11. Not run, or stopped

**Not run:**
- H-C3 (MBF4's lane).
- A 3-D perpendicular (circular-orbit) case; it is bracketed by the two parallel signs.
- An orbit integration over 10 Gyr. The settled state in a uniform field is used, and it is reached in under 0.1 Gyr.
- Tides.
- P9: NOT EVALUABLE, not attempted.
- On the alt footing: the resolution, core-size, back-reaction and mu_K checks. They were run on canonical only.
- Multi-stream with the stream for Pal 3, Pal 14, Crater, Pyxis, Draco, Segue 1 and the wide binary, and for the Sun on
  the alt footing. The multi-stream identity (stream passive, both = effect ii) was shown on Pal 4 (both footings,
  60 t_M) and the Sun (canonical, 3 t_M).
- The wide binary at 30 km/s on the alt footing.
- Park's Q2 from the dynamic field.

**Failed to start:** the Sun's S-ISO start in the 4000 r_M box (hold solve).

**Lost the hold solve** (listed with times in sections 4 and 8, and in `mbf5_aggregate.out`):
- single-stream with the stream: Sun, wide binary, Pyxis;
- the 0.02 r_M core;
- Pal 14 at its pericentre field after 42-50 t_M.

**Stopped by hand:**
- For load: the Segue 1 sticky runs with the reflecting core (a variant; no output).
- At the cut-off (02:07):
  - Segue 1 sticky with the pass-through core, alt (12.8 min wall);
  - Segue 1 single-stream sign -1 to 60 t_M, both footings (15.2 / 13.5 min wall).
  None had written output. Their 12 t_M sign -1 runs stand (f 0.025 / 0.024).

**Wall cap:** no run reached its wall cap (2400-3000 s). The longest run was the high-resolution point mass, about 40 min
wall.

**Not compared:** this lane did not see the blind lane MBF6. The lead compares.
