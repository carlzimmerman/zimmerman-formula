# MBF hosted RESULT: does a body inside a host keep form B's law?

This synthesis compares three lanes, graded against `FROZEN_CRITERIA_HOSTED_ADDENDUM.md` (local 617857e75a, committed
alone before any number):
- MBF4, analytic and Lean;
- MBF5, time-dependent numerics;
- MBF6, a blind time-dependent check.

Carl's decision of 2026-12-21 (`CARLS_DECISION_2026-12-21_HOSTED_BODIES.md`) was committed alone first.

## Verdict

### Words

**Constant velocity** (from `RESULT.md`, unchanged):
- mu_K = 0 and 0.1 per Mpc: **NO STEADY STATE**;
- mu_K = 1e9 per Mpc (P9): **NOT EVALUABLE**.

**Hosted bodies, mu_K = 0 (and 0.1 per Mpc, where it was run and changed nothing):**

| reading | canonical | alt |
|---|---|---|
| single-stream | **HOSTED-LAW-STRIPPED** | **HOSTED-LAW-STRIPPED** |
| multi-stream | **HOSTED-LAW-STRIPPED** | **HOSTED-LAW-STRIPPED** |

The lane word is therefore not SPLIT-BY-READING. At P9 the hosted word is NOT EVALUABLE, for the same reason as at
constant velocity.

### The cause

It is the host's pull: effect (ii) of the addendum.
- The host accelerates the body's stars but not its held charge (X-D5 / T3). In the body's frame the whole charge is
  pushed back at g_ext.
- The stars can pull back only a charge that is displaced unevenly. A charge shell shifted rigidly around a point mass
  feels no net force from it.
- So the charge lags and leaves, outer shells first, in about 2-2.6 sqrt(2 r / g_ext):
  - 0.3-0.6 Myr at 5-30 kAU for a star;
  - 15-50 Myr at r_h for the clusters;
  - about 80 Myr for Draco.
- With the pseudo-force removed, f stays at 1.000 (MBF5 mutation 2). Nothing else in the code strips.
- The stream (effect i) adds nothing in the multi-stream reading. In the single-stream reading it sweeps the charge out
  faster: in 4 r / w, which is 825 years at 10 kAU.

### What remains

Charge stays only inside a small inner radius r_s:
- 3.6-4.9 kAU for the Sun and a wide binary;
- 1-2 pc for the clusters.

Most of that remnant is the solvers' assumed held core. As MBF5 shrinks its core, f beyond 1 r_M goes
0.47 → 0.24 → 0.08 → 0.04 → 0.03.

### The static truncation

- **A body held at rest** by a non-gravitational force reproduces the static external-field truncation exactly (H-C2,
  all three lanes). That truncation is what the hosted rows were graded with.
- **A body in free fall** does not keep it (H-C2b).

This confirms the record's U1 T3 finding (`rebuild_2026_10_22/U1_v3_dust_content/README.md` lines 97-123) now in time
and in both readings. It also confirms KSD1 ("SATELLITES LOSE IT") and MVS1 (G6 "CHANGED BY MOTION").

### What follows

- **Clusters:** no ordering of Pal 3, Pal 4 and Pal 14 comes out of the dynamics. The analytic lane's equilibrium
  ordering runs the wrong way (POST HOC).
- **Wide binaries:** with L* as adopted they read gamma = 1 + 2.0e-5, which is G2's FAILS as recorded. With the screen
  moved below 200 AU they read Newton beyond a few kAU, in both readings, so HSX's open door does not get the law at wide
  binaries.
- **Survivor:** there is none. So there is no seventeen-row table and no sealed Gaia DR5 number.
- **L\*:**
  - single-stream: REDUNDANT;
  - multi-stream: CONTRADICTED. The screen is still needed at the Sun, but its value no longer follows from G6.
- **Dwarfs:** WORSE in every reading.

### Standing conditions

This lane is information only:
- it moves no gate word and adopts nothing;
- the hosted rows keep their static grading, by Carl's decision 2026-12-05c, which this lane does not change;
- README, STANDING, the flagship and the website are untouched;
- kappa = 1/2, 5.41 and L* are FITTED;
- the footings are never pooled;
- the charge is cold dark energy, never a particle;
- nothing here says the data favour the framework.

## 1. The three lanes and where they differ

| quantity | MBF4 (analytic, Lean) | MBF5 (numerics) | MBF6 (blind numerics) |
|---|---|---|---|
| H-C1, host off | - | PASS (max delta f 5.4e-11) | - |
| H-C2, held at rest, start S-EFE | REPRODUCES-STATIC, exact (an identity for a body held by F = M_b g) | REPRODUCES (0.000) | REPRODUCES (4e-13 / 7e-12); stable under 0.15-cell jitter (4e-3) |
| H-C2, start S-ISO | - | Pal 4: 1.004 / 0.992 at 180 t_M, so REPRODUCES (the 60 t_M offset was slowness). Sun: 0.23 off, see section 2 | not run |
| H-C2b, wide binary 10 kAU, multi-stream (canonical / alt) | co-falling held state: share 0.97-0.99 with the screen moved | 0.237 / 0.202 (with the 0.3 r_M core; 0 core-free); r_s 4436 / 4035 AU | 0.225 / 0.231 (still drifting down); r_s 4.9 / 4.4 kAU |
| H-C2b, Pal 4 at r_h, multi-stream | 0.48 / 0.37 (r_t edge) | 0.000 / 0.000; r_s 1.5 pc | -0.002, after 80-90 Myr; r_s about 1 pc on its held core |
| wide binary, stream and fall, single-stream | 1e-27 to 2e-6 everywhere | 0.237 (canonical; the core's remnant). Alt: hold solve lost, NOT EVALUABLE | swept in 825 years (HJ); sticky bracket 0.124 / 0.111 |
| word, single-stream | STRIPPED, both footings | STRIPPED (NOT EVALUABLE for Pyxis and the alt wide binary) | stripped (wide binary, Pal 4) |
| word, multi-stream | WEAKENED (canonical, r_t edge) / STRIPPED | STRIPPED, both footings | stripped (wide binary, Pal 4) |

### MBF5 against MBF6 (frozen lines: f within 0.05, r_s within 15 per cent, the same word)

**Met:**
- H-C2;
- H-C2b for the wide binary: delta f 0.012 / 0.029; r_s 10 / 9 per cent;
- Pal 4's f (0.000 against -0.002);
- the words.

**Not met:**
- Pal 4's r_s (1.5 against about 1 pc);
- the single-stream remnant for the wide binary (0.237 against 0.166 without the stream, and about 0 with it).

**Term located.** In each unmet case the number is the charge left in the lane's own rigid held core:
- MBF5's f follows its core charge (section 6 of its RESULT);
- MBF6 says its remnant sits on its held core and is partly assumed.

**Words.** Equal. Nothing is averaged.

### MBF4 against the two time-dependent lanes (multi-stream)

The term is located. MBF4 builds a co-falling held state:
- inside a region D the charge obeys the isolated law, with Xi - phi = a.x;
- a dipole layer of charge at D's edge screens the host's grad Xi (MBF4 RESULT section 2, Lean `dielectric_consistency`,
  `lag_equals_R`);
- MBF4 takes this state to be reached at the first pericentre.

The two time-dependent solvers, one of them blind, start from the static state and let the body fall. They never reach
that state:
- MBF6 has the stars' pull on the lagging charge peak at 0.64 / 0.58 g_ext for Pal 4; the charge swings with the body for
  about 40 Myr, then leaves;
- MBF5 includes the charge's pull back on the stars (the "selfb" variant); Pal 4's acceleration dips to 26 per cent of
  g_ext, and it still ends at f = 0.000.

MBF4's own lag equals the region's radius exactly at its edge (`lag_equals_R`), so its equilibrium is marginal at best.
Its multi-stream shares are therefore the shares of a state the dynamics does not reach. They are kept as information
and not used for the word.

**Single-stream:** all three lanes agree.

## 2. H-C2 and the static truncation (verified as hard as a win)

### Is the static truncation the state a hosted body is in?

- **Held at rest: yes, exactly.**
  - MBF4 proves it: Xi = phi + C, v = 0 solves the system, given a non-gravitational force F = M_b g on the stars.
  - MBF5 and MBF6 reproduce it numerically from the static start.
  - MBF6 shows it is stable to small displacements.
- **Falling freely: no.** In the time-dependent runs the share is 0 at the clusters' r_h, and 0 core-free for point
  masses beyond a few kAU. The checks behind this:
  - two independent solvers, one blind;
  - both footings;
  - MBF5's three resolutions (delta f <= 0.016), a doubled box (<= 0.002), five core sizes, two back-reaction variants
    and mu_K = 0.1 per Mpc;
  - removing the pseudo-force gives f = 1.000;
  - the lead's reruns, section 6.

### The unverified exception

MBF5's H-C2 from the isolated start leaves the Sun 0.23 away from the static state. It is stable over three
resolutions, but:
- the box check failed to start;
- the blind lane did not run that start;
- Pal 4's identical-looking offset vanished at 180 t_M. In MBF5's isolated start, about 2000 M of isolated charge has to
  leave the box against 0.27 M held in the static state.

So this is **not** claimed as DIFFERS-FROM-STATIC. Its status is unverified, and slowness is the likely cause.

### What it means for the hosted rows

The rows were graded on the state of a body held at rest relative to the host's charge. No hosted body is held: stars,
binaries, clusters and dwarfs fall freely. The time-dependent answer differs from the static one by the whole extra pull
outside r_s. That is reported for Carl. By Carl's decision 2026-12-05c the hosted rows keep their static grading. This
lane changes no word.

## 3. Named systems (f_EFE at the graded radius after the state settles; canonical / alt)

| system | multi-stream (MBF5) | single-stream (MBF5 / MBF4) | r_s multi-stream (MBF5) | t_f | MBF4's co-falling share (information) |
|---|---|---|---|---|---|
| Sun, 10 kAU (bare law) | 0.240 / 0.197 (core upper bound; 0 core-free) | 0.240 (core) / 0 | 3622 / 3294 AU | 0.34-0.57 Myr | 0.97 (screen moved) |
| wide binary, 10 kAU (bare law) | 0.237 / 0.202 (core upper bound; MBF6 0.225 / 0.231) | core / swept in 825 yr | 4436 / 4035 AU | 0.38-0.5 Myr | 0.97-0.99 |
| Pal 3 | 0.000 | 0.000 / 2e-19 | 1.9 pc | 15-32 Myr | 0.16 / 0.13 |
| Pal 4 | 0.000 (MBF6 -0.002) | 0.000 / 9e-19 | 1.5 pc | 15-32 Myr | 0.48 / 0.37 |
| Pal 14 | 0.000 / 0.001 | 0.000 / 4e-23 | 3.1 / 3.0 pc | 15-32 Myr | 0 |
| Crater | 0.000 / 0.001 | 0.000 / 1e-19 | 1.8 pc | 15-32 Myr | 0.25 / 0.21 |
| Pyxis | -0.001 | NOT EVALUABLE in MBF5 (hold solve lost); 2e-19 in MBF4; sticky stripped | 1.8 pc | 15-32 Myr | 0.55 / 0.48 |
| Draco | 0.002 | 0.002 / 2e-15 | 32 pc | 76-82 Myr | 0.06 / 0.05 |
| Segue 1 | 0.031 / 0.032 | 0.03 / 2e-27 | 6.5 / 6.3 pc | 16-19 Myr | 0 |

The cluster, dwarf and Segue 1 rows have the L* screen as adopted. The point-mass rows were run on the bare law, which
is the open-door case.

Per-system word: STRIPPED in every cell where the static extra exceeds 10 per cent of Newton.

The perpendicular (circular-orbit) geometry was not run in any lane. Every run is a radial plunge, g_ext parallel to
w_rel. Tides at pericentre are in MBF4's orbit estimates only.

## 4. Grading (H5)

### H5a, wide binaries

- **Screen as adopted:** gamma = 1 + 2.0e-5 in every reading. That is **TENSION** (z 2.89, canonical) and **EXCLUDED**
  (z 3.23, alt), G2's FAILS as recorded.
- **Screen moved below 200 AU:**
  - multi-stream and single-stream in time: 1.088 / 1.090 at 10 kAU with MBF5's core, which is a core artefact. The
    core-free value is 1.000: TENSION (canonical), EXCLUDED (alt);
  - MBF4's CONSISTENT 1.156-1.177 / 1.185-1.220 rests on the co-falling state the dynamics does not reach, and on a
    scaling chosen after the numbers were seen (MBF4 DEPARTURES D2). It is not a prediction.
- **No survivor, so no DR5 number.**

### H5b, Solar System

- **Single-stream: NEWTON-WITHOUT-STABILISER.** The host's clock takes the Sun's charge beyond R_A = 0.034 AU (MBF4).
  MBF6's sweep time is 4 r / w.
- **Multi-stream: STABILISER-STILL-NEEDED.**
  - The charge inside r_s is held. MBF5 has f = 1.000 at 200-800 AU for 0.12 Myr, until its hold solve was lost.
  - MBF4 has extra/Newton = 6.3e-4 at 200 AU against the 2.3e-5 line.
  - Park's Q2 was not computed in time.

### H5c, clusters

**DOES-NOT-ORDER** in every reading and footing, POST HOC:
- **In time:** all five read 0.000 at r_h.
- **MBF4's equilibrium (information):** Pal 14 0 < Pal 3 0.16 < Crater 0.25 < Pal 4 0.48 < Pyxis 0.55 (canonical). Pal 4
  keeps more than Pal 3, the reverse of what is needed.
- **The swept-charge ratio over 10 Gyr** (MBF4 table 4c): Pyxis 11 < Crater 29 < Pal 4 33 < Pal 3 46 < Pal 14 1272.
  Pal 3 is swept more than Pal 4, again the reverse.

No key the theory's own dynamics supplies puts Pal 3 on the law and Pal 4 and Pal 14 off it. This is the first
orbit-history ordering on record, and HSX5's external-field result stands.

### H5d, dwarfs

**WORSE** in every reading:
- MBF4: multi-stream +0.275 to +0.331 dex; single-stream +0.49 / +0.51 dex. The record's class misfit is 0.120 / 0.100
  dex (KSD1 / RB2).
- In time the multi-stream reading also strips Draco (0.002), so the single-stream size applies.
- MBF5's information: Draco -0.43 dex, Segue 1 -0.23 dex.

### H5e, L*

- **Single-stream: REDUNDANT.** Newton at the planets and at the clusters with no screen. The count falls to 2 (kappa
  and 5.41). The price is Newtonian wide binaries (G2 stays FAILS) and worse dwarfs.
- **Multi-stream: CONTRADICTED.** G1 and G3 still need a screen, because the Sun's inner charge is held. But the
  clusters' excess that fixed L* (D10, G6) is gone in time, as MVS1 found, so its value of 21.68 / 22.85 pc no longer
  follows from any row. The count stays 3, with L* unanchored.
- MBF4's NEEDED came from its co-falling cluster shares.

### H5f

**No survivor.**

## 5. Rows (no gate word moves)

The card:
- canonical: 9 PASS / 4 FAILS / 4 NOT DECIDED;
- alt: 9 / 5 / 3, after Carl's decision of 2026-12-22 (`../MGR1_milky_way_gate_rescore/CARLS_DECISION_2026-12-22_G12_ALT_FAILS.md`
  lines 7-8).

The constant-velocity `RESULT.md` printed 10 / 4 / 3 and is corrected forward in this commit.

| row | effect of the hosted solution |
|---|---|
| G2 (FAILS), G15 (NOT DECIDED) | Not rescued. With the screen moved, Newton beyond a few kAU in both readings. With the screen as adopted, unchanged |
| G6 (PASS) | Still passes on Newton (D10: "No finite L★ beats Newton"), but the L* floor no longer follows from it. MVS1's finding, now in time and in both readings |
| G1, G3 (PASS) | Multi-stream: a screen or stabiliser is still needed. Single-stream: Newton without one. Either way the passes stand. In the multi-stream reading L* is unanchored |
| G12 | The Milky Way is the host, not hosted: unchanged. MBF4's star fall rate of 0.79-0.82 g belongs to the unreached co-falling state, so it is not carried |
| G13a members, G10 group members | Hosted. Not computed; the same mechanism applies |
| dwarfs (KSD1 / RB2) | Worse |

## 6. Assembly, stated plainly (asked for in the brief)

The constant-velocity result, that the law survives for a body that carries its charge, holds only for a body that has
already gathered its charge. Cosmic infall alone supplies under 1 per cent of it in 10 Gyr:
- MBF1: ratio 0.002-0.008;
- MBF3: f <= 0.004 at 230 km/s; at rest f(10 kpc) of about 0.11 by 10 Gyr at most.

So survival for moving bodies rests on the assembly that row G0b marks as postulated, and G0b FAILS on the card. That
is not a new fail, but it should not be read as more than it is.

The hosted lanes add one point: inside a host, even a body that has gathered its charge does not keep it while falling
freely.

## 7. Lead's checks

**MBF4**
- `mbf4_equations.py` and `mbf4_estimates.py` rerun: exit 0. Their mutants exit 1. The outputs are byte-identical.
- `MBF4.lean` recompiled: 18 theorems, exit 0, no sorryAx; the axioms are propext, Classical.choice and Quot.sound.
- `MBF4_MUTATE.lean`: 15 errors, exit 1.
- Process: MBF4's hand-back named another session's commit as its result. Its RESULT commit is 3ef110ea48.

**MBF5**
- `mbf5_controls.py` rerun: 2 / 3 checks pass, as committed. The third check, the pre-set mu_K line, fails as recorded
  in its DEPARTURES 14.
- The mutant gives 1 / 3. The outputs are identical.
- The Pal 4 free-fall run (alt, multi-stream, 60 t_M) rerun from scratch: max abs(delta f) = 0 at every graded radius
  and direction.

**MBF6**
- The Pal 4 free-fall run (canonical, multi-stream, main) rerun from scratch is identical apart from wall times
  (f_EFE 0.5486 at the end of the main window; its long run reaches -0.0017).
- The wide-binary mutant rerun diverged from the committed file only in the fourth decimal at t = 0.05 (1.2357 against
  1.2355). It was then stopped by the lead, and the committed files were restored. It breaks the held state, as
  intended.

The committed outputs touched by reruns were restored with `git checkout`.

## 8. Departures and process notes

- **Machine load.** Other sessions kept the load at 30-70. The lanes stayed within their caps: MBF5 at most 6 workers,
  MBF6 at most 3, MBF4 at most 2.
- **Not run:**
  - the perpendicular geometry (all lanes);
  - P9;
  - MBF5's alt-footing checks;
  - MBF6's isolated starts for the wide binary and Pal 4 alt;
  - MBF6's Lean (MBF4 carries the Lean for the analytic step);
  - Park's Q2.
- **MBF6** caught and redid a wrong Plummer scale for Pal 4 before any number was kept (its DEPARTURES 17).
- **MBF5** discarded a back-reaction variant that gave a static body a self-pull, against the Bekenstein-Milgrom momentum
  theorem (its DEPARTURES 21).

## 9. Commits (local; origin ids after the replay are in the hand-over note)

| what | local |
|---|---|
| Carl's decision, hosted (alone) | 229fb727c9 |
| hosted addendum, frozen (alone) | 617857e75a |
| MBF4 CANDIDATES / scripts and Lean / RESULT | beace98307 / be88126340 / 3ef110ea48 |
| MBF5 CANDIDATES / RESULT | 5d97869769 / 68e46805ca |
| MBF6 CANDIDATES / RESULT | 32bc688a2d / 054df8d7e6 |
| this synthesis and the card correction in `RESULT.md` | (this commit) |
