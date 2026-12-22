# MBF7 RESULT: hosted bodies on circular orbits, open numerics (3-D, co-rotating frame)

Information only. Nothing is adopted and no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. The two footings
(canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2) were run separately and are never pooled. The clock's charge is cold
dark energy, a gravitating field component, never a particle. Nothing here says the data favour the framework.
Frozen lines: `../FROZEN_CRITERIA_CIRCULAR_ADDENDUM.md` (C4, C5), applied as written. Set-up: `CANDIDATES.md`
(committed alone first, 1ea076e3f1). Departures: `DEPARTURES.md`. Numbers: `mbf7_aggregate.out`, `F_TABLE.tsv`,
`mbf7_systems.out`, `runs/*.json`. Lean: `MBF7.lean` / `compile.txt`, `MBF7_MUTATE.lean` / `compile_MUTATE.txt`.

## 1. Words (C5), per reading and footing

Physical rate (Omega = sqrt(g_ext / R_GC)), S-EFE start, mu_K = 0, P, C and K on, T off. Every named system has a
static extra pull above 10 per cent of Newton at its graded radii (0.20-0.47 for the wide binary, 4.7-6.9 for Pal 4,
Pal 3 and Draco), so all four count.

| reading | canonical | alt |
|---|---|---|
| multi-stream (MS): effect (ii), the turning push | **CIRCULAR-STRIPPED** (4 of 4) | **CIRCULAR-STRIPPED** (4 of 4) |
| single-stream (SS), effect (ii) (the same computation as MS with the stream off) | STRIPPED, 4 of 4 | STRIPPED, 4 of 4 |
| single-stream (SS), both effects (the host's charge streaming past at w) | STRIPPED: Pal 3, Draco. Hold solve lost, f_EFE still >= 0.5 at a graded radius: wide binary (0.86 t_M), Pal 4 (3.87 t_M) | STRIPPED: Pal 4, Pal 3, Draco. Hold solve lost: wide binary (0.90 t_M) |
| SS lane word | **NOT EVALUABLE**: SS with both effects for the wide binary and Pal 4 (hold solve lost on the production grid) | **NOT EVALUABLE**: SS with both effects for the wide binary (hold solve lost) |
| SS, both effects: post hoc solver checks (information, section 4) | Pal 4 recovers and strips (MBF5's Newton as retry; nphi 16); the wide binary still loses the hold solve | the wide binary still loses the hold solve |
| SPLIT-BY-READING | no: no run of either reading keeps the law (no KEPT, no PARTIAL anywhere) | no, the same |

## 2. Physical rate, effect (ii): the share left, against the plunge

f_EFE is the direction-averaged share Q(<r) / Q_EFE(<r) at the end of the run. "Plunge" is MBF5's stored effect (ii)
MS run at the same time; "own" is this lane's rotation-off run on the same 3-D grid (C-C1, nphi 8; wide binary and Pal 4,
canonical). The largest difference over the history is taken at every time both runs printed.

| system | footing | graded r | f_EFE circular | f_EFE plunge (MBF5) | largest abs(circular - plunge) over the history: MBF5 / own | (Omega t_f)^2 | settled | t_f (C5) | run | word |
|---|---|---|---|---|---|---|---|---|---|---|
| wide binary | canonical | 5 / 10 / 20 kAU | 0.4104 / 0.2370 / 0.2354 | 0.4106 / 0.2371 / 0.2355 | 0.0024 / 0.00021 | 1.8e-4 | yes | 2.0 / 1.5 / 2.0 t_M | 20 t_M | STRIPPED |
| wide binary | alt | 5 / 10 / 20 kAU | 0.3619 / 0.2019 / 0.1949 | 0.3620 / 0.2019 / 0.1950 | 0.0034 / - | 1.3e-4 | yes | 1.75 / 1.5 / 2.25 | 20 | STRIPPED |
| Pal 4 | canonical | r_h / 2 r_h | 0.0004 / 0.0017 | 0.0004 / 0.0017 | 0.0038 / 0.00009 | 2.0e-3 | gone | 11 / 13 | 36 (gone) | STRIPPED |
| Pal 4 | alt | r_h / 2 r_h | 0.0006 / 0.0020 | 0.0006 / 0.0021 | 0.0039 / - | 2.4e-3 | gone | 12 / 14 | 38 (gone) | STRIPPED |
| Pal 3 | canonical | r_h / 2 r_h | 0.0006 / 0.0017 | 0.0006 / 0.0018 | 0.0033 / - | 3.0e-3 | gone | 11 / 13 | 37 (gone) | STRIPPED |
| Pal 3 | alt | r_h / 2 r_h | 0.0008 / 0.0022 | 0.0008 / 0.0023 | 0.0034 / - | 2.9e-3 | gone | 12 / 14 | 39 (gone) | STRIPPED |
| Draco | canonical | r_h | 0.0030 | 0.0033 | 0.0028 / - | 2.9e-2 | gone | 13 | 39 (gone) | STRIPPED |
| Draco | alt | r_h | 0.0028 | 0.0031 | 0.0027 / - | 2.8e-2 | gone | 15 | 44 (gone) | STRIPPED |

(Omega t_f)^2 uses MBF5's settle time at the graded radius. "gone": f_EFE < 0.05 at every graded radius and settled,
the automatic stop of C5 (shorter than 5 plunge t_f is allowed then). The wide binary's runs were 20 t_M = 10 (canonical)
and 6.7 (alt) plunge t_f; its share is the rigid core's own held charge (MBF5 DEPARTURES 5), an upper bound, as in the
plunge. The plunge's own t_f (C5), used for the boost periods, is 2 t_M (wide binary) and 12 t_M (Pal 4) as read from
MBF5's series, printed every 1 or 2 t_M; this lane prints every 0.25 or 1 t_M, so 11 here and 12 there are the same
crossing. The sides: Draco canonical at the end, +y 0.009 against -y 0.003 (the Coriolis term); all others within 0.005
of each other.

## 3. Why the turning push changes nothing at the physical rate

- The push turns by Omega t over the whole run: 0.057-0.066 rad for the wide binary (20 t_M), 0.07-0.09 rad for the
  clusters, 0.25-0.26 rad for Draco. The charge leaves on the plunge's time-scale t_f, over which the push turns by
  Omega t_f = 0.006-0.17 (C1(c), certified in Lean).
- f is even in Omega (C1(c)); so the circular share differs from the plunge's at O((Omega t_f)^2). Measured against the
  lane's own rotation-off run on the same grid, the largest difference over the whole history is 2.1e-4 (wide binary,
  5 kAU, at 20 t_M) and 8.7e-5 (Pal 4, r_h): of the order of (Omega t_f)^2 (1.8e-4 and 2.0e-3) or below. Against MBF5's
  stored plunge the largest difference is 0.0024-0.0039, the size of C-C1's own difference between the two codes
  (MBF5's push in potential form against this lane's analytic push and 3-D transport), not a rotation effect.
- Nothing bounds the charge to the body: a free element moves away monotonically (C1(a), d(s^2)/dtheta >= 0, Lean), the
  rigid shift meets no restoring force (C1(b)), and no internal resonance is near (sqrt(r / R0) = 0.0017-0.056, Lean).

## 4. The host's charge streaming past at w

Multi-stream with the stream (wide binary, canonical, 1 t_M; the stream is a separate fluid that passes through): the
body's share differs from effect (ii) alone by at most 0.0054 at the times both printed (+0.0051 / +0.0054 / +0.0022
at 5 / 10 / 20 kAU at 1 t_M, where the shares were 0.71 / 0.63 / 0.87 and still falling as in effect (ii)). In the
plunge the stream's share was below 4e-4; the circular geometry, with the stream across the push, raises it but leaves
it small. This run checks the MS word; it is not graded on its own (DEPARTURES 6).

Single-stream, where the hold solve is lost:

- In SS the host's charge and the body's are one fluid. Where the hold solve survives, the sweep strips faster than the
  push alone: Pal 3, Draco (both footings) and Pal 4 alt reach f_EFE <= 0.0017 by 12 t_M, with t_f (C5) 4-5.5 t_M
  against 11-15 with the push alone.
- Three production runs lost the hold solve during the sweep, with f_EFE still >= 0.5 at a graded radius, so they are
  NOT EVALUABLE by the frozen rule:
  - wide binary canonical at 0.86 t_M: f_EFE 0.579 / 0.493 / 0.661 at 5 / 10 / 20 kAU (0.85 t_M); MBF5's plunge with
    the stream along the push had already reached 0.410 / 0.237 / 0.235 by then;
  - wide binary alt at 0.90 t_M: 0.582 / 0.498 / 0.646 (MBF5's plunge lost the hold solve here too, at 0.74 t_M);
  - Pal 4 canonical at 3.87 t_M: 1.195 / 1.020 at r_h / 2 r_h (3.5 t_M), the swept charge piled up (MBF5's plunge was
    at 1.424 / 1.105 at the same time and then stripped).
- Checks of the Pal 4 canonical loss (information only):
  - 200 hold iterations in place of 25: lost at the same time with the same residual (5.43e-6), so it is not the
    iteration count;
  - the monopole flux needed (0.215 a0 at 1.8 r_M) plus the host's share (0.084 a0) stays below the cap a0, so unlike
    MBF5's diagnosis the cap is not passed in the monopole; the failure is local or a limit of the grid;
  - at nphi = 16 the same run did not lose the hold solve: f_EFE 1.28 / 0.99 at 3.5 t_M (nphi 8: 1.19 / 1.02), then the
    swept charge left at once, -0.0001 / 0.547 at 4 t_M and -0.0001 / 0.0002 at 4.5 and 5 t_M (stopped there by hand;
    printed history in `stopped_logs/`, no JSON). At the finer grid the run strips like the others;
  - the same run on the production grid with a retry where the hold solve fails (`--retry 1`: MBF5's plain Newton
    from the last step's solution, 50 iterations; identical to the graded run until the first failure) recovers at
    3.87 t_M and strips: 0.861 / 0.847 at 4 t_M, -0.0001 / 0.0002 at 5 t_M, -0.0002 / 0.0002 at 12 t_M (settled;
    t_f (C5) 4.5 at both radii; one retry, recovered).
  The Pal 4 loss is therefore this code's solver path (chord, then Newton steps solved by GMRES, then Newton from
  where GMRES stopped; CANDIDATES section 2), not the state. The same path lost the hold solve in the nphi = 1 C-C1
  run of the wide binary, canonical, SS with the stream, at 0.70 t_M, where MBF5 went on; with the retry that run
  reaches 1.5 t_M and matches MBF5's stored run over the whole history to 0.0003 (end 0.4104 / 0.2370 / 0.2354).
- Checks of the wide-binary losses: the retry with MBF5's Newton fails at the same moment on both footings (residual
  4.3e-6 canonical, 4.8e-6 alt, against the 1e-6 line). The monopole flux needed at 0.34 r_M is 0.78 (canonical) and
  0.80 (alt) a0, with the host's own 0.66 and 0.61 a0 beside it: together beyond the cap a0, which is what MBF5 named
  as the cause of its reflecting-core losses (MBF5 RESULT section 4). MBF5's own pass-core plunge of the wide binary
  alt with the stream also lost the hold solve, at 0.74 t_M (this code loses it at the same time). So for the wide
  binary the state may have no Xi of the exact law, or the grid may be too coarse there; the two were not told apart
  (no nphi = 16 rerun: about 2 hours each at this load). At the loss the shares were falling by about 0.7 per t_M
  at 5 kAU, and were close to MBF5's plunge with the stream against the push at the same time (0.592 / 0.520 / 0.699,
  canonical; that run stripped to 0.410 / 0.237 / 0.237 by 4 t_M).
- Effect on the words. By the frozen rule the production losses stand: SS is NOT EVALUABLE on both footings. The wide
  binary alone keeps both SS lane words at NOT EVALUABLE whatever is made of the Pal 4 checks; if the post hoc solver
  check were adopted for Pal 4, its both-effects word would read STRIPPED, and SS canonical would still be NOT
  EVALUABLE because of the wide binary. No run of either reading, on either footing, keeps the law: every run that
  ended normally is STRIPPED, and the three that lost the hold solve were losing charge when they stopped.

## 5. Controls

| control | line | result |
|---|---|---|
| C-C3 held at rest (push, rotation and stream off), nphi 8 | max abs(f - 1) <= 0.05, REPRODUCES-STATIC | wide binary 10 t_M and Pal 4 40 t_M, both footings: 0 (to the stored 6 digits): **PASS** |
| mutation twin (MBF7_MUTATE=1: +grad Xi dropped) | must FAIL C-C3 | wide binary canonical: hold solve lost at 0.075 t_M; Pal 4 canonical: max abs(f - 1) = 0.168 at 2.5 t_M, then hold solve lost: **fails as required** |
| C-C1 rotation off, nphi 1 (16 runs: four systems, two footings, MS and SS) | f_EFE within 0.05 of MBF5's plunge at the graded radii and the same word | largest difference at the end 0.0002; over the whole history 0.0006-0.0023 (MS) and 0.0003-0.0010 (SS): **PASS, 16 of 16** |
| C-C1 rotation off, nphi 8 (wide binary, Pal 4, canonical, MS) | the same | 0.0000 at the end; 0.0024 and 0.0038 over the history: **PASS** |
| C-C2 push off at the physical rate (C and K on) | max abs(f - 1) <= 0.02 | wide binary 8.2e-4 (6 t_M), Pal 4 8.0e-4 (40 t_M), Draco 2.1e-3 (40 t_M): **PASS** |
| C-C4 mirror, Omega -> -Omega | the same direction-averaged f to 1e-3 at equal times | physical rate (wide binary canonical MS, 6 t_M): 0 to the stored 6 digits, while the sides differ (f_+y 0.72117 against 0.72174 at 5 kAU, 1 t_M) and swap exactly: **PASS**; boost N = 6 (Omega_b 0.524, 12 t_M = one P_b): 0 to the stored 6 digits, sides swap exactly: **PASS** |

Two notes. (a) The nphi 1 C-C1 run of the wide binary, canonical, SS with the stream, lost the hold solve at 0.70 t_M,
where MBF5's run went on; it passes the line at that time (0.0002) and with the same word, but see section 4: the loss
was this code's solver path, not the state. (b) The 3-D carrier passed its own kinematic tests before any graded run
(DEPARTURES 1).

## 6. Convergence (canonical, MS, physical rate)

Line: abs(delta f) <= 0.03 against production at the compared radius (10 kAU; Pal 4's r_h), at the end of the shorter
run; the largest difference over the history at that radius is given too.

| run | compared at | delta f at the compared radius (other radii) | largest over the history | line |
|---|---|---|---|---|
| wide binary, nphi 16 | 6 t_M | +0.0000 (+0.0000 / +0.0000) | 0.0010 (1.75 t_M) | PASS |
| wide binary, lo (dln r 0.08, 32 theta) | 6 t_M | -0.0100 (+0.0064 at 5 kAU, -0.0092 at 20 kAU) | 0.0159 (2.25 t_M) | PASS |
| wide binary, box r_out 4000 r_M | 6 t_M | -0.0007 (+0.0009 / -0.0004) | 0.0008 (3.75 t_M) | PASS |
| Pal 4, nphi 16 | 36 t_M (gone) | +0.0000 (+0.0000 at 2 r_h) | 0.0008 (11 t_M) | PASS |
| Pal 4, lo | not run: at this load it reached no full t_M in 35 minutes (two tries, about 6 minutes of CPU in all; DEPARTURES 6) | | | |

Pal 4's radial-polar resolution is therefore not checked here; its angular one is, and the wide binary's radial-polar
check (the larger difference, 0.010 at the end and 0.016 during the strip) passes.

## 7. Boost scan (information only)

The push turns once every P_b = N t_f,plunge, faster than the physical rate (N = 6: 158 times the physical rate for the
wide binary, 42 times for Pal 4). Omega_b / omega(r) compares the turning rate with the body's own orbital rate at the
graded radius.

| system | N | Omega_b (per t_M) | P_b (t_M) | R0_b / r | run | f_EFE at the end | plunge (MBF5), same time | Omega_b / omega(r) |
|---|---|---|---|---|---|---|---|---|
| wide binary (5 / 10 / 20 kAU) | 6 | 0.524 | 12 | 6.8 (10 kAU) | 20.25 t_M = 1.69 P_b (wall cap), settled | 0.4104 / 0.2370 / 0.2353 | 0.4106 / 0.2371 / 0.2355 | 0.18 / 0.47 / 1.3 |
| wide binary | 2 | 1.571 | 4 | 0.75 | 5.5 t_M = 1.4 P_b (stopped by hand; printed history only) | 0.4104 / 0.2365 / 0.2408 | 0.4106 / 0.2371 / 0.2355 | 0.52 / 1.4 / 3.9 |
| Pal 4 (r_h / 2 r_h) | 20 | 0.0262 | 240 | 40 | 33 t_M = 0.14 P_b, gone and settled | 0.0005 / 0.0021 | 0.0007 / 0.0027 | 0.11 / 0.19 |
| Pal 4 | 6 | 0.0873 | 72 | 3.6 | 32 t_M = 0.44 P_b, gone and settled | -0.0000 / 0.0005 | 0.0009 / 0.0031 | 0.37 / 0.65 |
| Pal 4 | 2 | 0.262 | 24 | 0.40 | 31 t_M = 1.29 P_b (wall cap), not settled | 0.644 / 0.508 (lowest 0.209 / 0.440 at 20 t_M) | 0.0011 / 0.0037 | 1.1 / 2.0 |

omega(r) = sqrt(g_static(r) / r), the body's own orbital rate at r. The wide binary at N = 20 was not run (DEPARTURES 6).

- Where the push turns slowly against the body's own orbits (Omega_b / omega(r) up to 0.65 at the graded radii), the
  share is the plunge's: the wide binary keeps its rigid core's floor, Pal 4 is gone.
- At Pal 4 with N = 2 (Omega_b / omega = 1.1 at r_h, 2.0 at 2 r_h) the charge first drains (0.21 / 0.44 at 20 t_M) and
  then comes back (0.64 / 0.51 at 31 t_M, still rising at r_h when the wall cap stopped the run): a push that turns
  faster than the body's own orbits no longer strips. The wide binary at N = 2 showed no return within 1.4 P_b beyond a
  swing of 0.02 at 20 kAU. These runs are no model of a real orbit: at N = 2 the centrifugal term Omega_b^2 r (0.23 at
  Pal 4's r_h) is larger than the push itself (0.092), and the host's tidal term is not carried.
- The physical rates sit far below the return: Omega / omega(r) = 0.0011 / 0.0029 / 0.0083 for the wide binary at
  5 / 10 / 20 kAU and 0.0088 / 0.015 for Pal 4 at r_h / 2 r_h (the boost runs' Omega_b / omega scaled by
  Omega / Omega_b).

## 8. Lean

`MBF7.lean` compiles against the pinned Mathlib (`compile.txt`, exit 0; every theorem rests on propext,
Classical.choice and Quot.sound; no sorry):
- `circ_push_radius`: g = Omega^2 R0 with Omega /= 0 gives g / Omega^2 = R0;
- `s2_hasDerivAt`, `s2_deriv_nonneg`, `s2_monotoneOn`, `s2_pos`: a free element's separation in units of R0,
  s(theta)^2 = (1 - cos theta)^2 + (theta - sin theta)^2, has derivative 2 theta (1 - cos theta) >= 0 and grows on
  [0, infinity) (C1(a));
- generated brackets for each of the eight system-footings: Omega t_f (C5 and settle) below 1/5, and sqrt(r / R0)
  (0.0024 wide binary to 0.056 Draco), from the printed inputs (`mbf7_lean_inputs.py`).

`MBF7_MUTATE.lean` (g / Omega^2 = 2 R0, derivative 2 theta (1 + cos theta), Draco's Omega times 26 below 1/10) fails
with three errors, as required (`compile_MUTATE.txt`, exit 1). Lean certifies the steps from the stated premises, not
the premises.

## 9. Not run

- the core scan of the wide binary (r_in 0.15 and 0.1 r_M), the last item of CANDIDATES' list;
- Pal 4's radial-polar convergence run ("lo"), stopped by hand twice before it reached 1 t_M;
- the boost scan's wide binary at N = 20, and the boost runs to 3 P_b (stopped by the wall cap or by hand, DEPARTURES 6);
- nphi = 16 reruns of the wide binary's SS runs with both effects (the losses there are not told apart from a grid
  limit);
- the host's tidal term T (not carried, as CANDIDATES said; at the physical rate it is of order Omega^2 r, which is
  r / R0 = 3e-6 (wide binary, 5 kAU) to 3e-3 (Draco) of the push at the graded radii; it matters only in the boost
  runs);
- every run starts from the S-EFE state with mu_K = 0, as MBF5's plunge; no other start was tried.

## 10. Reading

- HOSTED-LAW-STRIPPED holds for circular orbits in the multi-stream reading on both footings: every system strips
  exactly as in the plunge (largest difference over the history 2e-4 against the same code with the rotation off).
  At the physical rate the push turns by 0.006-0.17 rad while the charge leaves, and the share is even in Omega, so
  the circular orbit is the plunge to second order in Omega t_f. This is what C1 of the addendum expected.
- In the single-stream reading the frozen word is NOT EVALUABLE on both footings, carried by the wide binary, whose run
  with the host's charge streaming past loses the hold solve before 1 t_M (with the shares at 0.49-0.66 and falling).
  Every single-stream run that reached its end is STRIPPED, and the Pal 4 loss turned out to be this code's solver
  path. Nothing in the single-stream runs points to a kept charge.
- The only kept charge found is outside the physical range: a push turning faster than the body's own orbits
  (Pal 4 at N = 2: Omega_b / omega(r_h) = 1.1, about 130 times the physical 0.0088) lets the drained charge come back.
  The hosted bodies here turn about 70 to 900 times too slowly for that at their graded radii.
- So the circular orbit does not overturn HOSTED-LAW-STRIPPED where it can be evaluated; the reading it leaves open is
  the single-stream wide binary with the stream, where the exact law's hold may have no solution. Information only;
  no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
