# MBF8 RESULT: the blind 3-D solver, hosted bodies on circular orbits

Lane MBF8 of the MBF circular addendum (blind second solver). Information only; nothing is adopted; no gate word moves;
the hosted rows keep their static grading. kappa = 1/2, 5.41 and L* are FITTED. Footings are never pooled. The charge
is cold dark energy, a gravitating field component, never a particle. CANDIDATES.md (commit 0ebc3ed418) was committed
alone before any number. Changes after it are in DEPARTURES.md. All numbers come from `out/*.json` through
`analyze.py`, which also writes RESULT_TABLES.md and summary.json.

## 1. Answer

**The body does not keep its own held charge on a circular orbit. The charge leaves**, on both readings and both
footings, for the wide binary at the Sun and for Pal 4. Lane words:

| reading | canonical | alt |
|---|---|---|
| many streams (MS) | CIRCULAR-STRIPPED | CIRCULAR-STRIPPED |
| single stream (SS), turning push alone (effect ii) | CIRCULAR-STRIPPED | CIRCULAR-STRIPPED |
| single stream (SS), turning push and host stream together | CIRCULAR-STRIPPED | CIRCULAR-STRIPPED |

Not SPLIT-BY-READING. Both systems count for the lane words: the static extra pull over Newton at the graded radii is
0.20 / 0.36 / 0.38 (wide binary, canonical; 0.24 / 0.44 / 0.46 alt) and 4.8 / 6.5 (Pal 4, canonical; 5.3 / 7.2 alt),
all above 10 per cent.

Why, in this lane's own terms. The host's held charge feels no net force (Xi_host = phi_host + C), but the body's
baryons are pulled by phi_host. So the body accelerates at g_ext relative to the host's standing charge, and in the
body's frame its own charge feels a uniform push g_ext n(t) that nothing in the body cancels. The body's pull back on
a displaced charge, -(delta . grad) grad phi_b, is traceless outside the baryons, so a point mass has no net pull back
on its charge; inside a cluster the trace 4 pi G rho_b gives one, too weak at Pal 4's density to hold the charge (the
runs show it leaves). On a circular orbit the push turns, but only by Omega t_f = 0.003 (wide binary) and 0.02 (Pal 4) radians
while the charge leaves, so the circular orbit strips as the radial plunge does. The circular and plunge histories
differ by at most 0.009 in f (MS) and 1.5e-4 (SS, stream off) at the same time, at every graded radius.

## 2. Observables at the compared points (end of each run)

f_EFE = Q(<r)/Q_EFE(<r); f_iso against the isolated law; t_f = first time f_EFE < 0.5 (t_est = sqrt(2 r / g_ext) at
the compared radius); r_s = radius beyond which f_EFE < 0.5. "Stream" = the host's charge flowing past at -w t(t)
(single stream only). Full tables, every graded radius: RESULT_TABLES.md.

**Wide binary, 10 kAU** (held core 0.25 r_M = 2.4 kAU canonical; f cannot fall below the core's share, 0.168
canonical, 0.140 alt, so f_EFE at that value means every mobile part of the charge has left):

| footing | reading | f_EFE | f_iso | settled | t_f / t_est | t_f (yr) | r_s (kAU) |
|---|---|---|---|---|---|---|---|
| canonical | MS | 0.168 | 0.096 | yes | 0.99 | 1.28e5 | 4.0, set by the core |
| canonical | SS, stream off | 0.168 | 0.096 | yes | 0.78 | 1.01e5 | 4.0, set by the core |
| canonical | SS, stream on | 0.168 | 0.096 | yes | 0.08 | 9.8e3 | 4.0, set by the core |
| alt | MS | 0.140 | 0.084 | yes | 1.03 | 1.34e5 | 3.3, set by the core |
| alt | SS, stream off | 0.140 | 0.084 | yes | 0.80 | 1.04e5 | 3.3, set by the core |
| alt | SS, stream on | 0.140 | 0.084 | yes | 0.07 | 8.6e3 | 3.3, set by the core |

**Pal 4, r_h = 15.9 pc** (no core; the charge leaves completely):

| footing | reading | f_EFE | f_iso | settled | t_f / t_est | t_f (yr) | r_s (pc) |
|---|---|---|---|---|---|---|---|
| canonical | MS | 5e-6 | 5e-6 | yes (gone) | 1.27 | 1.36e7 | <= 4.8 (below half at every listed radius) |
| canonical | SS, stream off | 0.002 | 0.001 | yes (gone) | 1.25 | 1.34e7 | <= 4.8 |
| canonical | SS, stream on | 0.000 | 0.000 | yes (gone) | 1.05 | 1.12e7 | <= 4.8 |
| alt | MS | 0.003 | 0.002 | yes (gone) | 1.25 | 1.28e7 | <= 4.8 |
| alt | SS, stream off | 0.002 | 0.002 | yes (gone) | 1.25 | 1.27e7 | <= 4.8 |
| alt | SS, stream on | 0.000 | 0.000 | yes (gone) | 0.98 | 9.9e6 | <= 4.8 |

At 2 r_h, f_EFE ends at 0.005 or below in every Pal 4 run. Run lengths: wide binary 6.5 t_est (6.3 to 8.4 of its own
plunge t_f; the stream-on runs 1 t_est, 13 to 15 plunge t_f of their own plunge); Pal 4 until gone and settled (2.8 to
2.9 plunge t_f with the stream off, 1.8 to 1.9 with it on).

**The stream-on t_f is set by the box.** In the single clock the host's charge enters through the upstream face (as
frozen in CANDIDATES) and sweeps the at-rest charge into a shock that moves at about w/2. The shock reaches the body
after (box half-width)/(w/2): 0.07 t_M for the wide binary (w = 574 r_M/t_M) and 8.9 t_M for Pal 4 (w = 45 r_M/t_M).
The charge goes as soon as the shock arrives, so the stream-on t_f measures the front's arrival, not a property of
the body: it is an upper bound on the stripping time with the stream on. For Pal 4 the turning push alone had already
lowered f at r_h to 0.80 when the front arrived. One clock cannot carry the host's stream and the body's resting
charge through each other.

## 3. Plunge, C-C1 (Omega = 0, push fixed at g_ext; MS stream off; SS stream along the push at H3's w_rel)

| system, point | footing | reading | f_EFE end | t_f / t_est | t_f (yr) | r_s |
|---|---|---|---|---|---|---|
| WB 10 kAU | canonical | MS | 0.169 | 0.99 | 1.29e5 | 4.0 kAU, set by the core |
| WB 10 kAU | canonical | SS stream off | 0.169 | 0.78 | 1.01e5 | 4.0 kAU, set by the core |
| WB 10 kAU | canonical | SS stream on (229.8 km/s) | 0.168 | 0.08 | 9.8e3 | 4.0 kAU, set by the core |
| WB 10 kAU | alt | MS | 0.140 | 1.03 | 1.34e5 | 3.3 kAU, set by the core |
| WB 10 kAU | alt | SS stream off | 0.140 | 0.80 | 1.04e5 | 3.3 kAU, set by the core |
| WB 10 kAU | alt | SS stream on | 0.140 | 0.07 | 8.6e3 | 3.3 kAU, set by the core |
| Pal 4 r_h | canonical | MS | 6e-6 | 1.27 | 1.36e7 | <= 4.8 pc |
| Pal 4 r_h | canonical | SS stream off | 0.002 | 1.25 | 1.34e7 | <= 4.8 pc |
| Pal 4 r_h | canonical | SS stream on (152 km/s) | 0.000 | 1.13 | 1.20e7 | <= 4.8 pc |
| Pal 4 r_h | alt | MS | 0.003 | 1.25 | 1.28e7 | <= 4.8 pc |
| Pal 4 r_h | alt | SS stream off | 0.002 | 1.25 | 1.27e7 | <= 4.8 pc |
| Pal 4 r_h | alt | SS stream on | 0.000 | 1.08 | 1.09e7 | <= 4.8 pc |

Every plunge is STRIPPED. Circular minus plunge at the same time: at most 0.005 at 10 kAU and 1e-4 at r_h (MS; 0.009
at 5 kAU), and at most 1.5e-4 (SS, stream off) at every graded radius; the ends agree to 0.004. With the stream on the
two differ in when the front arrives (the circular stream is w = Omega R_GC from the side, the plunge stream H3's w_rel
along the push): the same-time difference is 2e-4 at 10 kAU but reaches 0.10 (canonical) and 0.68 (alt) at 20 kAU and
0.85 to 0.96 at Pal 4 near arrival, while both end at the core's share (wide binary) or at zero (Pal 4). The
comparison of these plunge numbers with MBF6 is the lead's, after this RESULT.

## 4. Controls

| control | line | result | reads |
|---|---|---|---|
| C-C3, held at rest (Omega = 0, push off, stream off), WB canonical MS, 6.5 t_est | max abs(f_EFE - 1) <= 0.05 | 0.0000 (V = 0 to the solver tolerance; no step failed) | REPRODUCES-STATIC |
| C-C3, WB canonical SS, 6.5 t_est | same | 0.0000 | REPRODUCES-STATIC |
| C-C3, Pal 4 canonical MS, 8 t_est | same | 0.0000 | REPRODUCES-STATIC |
| mutation twin of C-C3 (drop +grad Xi), WB canonical MS | must fail | f_EFE falls to 0.53 / 0.38 / 0.31 in 0.6 t_est (max abs(f - 1) = 0.70); hold solve lost in 82 of 86 steps | FAILS, as required |
| mutation twin, Pal 4 canonical MS | must fail | f_EFE rises to 1.41 / 1.09 by 0.35 t_est (max abs(f - 1) = 0.41); the charge piles into the body and the step collapses (stalled) | FAILS, as required |
| C-C2, push off (co-rotating frame: P off, C and K on; this frame: no push, boundary field turning), WB canonical MS, 6.5 t_est | max abs(f_EFE - 1) <= 0.02 | 0.012 | passes |
| C-C4, mirror Omega -> -Omega at the physical rate, WB canonical MS | same f to 1e-3 | 2e-8 (over 2.5 t_est) | passes |
| C-C4, mirror at N = 6 (boost), Pal 4 canonical MS | same f to 1e-3 | 7e-11 (over 3.1 t_est) | passes |
| C-C1, rotation off | numbers for the lead's comparison | section 3 | - |

The first wide-binary mutation twin, run without a floor on the step, also lost the hold solve and stalled at 0.054
t_est (f_EFE 1.017 / 1.001 / 1.000); it is in DEPARTURES item 8. The C-C3 runs show that the discrete held state is
an exact equilibrium of this code (V = 0, so the charge feels no force); the mutation twins show that the +grad Xi
term is what holds it, and that without it the charge either falls into the wide binary's held core (f falls) or piles
into Pal 4 (f rises).

**MS with the host stream** (WB canonical, linear steady response of the stream): the stream's share of the enclosed
charge is at most 5e-10, and f differs from the run without the stream by at most 5e-10 over 2.5 t_est. This confirms
for this lane that the stream does not matter in the many-stream reading.

## 5. Convergence, box, core and time step

All canonical, MS, circular at the physical rate; max abs(delta f_EFE) over the common times, at the graded radii. The
long standard runs keep 400 records, so each difference is taken on the sparser record's own times with the denser
record interpolated (the charge oscillates with a period of about 0.1 t_M at the wide binary, and a sparse record
interpolated would alias it).

| check | against | WB 5 / 10 / 20 kAU | Pal 4 r_h / 2 r_h | line |
|---|---|---|---|---|
| finer grid (96 x 96 x 48, h0 x 2/3) | standard grid (64 x 64 x 32) | 0.035 / **0.026** / 0.029 (0 to 2 t_est) | **0.004** / 0.006 (0 to 3 t_est) | <= 0.03 at WB 10 kAU and Pal 4 r_h: passes at both |
| doubled box (L = 40 r_M) | L = 20 r_M | 0.009 / 0.004 / 0.007 (0 to 2 t_est) | - | passes |
| time step 0.5 / omega_p | 0.8 / omega_p | 0.016 / 0.012 / 0.011 (0 to 2.5 t_est) | - | information |
| smaller core 0.15 r_M (finer grid) | core 0.25 r_M (finer grid) | 0.11 / 0.10 / 0.11 (0 to 2 t_est); at 2 t_est 0.010 / 0.018 / 0.031 | - | information |

At the end of the common stretch the finer and standard grids differ by 0.009 / 0.004 / 0.001 (wide binary) and
0.002 / 0.001 (Pal 4). At 5 kAU, which is not a compared point, the finer grid moves f by 0.035 during the stripping;
the word does not depend on it (f ends at the core's share on both grids).

**Smaller core.** With the held core at 0.15 r_M (1.5 kAU) instead of 0.25 r_M, the core's own share at 10 kAU drops
from 0.161 to 0.059 (finer grid). The charge between the two core radii is then mobile; it sits deep in the binary's
field and leaves more slowly, so the stripping lags: t_f at 10 kAU is 1.06 t_est against 1.01, and f during the
stripping is higher by up to 0.10. At 2 t_est f_EFE = 0.308 / 0.215 / 0.378 (against 0.298 / 0.197 / 0.347) and still
falling, by about 0.2 per t_est at 10 kAU, when the run stopped. The word at 10 kAU does not change (f_EFE < 0.5 from
1.06 t_est on). Whether a small part of the charge between 0.15 and 0.25 r_M stays held by its own stiffness (its
oscillation frequency there is 100 to 400 per t_M) is not settled within 2 t_est. If all of it stayed, f_EFE at
10 kAU would end near the standard core's share (0.16), which is still STRIPPED.

## 6. Boost scan (information only; it does not set the word)

Pal 4, canonical, MS, push size g_ext, host field uniform (T off), P_b = 6 t_f with this lane's MS plunge t_f = 10.79
t_M, so P_b = 64.7 t_M = 7.6 t_est and Omega_b = 0.0971 / t_M (Omega_b t_f = 1.05 rad). The charge was gone and
settled at 3.1 t_est = 0.41 P_b: f_EFE = 0.0000 / -0.0002 at r_h / 2 r_h; t_f = 1.27 t_est at r_h, the same as the
plunge (1.27). No charge was kept, so no resonance or bound lag arises; Omega_b / omega(r) at the graded radii is 0.41
and 0.72 (information). The mirror at N = 6 gives the same f to 7e-11.

## 7. What the words do

This lane gives CIRCULAR-STRIPPED on both readings and both footings, at both systems. By C5, if that holds after the
lead's comparison with the open lane (f_EFE within 0.05 at WB 10 kAU and Pal 4 r_h; r_s within 15 per cent only
where it exceeds twice the held core, which is not the case here for the wide binary, whose r_s is 1.5 to 1.65 r_c;
Pal 4 has no core and its r_s is at or below the smallest listed radius, 4.8 pc; the same per-system word), the
hosted word HOSTED-LAW-STRIPPED covers both geometries, radial plunge and circular orbit. This lane does not make that
comparison. No gate word moves.

Members (information, no row graded): the mechanism is the body's acceleration relative to the host's standing charge,
with the push turning by Omega t_f per stripping time. Group and cluster members with Omega t_f of order 1 sit in the
boost scan's range, where the charge also left (section 6).

## 8. What was not run, and limits

- Pal 3 and Draco (C3) are not in this lane's brief.
- Boost: only N = 6, Pal 4, canonical, MS (and its mirror). N = 20 and 2, the wide binary, SS with the stream off, and
  switch T are not run.
- Switch T is off everywhere (uniform host field across the box); baryons rigid.
- At the physical rate a run covers 0.3 to 2 per cent of an orbit (C2 states this).
- The wide binary's held core (0.25 r_M) sets a floor on f and sets r_s; the smaller core (0.15 r_M) is in section 5.
- The single-clock stream-on runs start with the box's charge at rest and the stream entering through one face (as
  frozen). Their t_f is the front's arrival time (section 2).
- The sticky-charge bracket of SS is not run. S-ISO is not run.

## 9. Files

- `mbf8core.c`: the C kernels (face fluxes and their linearisation, multigrid, cloud-in-cell, the single clock's
  Godunov Hamilton-Jacobi step, MUSCL continuity and stream boundary). Build:
  `cc -O3 -march=native -fPIC -shared -o mbf8core.so mbf8core.c`.
- `mbf8.py`: the driver (inputs, grid, S-EFE, the hold and V solves, both readings, outputs). `python3 mbf8.py SPEC.json`;
  `MBF8_MUTATE=1` runs the mutation twin and writes `*_MUTATE.json`.
- `runs.py`: the run list and the queue (at most 4 processes, `nice -n 10`); `out/specs/` holds every spec as run.
- `analyze.py`: tables from `out/*.json` into RESULT_TABLES.md and summary.json.
- `out/*.json`: one file per run (inputs, final shares and profiles, t_f, r_s, records down-sampled to 400 points).
  Run logs stay untracked.
