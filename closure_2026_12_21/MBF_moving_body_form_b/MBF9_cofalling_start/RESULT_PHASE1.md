# MBF9 phase 1: starting in the co-falling state (open lane, part A)

Contract: `../FROZEN_CRITERIA_START_AND_ISOLATED_ADDENDUM.md` part A (A1 to A4) and section L; plan
`CANDIDATES.md` (commit 6a2bad4f08, alone, before any number); programs, run records and
departures committed before this file (5b86c288b6); departures `DEPARTURES.md`. Information only. kappa =
1/2, 5.41 and L* FITTED; footings (canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2) never pooled; no gate word moves.
The charge is cold dark energy. Phase 2 (circular orbits) is not part of this file. Reading: MS (multi-stream); on SS only
Pal 4 bare's S-REL and S-COF were reached (section 6).

## 0. Verdict

**Lane word: NOT EVALUABLE, on both readings and both footings.** The deciding reason is not wall time. The
co-falling start of the wide binary cannot be built: A2's held state (the isolated charge inside D, MBF4's layer on
D's surface, the EFE charge outside) has no solution of the hold equation at t = 0 on the lane's grids, on either
footing, at either R, on the coarse grid, with the smaller core, or with the layer scaled down (section 2, DEPARTURES
D1). Continuation in the field shows the clock gradient on D's surface growing without bound and the solve lost at
x_e about 1.1 to 1.6, below the wide binary's 1.57 (alt) and 1.90 (canonical). The frozen lane word needs every start
of every named system, so it cannot be given.

Everything that ran (MS reading; both footings unless stated) points the way A1 expected:

- **Controls pass.** Every held-at-rest check stays within 0.02, and S-REL reproduces MBF5 with the same word: wide
  binary 0.2373 / 0.2021 at 10 kAU (MBF5 0.237 / 0.202), clusters 0.000. The mutant (with the +grad Xi force on the
  charge dropped) fails its held-at-rest check.
- **The co-falling clusters lose the law from the edge inward.** With the bare law, Pal 4 is COFALLING-UNSTABLE at
  R = r_t,law on both footings, and also at R = r_t, after a relaxation of 0.25 t_f and on the SS reading (canonical
  only). Its share at R falls below one half within one plunge t_f, and every radius beyond two core radii is below
  0.17 by 3 to 3.5 t_f. Under L*, Pal 4 and Pal 3 are
  COFALLING-ERODES-TO-r, with only the stiffness core inside r_e* = 0.64 to 0.78 r_M (3 to 4 pc) left. f_EFE(r_h) is
  between -0.001 and 0.0014 at the end in every case, as after release from rest.
- **Slow release ends where release from rest ends:** wide binary 0.2377 / 0.2025, Pal 4 about 0.
- **Formation in free fall is EMPTY**, except the wide binary's cloud that brought its own held charge (S-FORM2 bracket
  ii, canonical: 0.110 at 10 kAU, FORMATION-PARTIAL, less than half of what release from rest keeps).
- **The two perturbation runs** (p1, Pal 4 bare and L*, canonical) are UNSTABLE by the growth line, and their
  difference from the unperturbed runs ends at 0 (D5).

No start keeps f_EFE >= 0.5 at the wide binary's 10 kAU, so A4 computes no gamma_pred. Nothing here points to
START-DEPENDENT. Information only; no gate word moves; kappa = 1/2, 5.41 and L* are FITTED; the footings are never
pooled.

## 1. Controls

All with the back-reaction on (MBF5's "selfb", generalised as CANDIDATES section 1), MS reading, MBF5's xlo grid,
10 plunge t_f.

| system | footing | held at rest: largest abs(f_EFE - 1) at the graded radii over 10 t_f | S-REL f_EFE at the graded radius, end | MBF5 | control |
|---|---|---|---|---|---|
| WB (10 kAU) | canonical | 0.0076 | 0.2373 (5 kAU 0.411, 20 kAU 0.236) | 0.237 (0.410, 0.235) | PASS, STRIPPED both |
| WB (10 kAU) | alt | 0.0104 | 0.2021 (0.362, 0.195) | 0.202 (0.362, 0.195) | PASS, STRIPPED both |
| Pal 4 bare (r_h) | canonical | 0.0000 | -0.0001 | 0.000 | PASS |
| Pal 4 bare (r_h) | alt | 0.0000 | -0.0001 | 0.000 | PASS |
| Pal 3 bare (r_h) | canonical | not run | 0.0001 | 0.000 | PASS |
| Pal 3 bare (r_h) | alt | not run | 0.0002 | 0.000 | PASS |
| Pal 4 L* (r_h) | canonical | 0.0050 | -0.0011 | (MBF5 ran no L*) | information |
| Pal 4 L* (r_h) | alt | 0.0071 | -0.0005 | | information |
| Pal 3 L* (r_h) | canonical | 0.0065 | 0.0008 | | information |
| Pal 3 L* (r_h) | alt | 0.0087 | 0.0014 | | information |

Every held-at-rest check is within 0.02 (the L* states are the relaxed stiffness states, DEPARTURES D2) and every
S-REL control reproduces MBF5 within 0.002 with the same word. The part A words are therefore evaluable on MS.

**Mutation** (`MBF9_MUTATE=1`: the +grad Xi force on the charge dropped; WB and Pal 4 bare, canonical, MS, held and
S-REL): the held-at-rest check FAILS. The wide binary's hold solve is lost at 0.075 t_M in both runs; Pal 4's charge
falls in (f_EFE(r_h) 1.17 at 2 t_M, held; 1.18, released) and the solve is lost at 2.4 to 2.5 t_M. None reaches 10 t_f.
The mutant is caught (`mbf9_aggregate_MUTATE.out`). The inputs script has its own mutation (the field taken in the
wrong convention); it fails its checks (`mbf9_systems_MUTATE.out`: ALL CHECKS FAIL).

## 2. The wide binary: the co-falling start cannot be built (DEPARTURES D1)

A2's S-COF (the isolated held charge inside D, MBF4's layer -3 (1 - mu_e) g cos(theta) / (4 pi G) on D's surface, the
static EFE charge outside) has **no solution of the hold equation at t = 0** for the wide binary: both footings, both
R choices (r_t,law 0.896 / 1.020 r_M and r_t 0.726 / 0.798 r_M), the "lo" grid, the core at 0.15 r_M, the layer scaled
to 0.75, 0.5, 0.25 and 0, and other radii (R_eff 0.48, 1.59, 2.55 r_M at the canonical field). The Newton solve stalls
at relative residuals of 5e-5 to 6e-4, in the two rows on D's surface.

Continuation in the external field (each solution the next guess, `mbf9_cof_cont.out`) shows why. At fixed R the
construction solves up to a field x_e that depends on R, but the clock gradient on D's surface diverges as that point
is approached:

| x_e | R_eff 1.25 r_M: largest abs(grad Xi) on D's surface (hold flux) | R_eff 0.99 r_M |
|---|---|---|
| 0.6 | 7.7 (0.885) | 13.2 (0.930) |
| 0.9 | 15.7 (0.940) | 41.1 (0.976) |
| 1.1 | 25.2 (0.962) | 593 (0.9983) |
| 1.2 | 32.7 (0.970) | lost |
| 1.4 | 64.4 (0.985) | |
| 1.5 | 116 (0.9915) | |
| 1.5718 (alt WB) | 287 (0.9965) | |
| 1.6 | 673 (0.9985) | |
| 1.65 | lost | |

The wide binary sits at x_e = 1.57 (alt, r_t,law 1.02 r_M) and 1.90 (canonical), past the points where the solve is
lost at its R choices. From x_e = 1.53 on, the continuation uses all 200 Newton steps and stops at relative residuals
of 3e-10 to 3e-7 instead of 1e-10. One case is close: on a sphere of R_eff 1.25 r_M, which is larger than either of the
alt footing's R choices (0.99 and 0.78 after the grid), the construction does solve at the alt field 1.5718 (residual
2.9e-8, surface gradient 287). It was not evolved, because A2 allows only r_t,law and r_t. On the canonical footing no
R tried (R_eff 0.48 to 2.55) gives a solution at 1.8995.

The hold flux x/(1+x) of law S is capped at 1 (Lean `MBF9.flux_cap`); a co-falling sphere has to collect the host's
held flux on its surface, and MBF4's linear layer already needs a pole flux 3 x_e/(1+x_e), which
reaches the cap at x_e = 1/2 (Lean `MBF9.linear_pole_flux_cap`; both wide-binary fields are above it,
`MBF9.wb_fields_above_half`). This is a numerical finding on the lane's grids, not a proof of non-existence.

**Consequence.** S-COF has no per-system word for the wide binary ("not constructed"); p1 and p2 are NOT EVALUABLE
there; and the analytic note holds: if Xi and phi are continuous at r = R, a sharp co-falling sphere needs a = 0
(Lean `MBF9.cofall_needs_jump`, `cofall_jump_exists`; the mutant without R != 0 fails to compile).

## 3. The clusters: what the co-falling start does

**Construction.** For the bare law (Pal 4) D is the r_t,law sphere, R = 10.58 / 11.53 r_M (50.5 / 50.1 pc, about 3 r_h);
D holds 9.5 / 10.7 M_b of charge, so the body starts falling at g_ext/(1 + M_D) = 0.095 / 0.086 g_ext. Under L* the
relaxed isolated stiffness state nowhere pulls as hard as g_ext, so D at r_t,law is empty and S-COF(r_t,law) is not
constructible on any cluster and footing, as CANDIDATES anticipated; S-COF is run at R = r_t (3.30 / 3.45 r_M for Pal 4,
3.20 / 3.36 for Pal 3, about r_h), where D holds 0.17 to 0.25 M_b and the body starts at 0.80 to 0.85 g_ext.

**Residual force at release** (grad(Xi - phi) - a_body, in g_ext, charge-weighted; inside D and on the two layer cells):

| system, R | footing | inside D: mean along the fall, rms, max | layer cells: mean, rms, max |
|---|---|---|---|
| Pal 4 bare, r_t,law | canonical | +0.060, 0.068, 0.14 | -0.073, 0.20, 0.52 |
| Pal 4 bare, r_t,law | alt | +0.055, 0.062, 0.13 | -0.065, 0.18, 0.47 |
| Pal 4 bare, S-COF-R after 0.25 t_f | canonical | -0.026, 0.034, 0.13 | -0.13, 0.19, 0.43 |
| Pal 4 bare, r_t (second R) | canonical | -0.070, 0.088, 0.29 | -0.32, 0.48, 1.06 |
| Pal 4 L*, r_t (stiffness left out / included) | canonical | -0.69, 0.77, 1.06 / +2.6, 14, 66 | -0.76, 0.83, 1.29 / +0.84, 25, 54 |
| Pal 4 L*, r_t | alt | -0.71, 0.78, 1.04 / +2.8, 16, 73 | -0.78, 0.83, 1.26 / +0.97, 28, 59 |
| Pal 3 L*, r_t | canonical | -0.67, 0.71, 0.92 / +2.0, 11, 53 | -0.75, 0.79, 1.20 / +0.53, 20, 44 |
| Pal 3 L*, r_t | alt | -0.73, 0.76, 0.96 / +3.0, 16, 74 | -0.81, 0.84, 1.23 / +0.96, 28, 60 |

The bare-law co-falling state is close to balance inside D (6 per cent of g_ext). The L* state is close to balance only
if the stiffness force is left out: with it, the residual is 11 to 16 g_ext rms inside D (the mask includes the cell
next to the layer). The layer's sharp step is the likely source; this was not checked cell by cell. Either way the L*
runs start far from equilibrium of their own equations.

**Words (A3, mechanical; MS).**

| system, R | footing | word | f_rel below 0.5 first at (plunge t_f): R / 2 r_h / R/2 / r_h | f_EFE(r_h) at 10 t_f | a/g_ext: start, reaches 0.9 at, end |
|---|---|---|---|---|---|
| Pal 4 bare, r_t,law | canonical | COFALLING-UNSTABLE | 0.9 / 1.6 / 1.8 / 2.5 | -0.0001 | 0.095, 3.3 t_f, 1.002 |
| Pal 4 bare, r_t,law | alt | COFALLING-UNSTABLE | 0.93 / 1.77 / 1.96 / 2.61 | -0.0001 | 0.086, 3.5 t_f, 1.002 |
| Pal 4 bare, S-COF-R | canonical | COFALLING-UNSTABLE | 1.0 / 1.7 / 1.9 / 2.6 | -0.0001 | 0.095, 3.4 t_f, 1.002 |
| Pal 4 bare, r_t (D 1.74 M_b) | canonical | COFALLING-UNSTABLE | R 0.9, R/2 0.7 | -0.0001 | 0.37, 1.9 t_f, 1.002 |
| Pal 4 L*, r_t | canonical | COFALLING-ERODES-TO-r, r_e* = 0.64 r_M (3.1 pc) | R 0.1, R/2 0.4 | -0.0011 | 0.82, 0.8 t_f, 1.006 |
| Pal 4 L*, r_t | alt | COFALLING-ERODES-TO-r, r_e* = 0.77 r_M (3.3 pc) | R 0.19, R/2 0.37 | -0.0005 | 0.82, 0.75 t_f, 1.006 |
| Pal 3 L*, r_t | canonical | COFALLING-ERODES-TO-r, r_e* = 0.72 r_M (3.8 pc) | R 0.2, R/2 0.39 | 0.0009 | 0.80, 0.78 t_f, 1.005 |
| Pal 3 L*, r_t | alt | COFALLING-ERODES-TO-r, r_e* = 0.78 r_M (3.7 pc) | R 0.09, R/2 0.36 | 0.0014 | 0.85, 0.62 t_f, 1.006 |

The bare-law sphere erodes from the edge inward, as A1 expected: f_rel at R drops below one half within one plunge
t_f, then 2 r_h, R/2 and r_h follow, and by 3 to 3.5 t_f every radius beyond two core radii holds less than one
sixth of its charge (largest fine-radius share 0.16 at the end). The body's fall rate climbs from 9 per cent of g_ext
to free fall as the charge leaves. Relaxing first (S-COF-R) delays this by about 0.1 t_f and changes nothing else.
Under L* the share falls below one half at R within 0.1 to 0.2 plunge t_f and at R/2 within 0.36 to 0.4 t_f. By the
end only the stiffness core inside r_e* = 0.64 to 0.78 r_M (about 0.2 r_h, 3 to 4 pc) keeps more than half, with a
share near 1 at its centre. At the graded radius r_h every co-falling start ends with
f_EFE between -0.001 and 0.0014, the same as release from rest.

**Stability (A3; p1 only, canonical).** p1 (the charge inside D moved rigidly by 0.1 R along the push) was run for
Pal 4 bare at R = r_t,law and Pal 4 L* at R = r_t.

- Pal 4 bare: the kick changes f_rel at t = 0 by 0.35 at R, 0.03 at 2 r_h and 0.06 at r_h. The perturbed run is
  COFALLING-UNSTABLE like the unperturbed one, with the same times to within 0.1 t_f (f_rel below one half at R 0.9,
  2 r_h 1.6, R/2 1.8, r_h 2.4 t_f). The difference grows to 0.13 at r_h at 2.8 t_f (the collapse comes a little
  earlier) and is 0.000 at 10 t_f, because both runs end with no charge left.
- Pal 4 L*: the kick changes f_rel by 1.3 at R (the moved charge leaves the shell near R) and 0.02 at R/2. The
  difference grows to 0.49 at R/2 at 0.1 t_f, while the unperturbed run itself swings to f_rel 2.6 there, since it
  starts far from balance (residual above). Both runs end in the same state (ERODES-TO-r, r_e* = 0.64 r_M), with a
  difference of 0.0000 at 10 t_f.

Both frozen lines are met in both cases: "grows beyond 0.1" (UNSTABLE) and "decays to within 0.02" (STABLE). The
aggregator reports UNSTABLE, the growth line, which is met first (DEPARTURES D5). The class says little here, because
the state it perturbs is lost whether or not it is pushed. p2 was not run anywhere. The wide binary's stability is
NOT EVALUABLE because its S-COF does not exist.

## 4. Slow release and formation in free fall

f_EFE at the graded radius at the end of the run (10 plunge t_f after the ramp; S-SLOW and S-FORM run 20 t_f in all).
Words: hosted words for S-SLOW, A3 formation words for S-FORM. MS reading.

| system | footing | S-SLOW (T = 10 t_f) | S-FORM1 (T = 10 t_f) | S-FORM2 (i) no own charge | S-FORM2 (ii) the cloud's held charge |
|---|---|---|---|---|---|
| WB, 10 kAU | canonical | 0.238 STRIPPED | 0.012 EMPTY | 0.011 EMPTY | **0.110 PARTIAL** |
| WB, 10 kAU | alt | 0.203 STRIPPED | 0.016 EMPTY | not run | not run |
| Pal 4 bare, r_h | canonical | -0.0001 STRIPPED | -0.001 EMPTY | -0.001 EMPTY | -0.001 EMPTY |
| Pal 4 L*, r_h | canonical | -0.0007 STRIPPED | -0.010 EMPTY | -0.010 EMPTY | -0.010 EMPTY |
| Pal 3 L*, r_h | canonical | not run | not run | not run | not run |

- **S-SLOW.** The held state survives while the drive is weak and is lost as it grows past a few tenths of g_ext: the wide
  binary's share at 10 kAU falls from 1 to 0.61 at 2.5 t_f (drive 0.19 g_ext) and to 0.24 at 5 t_f (drive 0.50 g_ext),
  then stays at the S-REL value (0.2377 against 0.2373 canonical, 0.2025 against 0.2021 alt). Pal 4 bare keeps its share
  (1.07) to 5 t_f (drive 0.13) and has lost it by 7.5 t_f (drive 0.60); Pal 4 L* has lost it by 5 t_f (drive 0.45).
  Slow release ends where release from rest ends.
- **S-FORM1** (the baryons grow from nothing while falling): EMPTY everywhere it ran, 0.012 to 0.016 at 10 kAU.
- **S-FORM2** (a cloud ten times larger contracts while falling): EMPTY with no own charge; with the cloud's own static
  held charge, Pal 4 ends EMPTY and the wide binary keeps 0.110 at 10 kAU (0.179 at 5 kAU, 0.112 at 20 kAU), FORMATION-
  PARTIAL, 0.010 above the line, less than half of what release from rest keeps (0.237), and still rising by 0.0001 per
  plunge t_f at the end. A lo-grid repeat of this run was queued and not reached (section 6), so its margin over 0.1 is
  not checked for resolution.

The bookkeeping of the back-reaction was corrected for S-FORM2 of the wide binary before these numbers (DEPARTURES D4);
the uncorrected bracket (ii) run gave 0.1098, the same within 0.001.

## 5. Lane words and A4

**Lane words (A3, frozen lines).**

| reading, footing | word | what is missing |
|---|---|---|
| MS, canonical | **NOT EVALUABLE** | S-COF of the wide binary (no hold solution at t = 0, D1); S-SLOW, S-FORM1 and S-FORM2 (i), (ii) of Pal 3 L* (not run) |
| MS, alt | **NOT EVALUABLE** | S-COF of the wide binary (D1); the wide binary's S-FORM2 (i), (ii); S-SLOW, S-FORM1, S-FORM2 of Pal 4 bare, Pal 4 L* and Pal 3 L* (not run) |
| SS, canonical | **NOT EVALUABLE** | S-COF of the wide binary (not run on SS; it cannot be built on MS, D1); every start of the wide binary, Pal 4 L* and Pal 3 L*; S-SLOW and S-FORM of Pal 4 bare (not run). What ran: Pal 4 bare S-REL -0.0001 (STRIPPED, as MBF5) and S-COF at r_t,law, COFALLING-UNSTABLE with the same times as MS (R 0.9, 2 r_h 1.6, R/2 1.8, r_h 2.5 t_f) and f_EFE(r_h) -0.0001 at the end, identical to the MS run in every printed digit |
| SS, alt | **NOT EVALUABLE** | no SS run |

**What the runs that exist say (information, not a word).** On MS, both footings, every start that ran ends with
f_EFE below 0.5 at the graded radius of every named system: 0.238 / 0.203 at most for the wide binary (S-SLOW, equal
to release from rest), 0.0014 at most for the clusters at r_h. No start keeps the law where S-REL strips it; nothing
points to START-DEPENDENT. Every co-falling start that could be built is lost from the edge inward (bare law:
COFALLING-UNSTABLE within 3 to 3.5 plunge t_f; L*: ERODES-TO-r with only the stiffness core inside 3 to 4 pc left).
Formation in free fall is EMPTY everywhere it ran, except the wide binary's cloud that already held its charge
(PARTIAL, 0.110). This is what A1 expected (erosion or collapse, START-INDEPENDENT-STRIPPED, FORMATION-EMPTY), with
two differences: the wide binary's co-falling state does not exist on the grid at all, and one formation bracket is
PARTIAL. It does not become START-INDEPENDENT-STRIPPED here, because the frozen word needs every start of every named
system and S-COF of the wide binary cannot be built.

**A4.** No start ends with f_EFE >= 0.5 at the wide binary's 10 kAU (largest 0.238), so no gamma_pred is computed and
no DR5 number is sealed.

**Agreement with MBF10 (blind).** Not done here: the open lane's numbers are in `mbf9_aggregate.json`; the comparison
belongs to the synthesis.

## 6. What was not run

The machine was shared and heavily loaded (load 110 to 195 on 16 cores; this lane's three processes at nice 10 got 10
to 35 per cent of a core each), so a run of 20 plunge t_f took 15 to 25 minutes. The lane stopped launching runs at
the end of its wall time. Not run, by priority:

- **SS reading:** everything except S-REL and S-COF at r_t,law of Pal 4 bare, canonical (S-REL: f_EFE(r_h) = -0.0001,
  STRIPPED, as MBF5; S-COF: COFALLING-UNSTABLE, identical to the MS run). The SS lane words are NOT EVALUABLE on the
  missing runs as well as on D1.
- **MS, canonical:** S-SLOW, S-FORM1 and S-FORM2 of Pal 3 L*; the held-at-rest check of Pal 3 bare (its S-REL control ran).
- **MS, alt:** S-SLOW, S-FORM1 and S-FORM2 of Pal 4 bare, Pal 4 L* and Pal 3 L*; S-FORM2 (i), (ii) of the wide binary;
  S-COF at the second R for Pal 4 bare.
- **Perturbations:** p1 only for Pal 4 bare and Pal 4 L*, canonical; p2 (the pericentre pulse) nowhere. So the
  stability class is given for those two only.
- **S-COF-R:** only Pal 4 bare canonical.
- **30 t_f variants** of S-SLOW and S-FORM1, the SS stream-on information runs (MBF5's pass-through core), the lo-grid
  and 0.15 r_M checks of S-REL and of Pal 4's S-COF, and the lo-grid repeat of the wide binary's S-FORM2 (ii) (the
  PARTIAL result): queued, not reached. The wide binary's S-COF failure was checked on the lo grid and with the core at
  0.15 r_M (both fail).
- **Phase 2** (circular orbits in MBF7's code) is not part of this lane's task.

None of these can change section 2: the wide binary's S-COF has no solution, whatever happens to the other starts.
Completing them would add per-system words. It would not change the lane words, which stay NOT EVALUABLE because of
D1. No frozen line was moved to give a word.

## 7. Files

- `CANDIDATES.md` (plan, committed alone first), `DEPARTURES.md`.
- `mbf9_core.py` (copy of MBF5's core plus the stiffness force and time-dependent baryons), `mbf9_systems.py`
  (+ `.json`, `.out`, `_MUTATE.*`), `mbf9_run.py` (driver), `mbf9_batch.py` (scheduler, at most 3 processes),
  `mbf9_aggregate.py` (A3 and A4 words, mechanical) with `mbf9_aggregate.out` / `.json` and the mutation twin's
  `mbf9_aggregate_MUTATE.out` / `.json`.
- `runs/*.json`: one record per run (series every dtout, fine radii at the end, the residual at release);
  `runs/relax_*.json`: the L* relaxations; `runs/*_stiffres_t0.json`: the L* residuals with the stiffness force.
- `mbf9_cof_scan.py`, `mbf9_cof_cont.py` with `.out`: the wide binary's construction tests (D1).
- `MBF9.lean`, `MBF9_MUTATE.lean`, `compile.txt`, `compile_MUTATE.txt`: the analytic note (the main file compiles,
  exit 0; the mutant, with R != 0 replaced by True, fails at the intended step, exit 1).
