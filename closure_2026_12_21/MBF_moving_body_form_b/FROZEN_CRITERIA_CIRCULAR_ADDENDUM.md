# MBF circular addendum: FROZEN CRITERIA for hosted bodies on circular orbits

This addendum was committed alone, before any script or number of the circular part, after Carl's decision of
2026-12-22 (`CARLS_DECISION_2026-12-22_CIRCULAR_ORBITS.md`). It extends `FROZEN_CRITERIA.md` and
`FROZEN_CRITERIA_HOSTED_ADDENDUM.md`. Where it is silent, they hold.

The lane is information only:
- it adopts nothing and moves no gate word;
- the hosted rows keep their static grading (Carl's decision 2026-12-05c);
- README, STANDING, the flagship and the website are untouched;
- kappa = 1/2, 5.41 and L* are FITTED;
- the footings (canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2) are run separately and never pooled.

The clock's charge is cold dark energy, a gravitating field component, never a particle.

**Card state** (Carl's decision of 2026-12-22, `../MGR1_milky_way_gate_rescore/CARLS_DECISION_2026-12-22_G12_ALT_FAILS.md`
lines 7-8):
- canonical: 9 PASS / 4 FAILS / 4 NOT DECIDED;
- alt: 9 / 5 / 3.

The blind lane (C7) reads sections C2 to C6 only. Section C1 is for the lead and the open lane.

## C1. Record check and the expectation, written before any number

### What is on record

No hosted solution for a body on a circular orbit, and no run with a rotating push on the held charge, is on record.
- "Coriolis" appears only in OORT1, P5T1 and TTA1. Those are comets and tidal tails of stars, not the held charge.
- KSD1 (`closure_2026_12_09/KSD1_satellite_dwarf_clock/RESULT.md` line 56) gives the single-stream capture on a
  near-circular orbit, Lambda_N = 2 (g_N,int / g_ext)(r / d). That is the stream (effect i) only.
- U1 (`rebuild_2026_10_22/U1_v3_dust_content/README.md` line 200) rests T3 on satellites' bound orbits at
  V ~ v_c,host, but solves no orbit.
- MBF4, MBF5 and MBF6 are radial plunges, with g_ext parallel to the relative velocity.

### Four analytic points (the open lane certifies the algebra in Lean; C4)

**(a) A free element of charge never comes back.** In the Galactic frame the host's held charge exerts no net force on
any element of charge, because Xi_host - phi_host = C (X-D5 / T3). An element the body does not hold therefore moves on
a straight line, while the body circles at R0 with g_ext = Omega^2 R0. Take an element that starts at the body with the
body's velocity. Its separation from the body, in units of R0, at phase theta = Omega t is

    s(theta)^2 = (1 - cos theta)^2 + (theta - sin theta)^2,   with d(s^2)/dtheta = 2 theta (1 - cos theta) >= 0.

So the separation grows monotonically and never returns. At small theta,

    s^2 = theta^4 / 4 - theta^6 / 72 + ...,

which is the plunge's (g t^2 / 2)^2 to a relative 1e-3 at theta = 0.17. The rotating push does not fold a free element
back.

**(b) No restoring force on a rigid shift.** The body's own restoring force on a rigid shift of its charge is zero, by
the shell theorem and the Bekenstein-Milgrom momentum theorem (MBF5 DEPARTURES 21; MBF6 RESULT sections 1 and 3). The push's
direction does not enter this.

**(c) Parity.** Take the mirror y -> -y, where x runs from the host to the body, z is along Omega and y is the direction
of motion.
- It maps the circular problem with Omega onto the one with -Omega, the stream's direction included.
- The sphere-averaged share f(r) is unchanged by the mirror.
- So f is even in Omega: f_circular = f_(rotation off) + O((Omega t)^2), where "rotation off" is the plunge at the
  same push.

With P = 2 pi sqrt(R_GC / g_ext) and the plunge's t_f, Omega t_f is about:

| system | Omega t_f |
|---|---|
| wide binary | 0.011 |
| Pal 3 | 0.045 |
| Pal 4 | 0.04 |
| Draco | 0.17 |

**(d) No resonance at the physical rate.** The push turns at Omega. The body's own orbital frequency at a radius r
where its pull is about g_ext is about sqrt(g_ext / r), so the ratio is about sqrt(r / R0):

| system | sqrt(r / R0) |
|---|---|
| wide binary at 10 kAU | 2e-3 |
| Pal 4 at r_h | 1.2e-2 |
| Draco at r_h | 5.6e-2 |

At the physical rate the drive is slow, and no internal resonance is reached.

### Expectation (to be tested as hard as a win, either way)

- **Word:** CIRCULAR-STRIPPED on both readings and both footings.
- **Size of the difference:** the shares at the physical rate lie within a few times (Omega t_f)^2 of the plunge's, at
  most a few per cent for Draco and far less for the others.
- **Boost scan (C2):** when the push is made to turn on the stripping time itself, it also strips. Either a bound
  lagging state or a resonance would overturn this. Neither is expected, but both are looked for.

## C2. Set-up

### Equations

They are those of the main file, section 1 (`covariant_push_2026_10_22/V3_FULL_PICTURE.md` lines 25-60): the hold
equation, Poisson, and Dv/Dt = -grad phi + grad Xi for each stream of charge.
- **Graded:** mu_K = 0. 0.1 per Mpc is optional information.
- **At P9:** NOT EVALUABLE, unless a lane finds a static hosted law there.

### Orbit and speed

The body is on a circular orbit of radius R_GC in the graded host field:
- Omega = sqrt(g_ext / R_GC), period P = 2 pi / Omega.
- Speed relative to the host's standing charge: w = Omega R_GC.
- KFR1 derives that the host's clock cannot co-rotate, and rules 4 and 6 have it standing inside R_3.
- H3's w_rel is used only as a sensitivity, for the wide binary in the single-stream reading.

### Frame of the open lane (MBF7): co-rotating with the orbit

The frame rotates with the orbit about the host's centre:
- the origin is at the body's centre;
- x points from the host to the body;
- z is along Omega;
- y is the direction of motion.

Forces on each stream of the body's charge:

| switch | term | what it is |
|---|---|---|
| - | grad(Xi - phi) | body part only; the host's part cancels exactly (X-D5 / T3) |
| P | Omega^2 R0 x = g_ext x | uniform centrifugal term: the push |
| C | Omega^2 (x - (x.z) z) | centrifugal gradient |
| K | -2 Omega z cross v | Coriolis |

**Host field.** The host's field enters the hold and Poisson solves as a uniform g_ext along -x through the outer
boundary, as in MBF5. Its gradient across the box is switch T, where the lane can carry it.

**Baryons.** The body's baryons are rigid and at rest at the origin. The host's pull at the centre and the uniform
centrifugal term cancel. The host's tide and the centrifugal gradient on the baryons (also switch T) enter only if a
lane evolves the baryons. A lane that holds them rigid says so.

**Host stream (effect i).** The host's standing charge flows in at velocity -Omega z cross (R0 x + x), with density
rho_G, the law's phantom density of the record's Milky Way baryon model, as in the hosted addendum.

**Physical case:** P, C and K on; the stream on in the single-stream reading; T as the lane can, stated.

### Frame of the blind lane (MBF8): body-centred, not rotating

The frame translates with the body. In it, the push on the charge is g_ext n(t), with n(t) = (cos Omega t, sin Omega t,
0). The host field's direction turns with n(t) in the boundary data, and the stream is -w t(t), where t(t) is the
unit vector of the body's motion.

This is the co-rotating problem with P, C and K all on. The blind lane derives that equivalence itself.

### Geometry

The problem has no axis of symmetry once K, C or the stream is on, so a 3-D solution is required. A reduction is
allowed only if three things hold:
- it is stated, with what it drops;
- it is checked against a full 3-D run at one point at least;
- the check agrees within 0.03 in f.

One example is a Fourier truncation in the angle about the push axis, |m| <= m_max with m_max >= 2, converged at
m_max + 1.

Each lane shows convergence: two resolutions, the angular one included, at the wide binary at 10 kAU and at Pal 4 at
r_h, canonical, multi-stream. The change in f must be at most 0.03. One doubled-box run is also required.

### Bodies and cores

- **Point masses (the wide binary).** The open lane uses MBF5's held core of 0.3 r_M as the graded set-up, with a core
  scan (0.3, 0.15, 0.1 r_M) at the wide binary, canonical, multi-stream, as information. The blind lane states its own
  core and runs one smaller core.
- **Clusters and the dwarf.** The baryons are a rigid Plummer sphere with scale a = r_h, the projected half-light
  radius of H3.

### Readings and starts

**Readings.** These are reported side by side and never merged:
- **multi-stream (MS)**;
- **single-stream (SS)**, in its Hamilton-Jacobi viscosity solution. The sticky-charge bracket is optional.

**Starts.**
- S-EFE, the static EFE-held state, is graded.
- S-ISO is optional information.

### Runs

**Physical runs, per system, footing and reading:**
- effect (ii), the turning push with the stream off;
- in SS, also both effects together. In MS the stream's share was at most 4e-4 in the plunge; one MS run with the
  stream on, for the wide binary, checks that.

**Run length.** A run lasts until the charge is gone, meaning f_EFE < 0.05 at every graded radius and settled. If the
charge is not gone, the run lasts at least 5 plunge t_f, and longer as the budget allows.

At the physical rate, several orbital periods are out of reach: P is about 1000 to 3400 t_M. This is stated, not
hidden. The boost scan below supplies runs over several periods.

### Boost scan (information only; it does not set the word)

The rate is raised to Omega_b, with P_b = N t_f,plunge for N in {20, 6, 2}. The push's size stays at g_ext, so
R0_b = g_ext / Omega_b^2.
- **Switches:** C and K on, T off, so this is the pure turning push. N = 20 is also run with T on, where R0_b exceeds
  20 times the graded radius.
- **Cases:** the wide binary at 10 kAU and Pal 4 at r_h; canonical; MS, plus SS with the stream off.
- **Length:** each run lasts at least 3 P_b, or until the charge is gone.
- **Any charge kept** is reported with the ratio Omega_b / omega(r), to tell a resonance from a bound lag.

## C3. Systems and inputs

The inputs are the hosted addendum's H3. Each lane computes Omega, P and w from the formula in C2 and prints them.

| system | M_b (Msun) | graded r | R_GC (kpc) | x_e = g_ext / a0 (canonical / alt) |
|---|---|---|---|---|
| wide binary at the Sun | 1.5 | 5, 10, 20 kAU (10 kAU is the compared point) | 8.2 | g_ext = 1.778e-10 m/s^2 (graded) on both footings |
| Pal 4 | 1.53e4 | r_h = 15.9 pc, and 2 r_h | 104.1 | 0.092 / 0.084 |
| Pal 3 | 1.85e4 | r_h = 20.2 pc, and 2 r_h | 98.2 | 0.0979 / 0.0887 (PAL1 convention at R_GC) |
| Draco (classical dwarf) | 6.0e5 | r_h = 257 pc | 82 | 0.1176 / 0.1064 (PAL1 convention at R_GC) |

Pal 14, Segue 1 and the solar-mass star are optional, if the budget allows.

## C4. Controls, checks and the mutation

Each control has outputs of its own. The mutation twin writes to separate files, named `*_MUTATE.*`.

**C-C1, rotation off.** Omega -> 0 with the push kept at g_ext, and K and C off.
- MS: stream off.
- SS: the plunge's stream, along the push.
- Line: it must reproduce the plunge for the same system, reading and footing, with f_EFE within 0.05 at the graded radii
  and the same per-system word. The open lane compares against MBF5's effect (ii) and its both-effects run with sign +1.
  The lead compares the blind lane against MBF6 after the blind lane's RESULT is committed.
- Failure: the lane's circular word is NOT EVALUABLE until the term is found.

**C-C2, push off.** P off; C and K on. f must stay at 1: max abs(f_EFE - 1) <= 0.02 over the physical run's length.

**C-C3, held at rest relative to the host's charge.** Omega = 0, push off, stream off, in the 3-D code.
- Line: it must reproduce the static truncation, max abs(f_EFE - 1) <= 0.05 (REPRODUCES-STATIC).
- Why this is the control: a body carried round the circle by any force, gravitational or not, accelerates at
  Omega^2 R0 relative to the host's standing charge. The charge responds to the body's acceleration, not to which force
  supplies it. So a body carried on the orbit is the physical case. Only a body that does not accelerate relative to
  the host's charge can be expected to keep the static truncation, and C-C3 is that case: the hosted addendum's H-C2,
  in the 3-D code.

**C-C4, mirror.** Omega -> -Omega must give the same f to 1e-3. This is checked at the wide binary, canonical, MS, at
the physical rate and at N = 6.

**Mutation (must fail).** Drop the +grad Xi force on the charge, as in MBF5's mutation 1. The twin must fail C-C3:
max abs(f - 1) > 0.05, or the hold solve lost. A lane may add more mutations.

**Lean (open lane).** These are certified in Lean, with a mutant Lean twin that must fail:
- the identity g / Omega^2 = R0 for a circular orbit;
- the derivative d(s^2)/dtheta = 2 theta (1 - cos theta) >= 0 of C1(a);
- the rational-input bounds on Omega t_f and sqrt(r / R0) of C1(c, d).

The parity argument is stated in words and checked numerically (C-C4).

## C5. Observables, words and grading lines (frozen before any number)

### Observables

These are given per reading and per footing, at each graded radius.

**Shares, at the end of the run:**
- f_EFE(r) = Q(<r) / Q_EFE(<r), the sphere-averaged share of the static EFE extra pull, by Gauss's law;
- f_iso(r), the same against the isolated law;
- whether the state settled, which means abs(delta f_EFE) <= 0.02 over the last plunge t_f of the run, or f_EFE < 0.05
  (the charge gone).

**Times and radii:**
- t_f, the time to f_EFE < 0.5 at the graded radius;
- r_s, the radius beyond which f_EFE < 0.5;
- the difference from the plunge, f_circular - f_plunge, at the same point.

### Per-system words

- **CIRCULAR-STRIPPED:** f_EFE < 0.5 at the graded radius.
- **CIRCULAR-LAW-KEPT:** f_EFE >= 0.9 at every graded radius, settled, over a run of at least 5 plunge t_f.
- **CIRCULAR-PARTIAL:** neither. It is reported with the share, r_s and whether the state settled.

### Lane words, per reading and footing

These apply over the named systems whose static extra pull exceeds 10 per cent of Newton.
- **CIRCULAR-STRIPPED:** every such system is STRIPPED.
- **CIRCULAR-LAW-KEPT:** every such system is KEPT.
- **CIRCULAR-PARTIAL:** otherwise, with the per-system shares.
- **SPLIT-BY-READING:** MS and SS give different words, among KEPT and STRIPPED, on a footing.
- **NOT EVALUABLE:** with exactly what is missing. This includes the case where the two solvers disagree past the lines
  below. The word is then never their average.

### Agreement, open lane (MBF7) against blind lane (MBF8)

The points are the wide binary at 10 kAU and Pal 4 at r_h, on both footings and both readings, at the physical rate.
- f_EFE within 0.05.
- r_s within 15 per cent, where r_s exceeds twice each lane's held-core radius. Otherwise both values are reported as
  set by the core, and the r_s line does not apply. This rule follows the plunge comparison and is written before any
  circular number.
- The same per-system word.

### What the words do

**If STRIPPED** on both readings and both footings, the hosted word HOSTED-LAW-STRIPPED covers both geometries, radial
plunge and circular orbit.

**If KEPT or PARTIAL** anywhere, the synthesis states what that does to each of these, by the hosted addendum's lines
(flagged POST HOC where they say so):
- the hosted word;
- the wide-binary number against DR4 (1.1375 +- 0.0475 canonical, 1.1575 +- 0.0487 alt; H5a);
- the cluster ordering (H5c);
- the dwarfs (H5d);
- L* (H5e);
- what the eccentricity of the real orbits would do, with the plunge and the boost scan as brackets.

### Members (information, no row graded)

The synthesis says in one paragraph whether the runs bound the same mechanism for cluster and group members (G13a, G10).
It maps them onto the runs by x_e and Omega t_f. A member's Omega t_f can be of order 1, which is the boost scan's range.
No row is graded.

## C6. Rows

No gate word moves. The hosted rows keep their static grading. The synthesis lists the rows each word bears on, as
`RESULT_HOSTED.md` section 5 does.

## C7. Lanes, ids and rules

**MBF7_circular_numerics** (Opus, open):
- copies MBF5's core, never editing it there, and extends it to 3-D in the co-rotating frame, with every switch;
- carries the Lean of C4;
- reads anything on record.

**MBF8_circular_blind** (Opus, blind):
- reads only: V3_FULL_PICTURE lines 25-60; this addendum's sections C2 to C6; the hosted addendum's H2, H3 and H5
  observables; the main FROZEN_CRITERIA.md section 1;
- does not read: C1; any MBF code, number or RESULT; RESULT_HOSTED.md; U1, KSD1 or MVS1;
- solves C-C1 to C-C4, the mutation, and the wide binary at 10 kAU and Pal 4 at r_h, in its own frame (C2), on both
  footings and in both readings, at the physical rate;
- runs one boost case (N = 6, Pal 4, canonical, MS).

**Rules for both:**
- CANDIDATES.md is committed alone before any number.
- Mutation twins write separate outputs.
- Processes are small, single and nice'd: at most 4 at a time per lane, each at most 4 GB and about 90 minutes.
- Commits use explicit paths and touch only the lane's own folder. The lanes do not push. History is never rewritten.

The lead compares the two lanes before any word, writes `RESULT_CIRCULAR.md`, and pushes only the finished, clean
addendum.
