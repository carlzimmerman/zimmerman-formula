# Hosted bodies on circular orbits: the lead's synthesis

Carl's decision of 2026-12-22 (`CARLS_DECISION_2026-12-22_CIRCULAR_ORBITS.md`) asked whether the hosted word
HOSTED-LAW-STRIPPED, found for the radial plunge, holds on a circular orbit, where the host's pull is perpendicular to
the motion and turns once per orbit. Contract: `FROZEN_CRITERIA_CIRCULAR_ADDENDUM.md` (C1 to C6). Lanes: MBF7 (open;
`MBF7_circular_numerics/`, commits 1ea076e3f1 CANDIDATES alone, 3bfb031852 programs and outputs, bad9d8be29 RESULT and
DEPARTURES) and MBF8 (blind; `MBF8_circular_blind/`, commits 0ebc3ed418 CANDIDATES alone, 145d319a22 RESULT, code and
outputs).

Standing conditions. Information only, for mu_K = 0. P9 is not evaluated. No gate word moves, and the hosted rows keep
their static grading (Carl's decision 2026-12-05c). kappa = 1/2, 5.41 and L* are FITTED. The footings (canonical a0 =
9.3603e-11, alt 1.1312e-10 m/s^2) are never pooled. The charge is cold dark energy, never a particle. Nothing here says
the data favour the framework.

## 0. The answer

**Every run that finished, in both lanes, on both readings and both footings, strips, exactly as the plunge does.** At
the physical rate the push turns by only Omega t_f = 0.003 to 0.17 rad while the charge leaves. The share is even in
Omega, so the circular orbit is the plunge to second order. Measured against each code's own rotation-off run, the
difference is at most 2.1e-4 (MBF7) and 0.005 (MBF8, multi-stream) at the same time. No run keeps the law and none ends
PARTIAL. The only charge kept anywhere is in a boost run far outside the physical range (section 4).

**The frozen circular word is NOT EVALUABLE on both readings**, so the frozen sentence "the hosted word covers both
geometries" does not yet apply. What is missing:
- **Multi-stream:** both lanes say CIRCULAR-STRIPPED at every point. But at the wide binary's 10 kAU their shares differ
  by 0.069 (canonical) and 0.062 (alt), beyond the 0.05 line. The whole difference is the held core: each lane's wide
  binary ends at its own core's charge, and the cores differ (section 2). **Added after the first version (POST HOC):**
  MBF8 rerun with MBF7's 0.3 r_M core ends within 0.019 (canonical) and 0.021 (alt) of MBF7, with the same word
  (`MBF8_matched_core_check/RESULT.md`). The gap was the core's radius. By Carl's decision of 2026-12-22
  (`CARLS_DECISION_2026-12-22_MATCHED_CORE_INFORMATION.md`) that pair stays information and is not adopted as the comparison, so the frozen
  word stands as stated.
- **Single-stream with the host's charge streaming past:** MBF7 loses the hold solve for the wide binary on both
  footings (shares 0.49 to 0.50 at 10 kAU and falling). MBF8 steps through a lost hold solve with a fallback and strips.
  Different words, so NOT EVALUABLE (section 3).

Said plainly: the circular orbit does not overturn HOSTED-LAW-STRIPPED anywhere it was evaluated, and nothing in either
lane points to a kept charge. The hosted word covers the circular orbit in substance. It does not cover it by the frozen
lines: Carl kept the matched-core pair as information (2026-12-22), and the single-stream wide binary with the stream
is not settled.

## 1. Checks by the lead

- Every commit of both lanes touches only its own folder. MBF8's outputs were added with `git add -f` because of the
  repository's `out/` ignore rule; its compiled library and logs stay untracked. The privacy scan of both folders is
  clean.
- Rerunning `mbf7_aggregate.py` gives output identical to the committed `mbf7_aggregate.out`. Rerunning MBF8's
  `analyze.py` reproduces `RESULT_TABLES.md` and `summary.json` byte for byte.
- Controls, as each lane reports them and as the tables show:
  - C-C3, held at rest: 0 in both lanes;
  - C-C2, push off: at most 2.1e-3 (MBF7) and 0.012 (MBF8), inside 0.02;
  - C-C4, mirror: to the stored digits (MBF7) and 2e-8 (MBF8);
  - both mutation twins fail C-C3, as required;
  - convergence within 0.03 in both lanes at the compared radii.
- **C-C1, rotation off, against the plunge.**
  - MBF7 against MBF5: 16 of 16 pass (0.0002 at the end, at most 0.0038 over the history).
  - MBF8 against MBF6, compared by the lead: Pal 4 passes in every reading, and so does the wide binary in single-stream
    with the stream off (0.169 against 0.166 canonical, 0.140 against 0.170 alt). It fails at the wide binary in
    multi-stream (0.169 / 0.140 against 0.225 / 0.231) and in single-stream with the stream (0.168 / 0.140 against
    about 0). By the frozen line MBF8's circular word is NOT EVALUABLE until the term is found. The term is the held
    core (section 2). It is the same in MBF8's circular and plunge runs, so MBF8's own circular-minus-plunge comparison
    stands.

## 2. The wide binary's share is its held core's charge

| code | held core (r_M) | what enters the core | share at 10 kAU at the end, canonical / alt |
|---|---|---|---|
| MBF5 (plunge; MBF7 copies it) | 0.3 | kept rigid; nothing released | 0.237 / 0.202 (MBF7 circular 0.2370 / 0.2019) |
| MBF6 (plunge, blind) | 0.2 | added to the core (MBF6 DEPARTURES 4; 0.2 per cent of the charge inside 10 kAU) | 0.225 / 0.231, still falling 1 to 2 per cent per T |
| MBF8 (circular and plunge, blind) | 0.25, on the grid's cells | removed from the run | 0.168 / 0.140, exactly the core's own share |

- MBF7 states that its wide binary's share is "the rigid core's own held charge (MBF5 DEPARTURES 5), an upper bound".
- MBF8 states that f cannot fall below its core's share, 0.168 (canonical) and 0.140 (alt), so f at that value means
  every mobile part of the charge has left; every one of its wide-binary runs ends there.
- MBF5's core-size scan (`MBF5_hosted_numerics/mbf5_aggregate.out`, point mass) shows the end share tracking the core.
  At 1.26 r_M (about 12 kAU) it is 0.043 (0.1 r_M), 0.077 (0.15), 0.240 (0.3), 0.463 (0.45). MBF8's 0.168 at 10 kAU with
  0.25 r_M lies between the 0.15 and 0.3 values. (Corrected: the first version of this file gave these numbers as
  10 kAU.)
  MBF8's own smaller core (0.15 r_M) moves its share by up to 0.11 while the charge leaves.
- MBF6 ends higher than its own core's share (0.106 / 0.087 at 10 kAU, computed by the lead from its stored state) because mobile charge inside r_s = 4.9 /
  4.4 kAU was still leaving when its runs stopped at 10 T (its RESULT section 0).

So the lanes' difference at 10 kAU is a set-up choice that the frozen text left to each lane ("the blind lane states
its own core"). The r_s line already sets the core aside ("reported as set by the core"); the f line does not. Whether
to read the core's own charge out of the f line is a reading for Carl. If it is read out, the multi-stream word is
CIRCULAR-STRIPPED on both footings in both lanes. RESULT_HOSTED.md H5a already calls the same remnant a core artefact.

**Matched-core check (added later, POST HOC; `MBF8_matched_core_check/`).** MBF8's solver, unchanged, was rerun with a
0.3 r_M core, under lines committed alone first (60c40a5cf5). At 10 kAU it ends at 0.2184 (canonical) and 0.1813 (alt),
its new core's own share, against MBF7's 0.2370 and 0.2019: within 0.05 on both footings, the same word, L1 and L2 MET.
By an estimate from MBF5's stored static state, about 0.005 of the remaining 0.02 is the cores' own charge (a sphere
against a staircase of cells). The rest is charge that MBF7's rigid core keeps outside its surface, where MBF8 removes
charge that enters a core cell.

## 3. Single-stream with the host's charge streaming past

| lane | wide binary | Pal 4 |
|---|---|---|
| MBF7 (stream across the push at w) | hold solve lost at 0.86 / 0.90 t_M; f at 10 kAU 0.493 / 0.498 and falling about 0.7 per t_M; a retry with MBF5's Newton fails at the same moment | canonical: lost at 3.87 t_M on the production grid; with the retry, or at nphi 16, it strips (post hoc); alt: STRIPPED |
| MBF8 (stream entering through one face, as frozen) | 1 to 2 steps with no hold solution at about 0.08 t_M, stepped through by keeping the last fields; ends at its core floor, STRIPPED | STRIPPED |

- MBF7 finds the wide binary's needed monopole flux plus the host's own share passes the cap a0, which is the cause MBF5
  gave for its own losses. MBF5's plunge of the wide binary alt with the stream also lost the hold solve, at 0.74 t_M.
  So for the wide binary either the exact law has no Xi there, or the grid is too coarse; nphi 16 reruns, about 2 hours
  each at this load, would tell them apart.
- **nphi 16 reruns (added later, POST HOC; `MBF7_nphi16_check/`, lines 607c18586e committed first).** MBF7's solver,
  unchanged, at nphi 16 loses the wide binary's hold solve sooner: 0.792 t_M (canonical) and 0.830 t_M (alt), against
  0.858 and 0.900. It fails at the same shell just outside the core, with a slightly larger flux needed. Before the loss
  the two grids agree to 0.002 at 10 kAU. N1 is MISSED on both footings, in a case the frozen lines did not name (more
  than 0.05 t_M earlier). No azimuthal grid limit is in sight. The radial grid next to the core, the core's rule and
  MBF8's stepping rule are not tested. The item stays open.
- MBF8's stream-on times are set by its box, not the body: the stream's front moves at about w/2 from the face and
  strips on arrival. Its fallback (fields kept from the last step) carries the run through the same kind of failure
  MBF7 stops at.
- Both lanes agree that the sweep strips faster than the push alone wherever the solve survives.

## 4. Boost scan (information)

- MBF8, Pal 4 at N = 6 (P_b = 64.7 t_M, Omega_b t_f = 1.05): gone and settled at 0.41 P_b, as the plunge.
- MBF7: N = 6 and 20 for Pal 4, N = 6 and 2 for the wide binary: the plunge's share.
- MBF7, Pal 4 at N = 2 (Omega_b / omega = 1.1 at r_h, 2.0 at 2 r_h): the charge drains to 0.21 / 0.44 by 20 t_M and comes
  back to 0.64 / 0.51 at 31 t_M, still rising and not settled when the wall cap stopped it. That run carries no tidal
  term and its centrifugal term exceeds the push; it is no model of a real orbit. The physical rates are 70 to 900
  times too slow for it (Omega / omega(r) = 0.001 to 0.015).

## 5. The turning, against the coordinating session's estimate

The estimate was a turning of about 0.5 degrees (wide binary), 2.5 (Pal 4) and 10 to 15 (Draco) while the charge
leaves, from k sqrt(2 r / R0) rad with k = 2 to 2.6 (the plunge's t_f in units of sqrt(2 r / g)). MBF8 measures Omega
t_f = 0.0034 rad (0.2 degrees) and 0.0175 rad (1.0 degree), with its stripping time about 1 sqrt(2 r / g); MBF7 gives
0.006 to 0.17 rad with MBF5's longer t_f. The ratios are the factor k. No Coriolis or tidal term is needed to explain
any difference: the circular runs equal the plunge. Against the addendum's expectation (differences within a few times
(Omega t_f)^2): MBF7 meets it (2.1e-4 against 1.8e-4 at the wide binary; 9e-5 against 2e-3 at Pal 4). MBF8 meets it at
Pal 4 (1e-4 against 3e-4) and in single-stream; its multi-stream wide binary differs by up to 0.005, far above
(Omega t_f)^2 = 1e-5, which MBF8 attributes to comparing records sampled at different times while the charge
oscillates with a period of about 0.1 t_M. The lead has not checked that.

## 6. Members of clusters and groups (G13a, G10): information, no row graded

By x_e and Omega t_f, typical members sit inside what was run. A galaxy of 1e10 to 1e11 Msun orbiting at 300 to
500 kpc in a cluster (g_ext about 1e-10 m/s^2, x_e 0.9 to 1.1) has its law edge at about 4 to 12 kpc, Omega t_f about
0.4 to 0.5 and Omega / omega(r) about 0.1 to 0.15. A group member (1e10 Msun at 200 kpc, g_ext about 1e-11 m/s^2,
x_e about 0.1) has Omega t_f about 0.8 and Omega / omega(r) about 0.24. These are the lead's order-of-magnitude
estimates, not runs. The systems run cover x_e 0.084 to 1.90. The boost runs at N = 6 and 20 (Omega_b t_f about 0.3
to 1; Omega_b / omega up to 0.72 at Pal 4 and 1.3 at the wide binary's 20 kAU) all strip, and so does the wide binary
at N = 2 (Omega_b / omega up to 3.9). So the runs bound the same mechanism for typical members: they are stripped. The
one charge that came back was Pal 4 at N = 2 (Omega_b / omega 1.1 to 2.0), not settled, with no tidal term. For a
member to get there its law edge would have to be about as large as its orbit, where tides act and that run is not a
model. No row is graded; the hosted rows keep their static grading.

## 7. What the words bear on (for Carl)

- **The hosted word.** Not overturned by circular orbits. It covers them in substance; formally, after the two missing
  items in section 0.
- **H5a, wide binaries:** unchanged. The circular share is the plunge's, and at the wide binary both are the held core's
  charge.
- **H5c, clusters (DOES-NOT-ORDER), H5d, dwarfs (WORSE), H5e, L*:** unchanged. Pal 4, Pal 3 and Draco are gone on the
  orbit as in the plunge.
- **Eccentric orbits:** the plunge (no turning) and the circular orbit (slow turning) give the same share, and the boost
  scan strips up to Omega_b / omega of about 0.7. A real eccentric orbit turns fastest at pericentre, where its rate is
  still far below the body's own frequencies for these systems, so it lies between the brackets.
- **Rows,** as in `RESULT_HOSTED.md` section 5: G2 and G15 not rescued; G6 still passes on Newton with the L* floor
  unanchored; G1 and G3 stand; G12 unchanged (the Milky Way is the host); the dwarfs worse; the members of G13a and G10
  bounded as in section 6 (information). No gate word moves.

## 8. Not run

- MBF7: the wide binary's core scan; Pal 4's finer radial-polar check; the wide-binary boost at N = 20; the host's
  tidal term T. (The nphi 16 reruns of the wide binary's single-stream runs with the stream were run later, POST HOC:
  `MBF7_nphi16_check/`.)
- MBF8: Pal 3 and Draco; the boost at N = 20 and 2; switch T; the momentum-sticky bracket; S-ISO; a start with the
  stream already filling the box.
- The lanes' held cores were matched later, POST HOC, in `MBF8_matched_core_check/` (MBF8 at 0.3 r_M). The rule at the
  core's surface was not matched.
