# MBF, the moving body through form B's clock: the lead's synthesis of 2026-12-22

This file gathers the extensions after the hosted result (origin 2e7ac6d077): circular orbits, the co-falling start
(part A), isolated galaxies (part B), the co-falling sum rule and the layer claim. It joins them to the NWT synthesis and
names one tension in the record. It changes no earlier word.

Standing conditions. Information only, for mu_K = 0. P9 is not evaluated. No gate word moves, and the hosted rows keep
their static grading (Carl's decision 2026-12-05c). kappa = 1/2, 5.41 and L* are FITTED. The footings (canonical a0 =
9.3603e-11, alt 1.1312e-10 m/s^2) are never pooled. The charge is cold dark energy, never a particle. Nothing here says
the data favour the framework, and nothing here says form B keeps or loses the law in motion.

## 0. The answer

At mu_K = 0, a body that falls freely in a host has no state in which it keeps its charge, whatever the geometry and
whatever the start.
- **Radial plunge** (hosted result): the charge is stripped, HOSTED-LAW-STRIPPED, both readings, both footings.
- **Circular orbit:** every finished run strips exactly as the plunge does; the frozen word is NOT EVALUABLE on two
  named items (`RESULT_CIRCULAR.md`). A later POST HOC matched-core run shows the multi-stream gap was the core's
  radius (`MBF8_matched_core_check/RESULT.md`); by Carl's decision of 2026-12-22 it stays information, so the frozen
  word stands. The single-stream item stays open.
- **Starting already co-falling** (part A): no co-falling state lasts. The wide binary has none to start from; Pal 4's
  erodes and breaks up within about one stripping time. The frozen word is NOT EVALUABLE (`RESULT_START.md`).
- **The sum rule:** a carried charge costs the unit exactly the Galactic pull it adds to the binary (SUM-RULE-HOLDS). At
  the smallest boost that would make DR4's wide binaries consistent, the Milky Way's curve gets a new row against form
  B (DOOR-SHUT on both footings under the corrected identification; under the literal line, shut on canonical and open
  on alt).
- **The layer claim** (MBF15): the co-falling layer cannot move with the body (LAYER-CLAIM-HOLDS), and part A agrees.

Isolated galaxies are the one place the carried branch is not closed. In every reading the static outside pull equals
the push (PUSH-EQUALS-EFE), and isolated galaxies are exposed to it (ISOLATED-EXPOSED). But a galaxy's own charge, with
its back-reaction, is kept at the Milky Way's graded field, so the exposure is an upper bound (`RESULT_ISOLATED.md`).

## 1. Words by extension

| extension | contract (local commit) | lanes | word | file |
|---|---|---|---|---|
| circular orbits | `FROZEN_CRITERIA_CIRCULAR_ADDENDUM.md` (fc5c3c9c13), after Carl's decision (49a4b44efd) | MBF7 open, MBF8 blind | every finished run STRIPPED, as the plunge; frozen word NOT EVALUABLE (multi-stream: held-core term at the wide binary; single-stream: MBF7 loses the wide binary's hold solve with the stream) | `RESULT_CIRCULAR.md` |
| part A, co-falling start | `FROZEN_CRITERIA_START_AND_ISOLATED_ADDENDUM.md` (5db076a1ab) | MBF9 open, MBF10 blind | NOT EVALUABLE in both lanes; no co-falling state at the wide binary; Pal 4 erodes, and its words differ (MBF9 UNSTABLE, MBF10 none after the layer's negative half clumps) | `RESULT_START.md` |
| part B, isolated galaxies | the same file | MBF11 open, MBF12 blind | PUSH-EQUALS-EFE; ISOLATED-EXPOSED in every reading and footing; reading (iii) counts NOT AGREED (input differs); B-3 SCALING-FAILS (open lane only) | `RESULT_ISOLATED.md` |
| sum rule | `FROZEN_CRITERIA_SUM_RULE_ADDENDUM.md` (78611373ba), erratum 294aee6ebb | MBF13 open, MBF14 blind | SUM-RULE-HOLDS, the lanes agree; door as in section 3 | `MBF13_sum_rule/RESULT.md`, `MBF14_sum_rule_blind/RESULT.md` |
| layer claim | `FROZEN_CRITERIA_LAYER_CLAIM_ADDENDUM.md` (0e94fa6864) | MBF15 | LAYER-CLAIM-HOLDS, CO-FALLING-NOT-EQUILIBRIUM; sourcing bound BITES at the wide binary, CLEAR for Pal 4, Pal 3 and Draco; AGREES-WITH-PART-A | `MBF15_layer_jump/RESULT.md`, `RESULT_START.md` section 5 |

Part A's phase 2 (the co-falling state on a circular orbit) was not run, by the lead's decision after the circular
lanes reported: it cannot move a part A word (`RESULT_START.md` section 6).

## 2. Circular orbits

- At the physical rate the push turns by Omega t_f = 0.003 to 0.17 rad while the charge leaves. The share is even in
  Omega, so a circular orbit is the plunge to second order. Each code's circular run differs from its own rotation-off
  run by at most 2.1e-4 (MBF7) and 0.005 (MBF8).
- The coordinating session's estimate of the turning (about 0.5, 2.5 and 10 to 15 degrees for the wide binary, Pal 4
  and Draco) differs from MBF8's measurement (0.2 and 1.0 degrees) by the factor k = t_f / sqrt(2 r / g) that each
  used. No Coriolis or tidal term is needed.
- Of the two missing items, the multi-stream one is a set-up difference: each lane's wide binary ends at its own held
  core's charge (0.237 / 0.202 with a 0.3 r_M core; 0.168 / 0.140 with 0.25 r_M), as MBF5's core-size scan predicts.
  Whether to read the core's own charge out of the f line is a reading for Carl.
- Matched-core check (added later, POST HOC, lines 60c40a5cf5 committed first): MBF8 rerun with MBF7's 0.3 r_M core ends
  at 0.2184 / 0.1813 at 10 kAU against MBF7's 0.2370 / 0.2019, within 0.05 with the same word on both footings. The
  multi-stream gap was the core's radius. By Carl's decision of 2026-12-22 (`CARLS_DECISION_2026-12-22_MATCHED_CORE_INFORMATION.md`) this
  pair stays information and is not adopted as the comparison; the frozen circular word stays NOT EVALUABLE.
- The single-stream one is real and open: with the host's charge streaming past, the wide binary's hold equation may
  have no solution in the exact law. MBF5's plunge met the same loss. A later POST HOC rerun at nphi 16
  (`MBF7_nphi16_check/`) loses it sooner (0.792 / 0.830 t_M against 0.858 / 0.900), at the same shell beside the core:
  no azimuthal grid limit is in sight. The radial grid there, the core's rule and MBF8's stepping rule are not tested.
- The only kept charge is in a boost run far outside the physical range (Pal 4 at Omega_b / omega of 1.1 to 2.0, not
  settled, no tidal term).
- Members of clusters and groups (G13a, G10), information: by x_e and Omega t_f, typical members sit inside the range
  that was run, all of which strips (`RESULT_CIRCULAR.md` section 6).

## 3. The sum rule and the Milky Way door

- (G_eff/G)(A/g_ext) = 1 for any carried share, in the near-zone monopole, when the host is held. Only a tracer with no
  charge of its own keeps the full Galactic pull, and its binaries are Newtonian.
- The door, at the smallest boost that makes DR4's wide binaries consistent:
  - literal frozen line: canonical DOOR-SHUT-BY-SUM-RULE; alt DOOR-OPEN, with a gap of 0.43 sigma;
  - corrected identification (k = 1/gamma_v; erratum, POST HOC): DOOR-SHUT on both footings.
- **The coordinating session's own run against MBF13.** The two differ in input, not in method. The session's run used
  the MGR1 ring speeds (our own curve, information only under Carl's 2026-12-21b), scored by the full-covariance chi^2
  difference with the baryon scale free. MBF13 used `g12_rule.py`'s votes of published rows, with its rule frozen
  before any number. Both find that the full co-falling boost fails widely. The frozen addendum's phrase "gap <= -9,
  the scorer's own line" was imprecise; MBF13 resolved it in its plan.

## 4. The layer claim and the flow loophole

- The layer at the edge of the co-falling sphere cannot move with the body: every element lags, away from the host. A
  zone of charge with no layer must shear. The sourcing bound F_out = a0 x_e (1 - 3 cos theta)/(1 + x_e), with
  |F| < a0, bites at the wide binary: 45 to 53 per cent of the sphere's surface cannot carry the layer. MBF10's
  analytic poles (-1.31 / +2.62 a0 on canonical) are exactly this formula at cos theta = +-1.
- Flow loophole, an estimate (`MBF15_layer_jump/ADDENDUM_FLOW_LOOPHOLE.md`, POST HOC): a steady flow through the
  layer cannot take its place for stars, Pal 4, Pal 3 or Draco on either footing. The charge needed is 840 to 5.7e5
  times what the host's held density can supply in a layer as thick as the sphere, and focusing adds less than 1/300.
  For galaxies the estimate gives about 15 and does not close the loophole.

## 5. An intermediate mu_K is not an open door

The record already bounds it from both sides and gives it no finite reach: isolated-galaxy lensing sets mu_K < 0.1 per
Mpc and Blanchet-Skordis mu_K <= 14.8 h/Mpc (`covariant_push_2026_10_22/V3_FULL_PICTURE.md` lines 40-41). With the
quadratic K, BBN needs mu_K >= 1.84e8 h/Mpc, and the DBI K that fixes BBN does not fix growth (lines 160-161). And the
static dust is attractive inside the well and then oscillates, with no finite reach (lines 130-131).

## 6. Joins with the SYN lanes (another session's, origin 6e65f4b546)

- SYN16: real discs stay flat only if the co-falling part reaches at least 1.5 to 2 times sqrt(G M_b / g_out); a
  sphere of r_t,law passes. Part A finds no lasting co-falling part of any size for stars and clusters, so that
  requirement is not met by any state found here. For galaxies it is not tested here.
- SYN17: taking the outside pull out of the law everywhere costs no gate.
- SYN16's "ending a neighbour's pull at its R_3" is ruled out by its frozen lines but is FRAGILE; quote it only with that
  label.
- No field profile of a co-falling state is offered to that session: part A found none that lasts.

## 7. The join with the NWT synthesis, and one tension

**Join.** `../NWT_new_ways_to_a_theory/SYNTHESIS.md` line 89 says the edge-on discs leave two branches: the lump is
nearly gone, or it shares the law's pull. Its line 97 (requirement 2) says the same as a requirement. MBF at mu_K = 0 is
the action's own answer to that choice:
- a held lump never shares the host's pull (the hosted result's T3; the sum rule: the host pulls only the baryons);
- a carried lump costs the unit the same pull (it falls at g/B), and it is not an equilibrium for stars and clusters
  (MBF15 and the flow estimate).

So for hosted stars and clusters only "nearly gone" is open. For galaxies the carried branch is not closed: the flow
estimate does not close it, and MBF11's B-3 keeps the charge at the Milky Way's graded field.

**Tension (stated, nothing changed).**
- The rules: `../NWT_new_ways_to_a_theory/SYNTHESIS.md` line 7 quotes PAPER72, "There is no external field effect"
  (also EFR1 RESULT lines 61-62; EFH1 RESULT line 29).
- The grading: `RESULT_HOSTED.md` lines 55-56 say the static external-field truncation "is what the hosted rows were
  graded with", and lines 168-170 repeat it.
- Both are true as descriptions. The rules have no external field effect, but the graded numbers of G1, G2 and G15, G6
  (D10) and G12 carry the action's static outside pull (`../SYN_joins_and_outside_equations/SYN17_no_outside_pull/RESULT.md`
  table lines 25-28). SYN17 finds that removing it costs no gate.
- Consequence for MBF: HOSTED-LAW-STRIPPED is measured against the static EFE state, that is against the numbers as
  graded, not against the rules. Against the rules (the law kept, cut only by tides) the free-fall answer is further
  away, not closer.

## 8. Not run, and open

- Circular: the radial grid and the core's rule beside the wide binary's core in MBF7's single-stream runs with the
  stream; the tidal term; boosts at N = 2 and 20 for the wide binary in MBF8. (Run later, POST HOC: the matched-core
  comparison, `MBF8_matched_core_check/`; the nphi 16 reruns, `MBF7_nphi16_check/`.)
- Part A: phase 2; MBF9's clump check; MBF9's evolution of the alt construction at R_eff = 1.25 r_M.
- Part B: B-3 in the blind lane; a common baryon field for reading (iii).
- P9 and any mu_K > 0.
- No gate word moves. The hosted rows keep their static grading.
