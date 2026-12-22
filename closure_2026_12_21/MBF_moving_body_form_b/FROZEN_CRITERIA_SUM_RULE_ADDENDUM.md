# MBF sum-rule addendum: FROZEN CRITERIA for the co-falling sum rule and its consequences

This addendum was committed alone on 2026-12-22, before any script or number of this part. It was added under Carl's
request that the lane keep going. It extends the earlier addenda:
- `FROZEN_CRITERIA_HOSTED_ADDENDUM.md`;
- `FROZEN_CRITERIA_CIRCULAR_ADDENDUM.md`, local fc5c3c9c13;
- `FROZEN_CRITERIA_START_AND_ISOLATED_ADDENDUM.md`, local 5db076a1ab.

Where it is silent, they hold.

Standing conditions:
- information only, and only for mu_K = 0. P9 is not evaluated;
- no gate word moves, rows keep their grading, and the hosted rows keep their static grading (Carl's decision
  2026-12-05c);
- kappa = 1/2, 5.41 and L* are FITTED;
- the footings are never pooled;
- nothing here says the data favour the framework;
- README, STANDING, the flagship and the website are untouched.

The charge is cold dark energy, never a particle.

**Compute.** None of this part is a heavy run. It is algebra, Lean, and record numbers, plus the record's own scorers
re-run on scaled inputs (seconds each). The machine is heavily loaded.

## S1. The statement to be checked (not trusted)

Take a body with baryons M_b, inside a host whose charge is held at the body's place. The body is in a co-falling state
(MBF4 `RESULT.md` section 2; part A, A2): it carries charge M_D(R) inside a sphere of radius R, with the layer of charge
at R.

1. **Momentum.** The host pulls the baryons with M_b g_ext. Its pull on the held charge cancels (X-D5 / T3). The layer's
   net mass is zero. Total momentum of baryons and charge is kept (Bekenstein-Milgrom), so the unit falls at

       A = g_ext M_b / (M_b + M_D).

2. **Pull beyond R.** At separations beyond R the body pulls as M_b + M_D, so G_eff / G = (M_b + M_D) / M_b. This leaves
   aside the charge left behind outside R, whose pull the lanes must state.
3. **The sum rule.** Hence

       (G_eff / G) (A / g_ext) = 1.

4. **At R = r_t,law with the isolated charge.** MBF4 has (M_b + M_D) / M_b = 1 / mu_e, so A = mu_e g_ext, which is the
   host's Newtonian, baryons-only field.

The lanes check each step:
- whether the host's pull cancels on the charge only for a held host;
- the layer's mass;
- the pull of the left-behind charge;
- the assumption of rigid co-motion inside R;
- whether the rule holds for any R and any carried share, or only at r_t,law.

**Words:**
- **SUM-RULE-HOLDS:** the statement holds, with its conditions stated beside it.
- **SUM-RULE-FAILS:** with the step that is wrong and the term that breaks it.

## S2. Consequences (each flagged POST HOC; record numbers only; grade nothing that is not already graded)

### (a) Stars and the wide-binary door

**Assumption, stated.** Stars that trace the Milky Way's curve (Cepheids, giants, the Sun) sit in the same field as the
wide binaries. If the wide binaries co-fall and carry boost B = (M_b + M_D) / M_b, stars co-fall with the same B. At
R = r_t,law the factor 1 / mu_e does not depend on mass.

**What to report.** The drop in the stars' circular speed, V_law(R) (1 - B^(-1/2)):
- at the Sun's place;
- across the radii G12 grades;
- for three values of B:
  - **B_min:** the smallest boost for which the DR4 wide-binary reading is CONSISTENT at 2 sigma, 1.0425 canonical and
    1.0601 alt (from 1.1375 +- 0.0475 and 1.1575 +- 0.0487);
  - **B = 1 + Q_EFE / M_b:** the static-state share;
  - **B = 1 / mu_e:** the full co-falling value.

**The one-line question.** Can the co-falling state give wide binaries their boost without taking the same factor off
the Galactic acceleration of every star, the binaries' own centres of mass included?

**Door words, per footing:**
- **DOOR-SHUT-BY-SUM-RULE:** at B = B_min, re-running the record's own G12 scorer gives a vote against form B (gap <= -9,
  the scorer's own line). The scorer is `closure_2026_12_21/MGR1_milky_way_gate_rescore/g12_rule.py`, which applies
  Carl's decision 2026-12-21b; form B's stellar curve is scaled by B^(-1/2). Since every larger B drops the curve more,
  the door is then shut for every B that gives the wide binaries a CONSISTENT reading.
- **DOOR-OPEN:** otherwise, with the gap.
- **NOT EVALUABLE:** if the scorer cannot run on disk, with what is missing.

**Also stated:** whether the record holds any datum on the Galactic kinematics of wide-binary centres of mass against
single stars. If it holds none, say so.

### (b) Galaxies

Derive the relative acceleration of two co-falling galaxies:
- for equal galaxies, where it is expected to be A = G M_b / d^2, baryons only;
- for a small body near a large one, A = (G M_L / d^2) B_L / B_s, which is below Newton when B_s > B_L.

State the conditions, including whether each galaxy's field is held at the other's place.

Then list what the record holds on relative motions that this touches: pairs, groups (G10), the Local Group,
satellites. Give the files and lines. Grade nothing.

SYN15 (`closure_2026_12_21/SYN_joins_and_outside_equations/SYN15_law_alone_bends/RESULT.md`, origin 15755cd42e) is cited
as the reason the co-falling state matters for discs. It is information only.

### (c) A progenitor on its stream

A body that carries its charge falls at A = g / B_prog. Stars it sheds fall at g / B_star, with B_star = 1 if they are
stripped, or 1 / mu_e if they co-fall. Derive the drift between the progenitor and the stream track.
- **STREAM-DATUM-ON-RECORD:** the record holds a datum on a progenitor's place relative to its stream (Pal 5 and the
  tail lanes P5T1 and TTA1, for example). State what the datum says.
- **STREAM-DATUM-NOT-IN-RECORD:** it holds none. Say so and stop.

### (d) Rule 5

Compare the statement "a body's own extra pull and its host's extra pull never both act on it" with rule 5 as adopted.
Rule 5 is "Counted once", `closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md` line 26.
- **Words:** SAME / SPECIAL-CASE / UNRELATED / IN-CONFLICT.
- Quote the line, and change nothing.
- Do not say the rule is derived unless the texts match, and then with the conditions stated beside it: mu_K = 0, weak
  field, R = r_t,law.

### (e) The link

If the sum rule holds, state the following:
- **The link itself.** At mu_K = 0, a rotation curve that follows the law needs tracers that carry no charge of their
  own, and stripped stars have Newtonian wide binaries and a Newtonian Solar System without a screen length.
- **The count of fitted numbers** in each fold reading.
- **What the link costs:** the dwarfs (H5d), Pal 3 (H5c), and the DR4 wide-binary reading (H5a).

Nothing is adopted.

## S3. Lanes and rules

**MBF13_sum_rule** (Opus, open):
- reads anything on record;
- S1 in sympy and Lean: the theorem from the momentum balance and the layer's interior field, with a mutant twin that
  must fail;
- S2 (a) to (e).

**MBF14_sum_rule_blind** (Opus, blind):
- reads only V3_FULL_PICTURE lines 25-60, plus a neutral statement of the problem in its brief: a body of baryons M_b
  that carries charge M_D inside a sphere of radius R, with a layer of charge at R, in a host whose charge is held at
  the body's place;
- derives the fall rate and the pull beyond R for that body;
- does not read this addendum, any MBF file, RESULT_HOSTED.md, U1, KSD1 or MVS1;
- reports SUM-RULE-HOLDS or SUM-RULE-FAILS with its own formula.

**Agreement:** the same word and the same formula. If they differ, the cause is found, and the word is never averaged.

**Rules for both lanes:**
- CANDIDATES.md is committed alone before any number.
- Each lane runs at most 1 process at a time, nice'd.
- Commits use explicit paths inside the lane's folder only. The lanes do not push. History is never rewritten.

The lead folds the result into the synthesis after the other six lanes report. It does not interrupt them.
