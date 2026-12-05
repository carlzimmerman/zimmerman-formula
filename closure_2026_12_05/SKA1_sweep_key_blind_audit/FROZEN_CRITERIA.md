# SKA1 frozen criteria: a blind audit of SKM2's candidate sweep key

Frozen 2026-12-05 on the owner's "Start the audit". Committed alone, before any SKA1 agent, script or number.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 ADOPTED; CQ2 UNDECIDED. Adopts nothing. No line here
says the data confirm, support or rule out a theory.

## The key under audit (frozen now, from SKM2 `closure_2026_12_05/SKM2_sweep_key_tides_environment/RESULT.md`)

> **K\***: a hosted system is SWEPT (Newtonian on its stars) if it shows a published tidal disruption signature
> (T = 1) AND gpar = G M / (r Vh^2) > 0.005. Every other hosted system is KEPT (the boost).

- 0.005 is the geometric midpoint of SKM2's gap, between 0.0032 (the highest KEPT tidal system, Leo I) and 0.0078 (the
  lowest SWEPT one, DF4 alt).
- r is (4/3) R_e, M the stellar mass, and Vh the host's speed as SKM1 defines it.

## Part A: blind tidal flags (in-sample check)

- **The agent.** An independent Opus agent receives:
  - a shuffled list of names: SKM2's 119 labelled systems, NGC 205, and the Part B systems;
  - the protocol below.

  It is given no residuals, no labels, no dispersions, no masses, and no statement of the hypothesis.
- **Protocol.** T = 1 if a peer-reviewed paper reports tidal tails, tidal streams, S-shaped or twisted outer isophotes,
  or tidal debris attributed to the host, from imaging. Kinematic-only claims do not count. A claim later disputed by a
  deeper search counts as 1 only if the deeper search did not rule it out explicitly. The agent returns T and one
  reference per system.
- **Check.** SKM2's F2 is re-run with the blind flags, on SKM2's systems, labels and features, imported unchanged.
  - **IN-SAMPLE HOLDS** if K\* (gpar > 0.005) separates SWEEP from KEEP with the blind flags.
  - **IN-SAMPLE FAILS** otherwise. The flags that changed are printed.

## Part B: out of sample, predictions committed before any dispersion is read

- **Candidate collection (a second Opus agent).** Hosted dwarfs outside SKM2's sample, for example:
  - M32;
  - M81-group dwarfs (F8D1, BK5N, KDG 61, ...);
  - Cen A group dwarfs;
  - satellites of other nearby hosts;
  - group and cluster dwarfs with tidal features (MATLAS, Fornax, Virgo).

  Each must have a published stellar velocity dispersion (only its reference is returned, never the value), plus a
  stellar mass, R_e, host identity, distance to the host (projected allowed), and the host's circular speed or mass.
  The agent is told not to choose systems by their dispersion.
- **Flags.** The Part A agent flags these systems blind, with the same protocol, inside the same shuffled list.
- **Prediction.** For each system, K\* gives SWEPT or KEPT, and the lane computes both predicted dispersions:
  - swept: sigma_N^2 = r g_N(r) / 3;
  - kept: sigma_B^2 = r nu((g_N + g_e) / a0) g_N(r) / 3, the record's standard external-field recipe (CFG820's form),
    where g_N = G M / r^2 at r = (4/3) R_e, g_e = Vh^2 / d, and nu(y) = 1/2 + sqrt(1/4 + 1/y).

  These are written to `predictions.json` and **committed before the third agent runs.**
- **Dispersions (a third Opus agent).** Given only the reference list, it returns sigma_obs and its error for each
  system.
- **Per system:**
  - z_kept = 2 ln(sigma_obs / sigma_B) / (2 e / sigma_obs), and z_swept the same with sigma_N.
  - A system is **decisive** if one state lies within 2 sigma and the other outside it.
  - The key **agrees** if the state it predicted is the one inside.

## Words (per footing)

- **AUDIT PASSES**: at least 3 decisive systems, the key agrees in at least 80 % of them, and the in-sample check holds.
- **AUDIT FAILS**: the key agrees in 50 % or fewer of the decisive systems, or the in-sample check fails.
- **UNDECIDED**: anything else.
- **NOT EVALUABLE**: fewer than 3 decisive systems.

Reported beside the word:
- the decisive systems where K\* predicts SWEPT, which are the informative ones (a KEPT prediction agrees with the
  record's existing form);
- a plain-form baseline, "every hosted system KEPT", graded the same way. If the baseline does as well as K\*, the key
  adds nothing.

## Gates

- K1: the SKM2 reproduction. SKM2's own flags must give SKM2's 12 survivors and the same margins to 1e-12.
- K2: the prediction recipe. For a system with g_e = 0 it gives the isolated law; for g_e much larger than a0 it gives
  Newton times 1 / (g_e / a0) to 1 %.
- K3: predictions.json is committed before the dispersion agent is launched. The commit order is printed in RESULT.md.

## What this does not do

It does not derive K\* from the action, test the Solar System or the wide binaries, re-grade a scorecard row, or adopt
anything. Part B uses a simple global estimator, not RB2's full machinery. The estimator is the same for both states,
so the comparison between them is fair, but the absolute residuals are rough.
