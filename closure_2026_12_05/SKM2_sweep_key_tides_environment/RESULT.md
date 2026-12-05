# SKM2 result: "tidally disturbed AND high gpar" separates the swept systems; it is a candidate, not blind, and the first out-of-sample case leans against it

Criteria `FROZEN_CRITERIA.md` (committed alone, local 1d51559ba4). Script committed before the first run (local
65898025b9). kappa = 1/2 and 5.41 FITTED. Footings never pooled. CQ2 UNDECIDED. Adopts nothing. **FEATURE CHOSEN WITH
KNOWLEDGE OF THE SWEEP SET.** Survivors are mutations to audit, never results. No line here says the data confirm,
support or rule out a theory.

## Primary word: KEYS FOUND (CANDIDATES), canonical and alt (F2, T_imaging). Gates K1, K2 pass; the MUTATE (tidal flag shuffled) gives 0 survivors, so it bites.

| family / reading | canonical | alt |
|---|---|---|
| F2 (tidal AND X > X_c), T_imaging (primary) | **12 survivors, p_null < 0.0005** | **12, p_null < 0.0005** |
| F2, T_loose | 12 (the same keys) | 12 |
| F2, T_strict | 0 (DF2 is not flagged) | 0 |
| F1 (tidal flag alone) | 0: Sagittarius, Hercules, Bootes III and others keep the boost | 0 |
| F3 (tidal OR X), F4 (host type AND X) | 0 | 0 |
| F5 (orbital phase) | NOT EVALUABLE: only NGC 147 has an orbit | same |
| keys tried / chance survivors expected | 2,739 / 0.0 | 2,739 / 0.0 |

Variants: V-known and V-noSPARC keep the same 12 F2 survivors. F4 gains 1 to 3 survivors only when the SPARC members or
the unknowns are dropped.

**What the survivors are.** The best key is A^2 B^-2 C^2 = gpar^2, margin +0.85 / +0.77 dex. Third is A B^-1 C, which is
gpar itself:

  gpar = A C / B = G M / (r Vh^2),

the body-deflection parameter of XF1. The candidate key reads:

> **A tidally disturbed hosted system with gpar above about 0.005 is swept (Newtonian on its stars); every other hosted
> system keeps the boost.**

Among the 21 tidally flagged systems, NGC 147 (0.042), DF2 (0.0092 / 0.0083) and DF4 (0.0086 / 0.0078) have the three
highest gpar. Every KEEP system with a tidal flag has 0.0032 or less (Leo I 0.0032, Sagittarius 0.0022, Sculptor
0.0013, then 5e-4 down to 2e-6).

## How much the significance can be trusted (POST HOC, `skm2_conditional_null_info.py` / `.out`)

- **The frozen null overstates it.** It permutes labels over all 119 labelled systems, so most of its p comes from the
  chance that all three SWEEP systems land among the 21 tidal ones. That is the very fact the flag was chosen
  knowing.
- **The null conditional on the flag.** Every choice of 3 of the 21 tidal systems as SWEEP, 1,330 in all, was graded:
  - 35 choices give any survivor (p = 0.026);
  - 11 give at least the real 12 survivors (p = 0.008).

  So, given the flag, it is still unlikely that the three that read Newtonian are the three with the largest gpar by
  chance.
- **But the key hangs on one contested flag.** Under T_strict, DF2 is not flagged (Golini+24 find no tidal feature
  down to 30.9 mag/arcsec^2), and the family has no survivor.
- **gpar mostly tracks stellar mass here.** NGC 147, DF2 and DF4 are also the most massive tidal systems. A plain
  "massive and tidally disturbed" key would do much the same. The grammar cannot tell the two apart.

## The first out-of-sample case leans against it

NGC 205 is tidally flagged (S-shaped isophotes) and was not used: its label is NONE. Its gpar is the highest of all,
0.094, so the candidate says swept. Its data:
- the static state fits it (z = -0.03 canonical, -0.29 alt);
- the swept state under-predicts it by 1.2 / 1.1 sigma.

That is not a contradiction at 2 sigma, but it points the wrong way.

## What would test it

A frozen audit lane before any further data:
1. Re-derive the tidal flags blind to the residuals.
2. Collect tidally disturbed, massive hosted dwarfs outside this sample with published dispersions (e.g. M32, NGC 205
   with better kinematics, LMC / SMC-class objects, tidal dwarfs around other hosts), and predict Newton for each before
   reading its dispersion.
3. Ask whether the action can give a sweep that needs both tides and large gpar. XF1 found the sweep is weakest, not
   strongest, for large gpar, so the sign is a puzzle in its own right.

## Files

`FROZEN_CRITERIA.md`, `skm2.py`, `skm2.out` / `.json`, `skm2_MUTATE.out` / `.json`, `skm2_conditional_null_info.py` / `.out`.
