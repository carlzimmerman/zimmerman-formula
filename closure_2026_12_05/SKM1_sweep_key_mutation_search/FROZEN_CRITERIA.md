# SKM1 frozen criteria: a mutation search for the sweep key (which hosted systems lose the boost?)

Frozen 2026-12-05 on the owner's "keep swinging bro we need more mutations to work with". Committed alone, before any
SKM1 script. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 ADOPTED; CQ2 UNDECIDED (MOVE withdrawn
2026-12-05). Adopts nothing. Survivors are CANDIDATES to audit, never results. No line here says the data confirm,
support or rule out a theory.

## Why this search

MVG1 (`closure_2026_12_05/MVG1_hosted_rows_under_move/`) graded the hosted systems in two states:
- the static state (keep the boost): the MW classical dwarfs, the Coma UDGs and the SPARC group members fit (FCG2: the
  members show no offset);
- the swept state (Newton on the stars): DF2 and DF4 fit.

Neither state fits all of them. A **sweep key** is a rule S: "a hosted system is swept if X > X_c", where X is a
monomial in the system's own quantities and X_c is one fitted constant. SKM1 enumerates such keys (the mutations) and
keeps those that put every labelled system in the state its data prefer.

## Systems and labels (inputs fixed now)

Sources, read only:
- MVG1's two runs `runs/mvg1_run_ON.json` (static) and `runs/mvg1_run_MOVE.json` (swept);
- FCG1's `fcg1.json` "members" (45 SPARC group members);
- RB2's inputs as copied in `mvg1_rb2.py` (DFG, VC, MH_1052).

Per footing.
- **Hosted dwarfs** (`per_system`, host MW or M31; `ul` and host "field" excluded):
  - static residual Delta_k = ON Delta["prim"], sd_k = ON sd["prim"];
  - swept residual Delta_s = MOVE Delta["prim"], sd_s = MOVE sd["prim"];
  - M = 10^logMstar, r = r12_pc, d = d_kpc, host speed Vh = RB2's VC (MW 200, M31 230 km/s).
- **Coma UDGs** (`coma.per_galaxy`):
  - residual E["prim"] / ln 10 in dex, sd sE / ln 10; ON is the static state and MOVE the swept one;
  - M = Ms, r = (4/3) Re, d = d_mean;
  - Vh = 1400 km/s, frozen now: Coma's line-of-sight dispersion of about 1000 km/s times sqrt 2 (round, from memory,
    PROVISIONAL). Variant V1 scales it by x 0.8 and x 1.2.
- **DF2, DF4** (`df`):
  - static E_B, e_B and swept E_N, e_N (taken from MOVE's E_B, which equals E_N there);
  - M = Ms, r = (4/3) Re, d = d_proj_kpc;
  - Vh = the law speed of MH_1052 = 1e11 Msun, (G M a0)^(1/4), per footing.
- **SPARC group members** (FCG1): M = 10^logMb, r = Rlast, d = d, Vh = Vh (FCG1's host law speed).

**Label rule** (z = Delta / sd):
- KEEP if z_s > 2 and |z_k| < |z_s|;
- SWEEP if |z_k| > 2 and |z_s| < |z_k|;
- otherwise NONE (no constraint).

SPARC members are labelled KEEP if G M / (r^2 a0) < 0.3 at r = Rlast. There the law and Newton differ by more than a
factor 2 in g, and FCG2 found no offset. The others are NONE.

## Features and keys

Three dimensionless features per system:
- A = G M / (r^2 a0), the internal Newtonian acceleration at r;
- B = Vh^2 / (d a0), the host's field;
- C = r / d.

A key is X = A^p B^q C^s with p, q, s each in {-2, -1, -1/2, 0, 1/2, 1, 2}, not all zero: 342 keys. The rule is
"swept if X > X_c".

A key **survives** on a footing if some X_c puts every SWEEP-labelled system above it and every KEEP-labelled system
below it. Its margin, min log X over the SWEEP systems minus max log X over the KEEP systems, must be > 0. The margin is
printed, and X_c is set at the midpoint.

## Null (look-elsewhere), frozen now

The labels are permuted among the labelled systems 2000 times (seed 20261205), keeping the numbers of SWEEP and KEEP,
and the survivors are counted each time. p_null is the fraction of permutations whose survivor count is at least the
real count.

## Words (per footing)

- **KEYS FOUND (CANDIDATES)**: survivors > 0 and p_null < 0.05.
- **CHANCE LEVEL**: survivors > 0 and p_null >= 0.05.
- **NO KEY IN THE GRAMMAR**: no survivor.
- **NOT EVALUABLE**: fewer than 2 SWEEP or fewer than 10 KEEP labels, or a gate fails.

## Gates

- K1 (planted key): relabel every system SWEEP if log(A^-1 B) is above its median and KEEP otherwise. The key
  A^-1 B must survive, and the run must still exit cleanly.
- K2 (sources): MVG1's ON per-system Delta equals RGD1's committed ON values to 1e-12 (the same run).
- MUTATE (separate output): the features are shuffled across systems (seed 1). The survivor count must then be at or
  below the null's 95th percentile. If it is not, the search does not bite.

## Variants (information)

- V1: the Coma Vh x 0.8 and x 1.2.
- V2: SPARC members excluded.
- V3: the label threshold z = 3 instead of 2.

## What this does not do

It does not derive any key from the action. It does not check a key against the Solar System, the wide binaries or the
globulars (L* screens those in every key). It does not re-grade a row or adopt anything. Each survivor is a mutation
to be audited by its own frozen lane.
