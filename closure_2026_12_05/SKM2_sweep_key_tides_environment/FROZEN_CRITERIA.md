# SKM2 frozen criteria: sweep-key mutation search with tides, host type and orbits

Frozen 2026-12-05 on the owner's "Start SKM2". Committed alone, before any SKM2 script. kappa = 1/2 and 5.41 FITTED.
Footings never pooled. Rule 6 and P9 ADOPTED; CQ2 UNDECIDED. Adopts nothing. Survivors are CANDIDATES to audit, never
results. No line here says the data confirm, support or rule out a theory.

## Not blind (stated first)

SKM1 (`closure_2026_12_05/SKM1_sweep_key_mutation_search/`, origin cadb2530cd) found no key in size, mass and host
field. The tidal flag was chosen for SKM2 because the lead already knew that NGC 147 and DF4 have published tidal
tails. The label-permutation null protects against chance within the grammar. It does not protect against that choice
of feature. Any survivor is reported with this flag: FEATURE CHOSEN WITH KNOWLEDGE OF THE SWEEP SET.

## Systems, labels and the SKM1 features

All taken unchanged from SKM1's code (imported read-only):
- the same systems;
- the same SWEEP / KEEP / NONE labels (z threshold 2);
- the same A (internal acceleration), B (host field) and C (r / d);
- the 342 monomials X = A^p B^q C^s.

Per footing, the SWEEP set is NGC 147, DF2 and DF4.

## New features (inputs frozen now; from an Opus literature look-up, 2026-12-05, arXiv ids in the session record)

**Tidal flag T.** "Published detection of tidal tails, streams, S-shaped isophotes or tidal debris", with three
readings.
- **T_strict** (uncontested imaging detection):
  - NGC 147, NGC 205, Andromeda I, Andromeda XXVII;
  - Bootes I, Bootes II, Bootes III, Hercules, Sagittarius, Ursa Major II;
  - DF4.
- **T_imaging (PRIMARY)**: T_strict plus contested or tentative imaging claims:
  - Andromeda XIX, Carina, Canes Venatici II, Grus I, Leo I, Leo V, Sculptor, Segue 1, Ursa Minor, Willman 1;
  - DF2.
- **T_loose**: T_imaging plus kinematic-only claims: Antlia II, Crater II.

Every other system has T = 0, including all Coma UDGs (explicit NO, Mowla+17) and all SPARC group members (not
searched).

Systems with an explicit published NO (used in variant V-known): NGC 185, Centaurus I, Coma Berenices, Draco, Fornax,
Horologium I, Leo II, Leo IV, Pisces II, Sextans, Tucana II, and the Coma UDGs.

**Host type H.**
- big galaxy: MW, M31;
- group: NGC 1052, and the SPARC group members;
- cluster: Coma.

**Orbit phase phi = r_now / r_peri.**
- MW dwarfs: from RB2's per-system "peri" (central) and "r_now_gc".
- NGC 147: 107 / 68 = 1.57 (Sohn+20, M31 1.5e12).
- NGC 185: 160 / 87 = 1.84.

No other system has an orbit. **DF2 and DF4 have none.**

## Key families (each: "swept if ...")

| family | rule | keys |
|---|---|---|
| F1 | T = 1 (tidal flag alone) | 1 per reading |
| F2 | T = 1 AND X > X_c | 342 per reading |
| F3 | T = 1 OR X > X_c | 342 per reading |
| F4 | H in G AND X > X_c, for G = {big galaxy, group} and G = {big, group, cluster} | 684 |
| F5 | phi < phi_c (recently past pericentre), on the systems with phi only | 1 |

Survival means the rule puts every SWEEP system in the swept state and every KEEP system in the kept state, for some
threshold. For F2 to F4 the threshold is the best margin among the systems the flag lets through; NONE-labelled
systems are ignored.

F5 is **NOT EVALUABLE by construction** unless at least 2 SWEEP systems have phi. Only NGC 147 does. It is printed
with that word.

## Null and words

- **Null:** labels permuted among the labelled systems 2000 times (seed 20261205), with every feature and flag held
  fixed. p_null is computed per family and reading.
- **Words per footing, per family, per reading:**
  - KEYS FOUND (CANDIDATES): survivors > 0 and p_null < 0.05;
  - CHANCE LEVEL: survivors > 0 and p_null >= 0.05;
  - NO KEY;
  - NOT EVALUABLE.
- **The lane's primary word is F2 under T_imaging.** Every survivor carries the not-blind flag above.
- **Look-elsewhere:** the lane prints the total number of keys tried across families and readings (about 2,740), and
  the number of survivors expected by chance (the sum of the null means).

## Gates

- K1 (planted): relabel SWEEP as (T_imaging = 1 and log(A^-1 B) above the median of the T_imaging systems), and KEEP
  as everything else that is labelled. F2's key A^-1 B must survive.
- K2: SKM1's systems are reproduced (A, B, C to 1e-12; the same labels).
- MUTATE (separate output; must be able to fail): the tidal flag is shuffled across systems (seed 1). The primary
  family's p_null must then be >= 0.01. Failing that means the flag alone manufactures survivors.

## Variants (information)

- V-known: KEEP restricted to systems with T = 1 or an explicit published NO (the UNKNOWNs dropped).
- V-noSPARC: the SPARC members dropped.

## What this does not do

It does not derive any key, test the Solar System or the wide binaries, re-grade a row, or adopt anything. Survivors
are mutations for their own audit lanes.
