# SKM1 result: no monomial sweep key separates DF2, DF4 and NGC 147 from the systems that keep the boost

Criteria `FROZEN_CRITERIA.md` (committed alone, local f541eb15ff). Script committed before the first run (local
7f0d749d0a). kappa = 1/2 and 5.41 FITTED. Footings never pooled. CQ2 UNDECIDED. Adopts nothing. No line here says the
data confirm, support or rule out a theory.

## Word: NO KEY IN THE GRAMMAR (canonical and alt). Gates K1 (planted key recovered), K2 pass.

| | canonical | alt |
|---|---|---|
| labels | SWEEP 3 (NGC 147, DF2, DF4); KEEP 116 (70 MW / M31 dwarfs, 8 Coma UDGs, 38 SPARC group members) | same |
| survivors of 342 keys | **0** (best margin -0.348 dex, key B^-1/2) | **0** (best -0.332) |
| label-permutation null | 0 survivors in every permutation | same |

## Variants (information)

- Coma Vh x 0.8 / x 1.2: still 0 survivors.
- z threshold 3: 0 survivors (SWEEP 2).
- **Without the SPARC group members (V2): 3 survivors (canonical), 1 (alt), p_null 0.0005.** The common one is
  A^(1/2) B^(-2) C^2. These are candidates under a variant only, and the full sample kills them.

## What blocks the keys (`skm1_blockers_info.py` / `.out`, POST HOC, information)

**The three SWEEP systems sit in the middle of the KEEP systems in every feature.** In log (A, B, C):
- NGC 147: (-0.26, -0.76, -1.88);
- DF2: (-1.38, -0.81, -1.47);
- DF4: (-1.31, -1.13, -1.89).

The closest keys miss by 0.33 to 0.70 dex, blocked from both sides:
- the host-field keys (B^+-1/2, B^+-1) by 67-94 KEEP systems, among them ultra-faints, M31 dwarfs and SPARC members;
- the internal-acceleration and size keys by 25-34 SPARC group members (NGC 4088, NGC 3893, NGC 5985, ...).

Said plainly:
- In internal acceleration, host field and size relative to distance, DF2, DF4 and NGC 147 look like dozens of
  systems that keep the boost.
- A rule that sweeps them by these quantities would also sweep SPARC group galaxies, which FCG2 shows keep it.
- Their low dispersions are not told apart by any power law of these three quantities.

## Disclosures

- **The MUTATE gate is vacuous here.** It needs the shuffled run's survivors at or below the null's 95th percentile.
  With 0 survivors in the null and in the real run, it passes trivially. It would only have bitten had the real run
  found survivors, so it says nothing about this word. Stated, not changed.
- **numpy warnings.** numpy prints divide-by-zero and overflow warnings in the matrix product. This is a known numpy /
  Apple Accelerate warning bug. A BLAS-free recompute (`einsum`) matches to 4e-15 and gives the same 0 survivors; the
  check is in the session log, and the blockers script uses einsum.
- **Coma's Vh** (1400 km/s) is a round value from memory. V1 shows the word does not depend on it.
- **SPARC member labels** rest on FCG2's finding (no offset from non-members) and on G M / (r^2 a0) < 0.3 at the last
  point.

## What this leaves (candidate next mutations, not run)

The grammar used only the system's own size and mass and the host's field. What it could not see:
- **time and orbit:** pericentre passages, time since infall. DF2 and DF4 may be on their way out of a close passage;
- **the host's type:** a group like NGC 1052's against a single big galaxy;
- **the system's own history:** tidal stripping of its cold component, as opposed to a sweep.

A second search (SKM2) with orbit and environment features would test those. Its features need orbits that the record
has only for the MW dwarfs.

## Files

`FROZEN_CRITERIA.md`, `skm1.py`, `skm1.out` / `.json`, `skm1_MUTATE.out` / `.json`, `skm1_blockers_info.py` / `.out`.
