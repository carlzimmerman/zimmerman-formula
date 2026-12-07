# FTG2: footing re-tally across the record (FTG1 plus the rows landed since 12-03), at kappa = 1/2

**Frozen word: NO WORD.**
- The tally reads LEVEL under FTG1's rule: Delta chi2 +0.11, blocks 3 canonical / 2 alt, against a line of +-9 and a
  majority.
- The frozen mutant cannot read a sign at so small a total (+0.112 -> +0.386), so section 3 gives NO WORD.
- Every sensitivity reads LEVEL (range -3.8 to +3.7).

POST HOC, NOT BLIND, information only. Adopts nothing. FTG1's word stands as FTG1's. Any footing choice is the owner's
dated decision. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Form B, rule 6 and P9 stay ADOPTED.

## Plainly

- **New since FTG1:**
  - the exact-field SPARC tilt (QX11; alt nearer, +0.93), joined to CFG493 in block A because they share SPARC galaxies;
  - MWC1's halo-free Milky Way census rows, replacing DR4MJ1 J3 under the framework-native rule (alt nearer in 12 of
    12 rows; median +2.73);
  - RC100 at z 0.6-2.5 (RCR1; canonical nearer, -0.42).
- **The direct a0:**
  - On McMillan's halo-fitted census it stays at 9.64e-11 (kappa_can 0.515).
  - On the halo-free census nearest MWC1's passing mass (N3, 3.85e10) it is 1.13e-10, the alt value (kappa_alt 0.499).
  - On the halo-free censuses canonical is nearer in 1 of 3.
- **"Level says canonical, thin-disc shape says alt"** is NOT SUPPORTED record-wide. The shape part holds weakly. The
  level part holds only on the halo-fitted census.

## Files

- `FROZEN_CRITERIA.md`: committed alone first; includes the RECORD_CHECK of every candidate, at pinned commits.
- `DEPARTURES.md`: D1, pre-result, K1's target; N1, post-result script edits, no number changed.
- `ftg2.py` -> `ftg2.out` / `ftg2.json`.
- `ftg2.py --mutate` -> `ftg2_MUTATE.out` / `.json`.
- `FTG2.lean` / `FTG2_lean.out` (exit 0); `FTG2_MUTATE.lean` / `FTG2_MUTATE_lean.out` (exit 1).
- `RESULT.md`.

## Run

```
caffeinate -i nice -n 17 python3 -I -B ftg2.py --mutate
caffeinate -i nice -n 17 python3 -I -B ftg2.py
lean FTG2.lean
lean FTG2_MUTATE.lean
```

The run takes seconds and uses no network. The machinery is copied from FTG1's `ftg1.py` @ c14ec3e741.
