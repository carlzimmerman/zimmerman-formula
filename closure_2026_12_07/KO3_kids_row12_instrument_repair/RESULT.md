# KO3 RESULT: KO2's instrument repaired? Row 12 (KiDS by type) under form B

Criteria FROZEN_CRITERIA.md (sha256 34f9a58080...), committed alone before any script or number (local 70cd833c8a, origin
ee5d242ed4). AMENDMENTS A1 (local 70056f42c1, origin cc915ea702) and A2 (local 9dd36dd1a5, origin 47fbbf51a5), each POST HOC
and committed alone before the readings it declares. TEST lane. Adopts nothing, relabels nothing, changes no scorecard word.
Footings canonical / alt, never pooled. Kappa = 1/2 and 5.41 FITTED. Rule 6 and P9 stay ADOPTED.

## The frozen words

| | canonical | alt |
|---|---|---|
| **instrument label** | **NOT REPAIRED** (the ladder's rung 2 fails KA-R2) | **NOT REPAIRED** |
| **row 12, late types** | **NO POWER** (nothing graded; SWA1's word stands) | **NO POWER** |
| **row 12, early types** | **NO POWER** | **NO POWER** |
| LCDM rival | NO VERDICT (KA-R7d fails) | NO VERDICT |

- The one change (graded delta nodes about each band edge) removes almost all of the fault K3B1 found. Entries outside
  KO2's kernel line, of 13,000 per window and footing (230 canonical / alt, 115 canonical / alt):

  | column set | 40 lenses, rng 7301 | 40 fresh lenses, rng 7303 |
  |---|---|---|
  | KO2's own table (twin TW1, must fail) | 155 / 155 / 173 / 173 (fails, as K3B1) | - |
  | rung 1 (4,753 delta nodes) | 1 / 1 / 0 / 0 | 0 / 0 / 3 / 3 |
  | rung 2 (9,977 delta nodes) | 1 / 1 / 0 / 0 | 0 / 0 / 1 / 1 |

  The frozen gate is zero, so rung 2 fails and the label is NOT REPAIRED.
- The residual on the 7301 sample is one entry of lens 92800 (late type), 0.553 S on both rungs. Refining the
  delta nodes does not move it, so it is **a second, smaller defect that is not delta interpolation**; its cause is not
  identified. The 7303 residual (lens 165323, late type) falls from 1.04 S to 0.35 S between rungs.
- KA-R7d (the LCDM neighbour kernels at RGK1's 0.25-dex mass nodes against direct quadrature) failed separately:
  5 / 300 canonical (up to 7.1e-2 of max) and 4 / 300 alt, all at log M_gal 11.53-12.24, where Moster 2013's halo mass
  rises steeply. On its own that gives NO VERDICT (A1).

## Post hoc reading (A1 + A2; NOT A WORD)

A2 declared, before WG met any repaired column, a reading through the rung-2 columns with KA-R2 reported but not blocking;
every other gate blocks. A1 rebuilt the LCDM plant at 0.05-dex mass nodes. Its KA-N passes on canonical (0 / 300, max
5.1e-3) but still misses 1 / 300 on alt (log M 12.24, z 0.18, 2.3 %). So by A1's stated rule the rival is **NOT
EVALUABLE**, and its numbers below are information only.

d = (R_data - R_pred) / s_tot, s_tot = sqrt(s_jk^2 + 0.05^2); RGK1's rule: |d| <= 2 PASSES, d > 2 FAILS (data above).

| footing | type | design | R_data +- s_tot | form B (layout A) R, d_B | reading | LCDM (info) R, d_L |
|---|---|---|---|---|---|---|
| canonical | early | primary | 0.4867 +- 0.0707 | 0.1389, **+4.92** | FAILS (data above) | -0.1568, +9.10 |
| canonical | early | B1 | 0.5653 +- 0.0761 | 0.2811, **+3.73** | FAILS (data above) | 0.0739, +6.46 |
| canonical | late | primary | 0.2769 +- 0.1827 | 0.1403, **+0.75** | PASSES | -0.1524, +2.35 |
| canonical | late | B1 | 0.5711 +- 0.1793 | 0.2732, **+1.66** | PASSES | 0.0378, +2.98 |
| alt | early | primary | 0.4867 +- 0.0707 | 0.1387, **+4.92** | FAILS (data above) | -0.1569, +9.10 |
| alt | early | B1 | 0.5653 +- 0.0761 | 0.2820, **+3.72** | FAILS (data above) | 0.0739, +6.46 |
| alt | late | primary | 0.2769 +- 0.1827 | 0.1397, **+0.75** | PASSES | -0.1524, +2.35 |
| alt | late | B1 | 0.5712 +- 0.1793 | 0.2739, **+1.66** | PASSES | 0.0378, +2.98 |

- **Post hoc, not a word:** early types FAILS (data above), not fragile; late types PASSES, not fragile; both footings.
  This is what SWA1 section 7 named as the stricter word for early types.
- The repair moves nothing that matters. Against KO2's own columns (`ko3_fit_ko2.out`), R_data is unchanged to 1e-4 and
  R_A moves by at most 0.0001. The d values equal RGK1 / RKB1's to two decimals. That was the expectation stated in A2
  and in criteria section 9 (90 % for early FAILS, 80 % for late PASSES).
- **LCDM, like for like (information only; zero parameters fitted to KiDS on either side).** KRR1's predicted halo
  (Moster 2013 + Duffy 2008, NFW to R200c) gives a *negative* R_ext in the primary design (-0.15 for both types). The halo
  ends at R200 (126-374 kpc for log M_gal 10-11), so across bins 0-6 it is more point-like than the law's bands. The early
  types sit 9.1 s_tot above it against 4.9 above form B. Delta = d_B^2 - d_L^2 is -58.6 (early) and -5.0 (late, NOT
  SEPARATED), which would read FORM B CLOSER. Both predictions sit below the early-type data.
- In the untied design B3 (reported), form B gives d_B +3.16 (early) and +3.52 (late), and LCDM +4.60 / +4.38.

## Checks

- **Pass:**
  - KA-R0: pair counts 12,818,695 / 6,405,419 / 13,123,491.0 on every build, and the copied build reproduces ko2.json's
    data readings to 4.4e-16.
  - KA-R1 (0.0); KA-R3 (largest pull 3.107 against the Sidak line 3.745); KA-R4 (1e-15).
  - KA-R5: the reference kernel's offset is O(delta), with deviations 1.095e-4 / 1.095e-5 / 1.095e-6 and ratios 10.00 /
    10.00. K3B1's KA-K5a was mis-specified, as its A1 said.
  - KA-R6 (RKB1's R_A reproduced to 0.0); KA-R7a-c; layout A's KA-N (0 / 300).
- **Fail:** KA-R2 on both rungs (above); KA-R7d (frozen 0.25-dex LCDM nodes; A1 at 0.05 dex still misses 1 / 300 on alt).
- **Twins:**
  - TW1 bites: KO2's own table gives 155 / 173 outside.
  - MUTATE M1 bites: layout A's plant + WX noise reads PASSES for both types, both footings, on both rungs.
  - MUTATE M2 bites: the law's plant + WX reads FAILS (data above).
  - **TW3 does not bite.** The LCDM halo with c x 0.5 and M200 x 0.3 moves R_L(early) by only 0.27 s_tot (line > 1). The
    shape ratio is insensitive to the rival's parameters over that range. So the rival's position is robust, and the
    twin as frozen was the wrong probe (like KO2's M3).

## What it means (reading only)

1. **Row 12 stays NO POWER on the frozen record.** The early-type miss is now shown to survive an instrument whose kernel
   agrees with an independent build in all but 1-2 entries of 52,000. Post hoc it reads FAILS (data above) at +4.9 / +3.7
   on both footings. The owner may place that word under SWA1 section 7 (dropping rule 5 for this row). Doing so is a
   post hoc placement and needs a dated decision.
2. **Like for like, LCDM's predicted halo misses the same early-type data by more** (d about +9 against +5, information
   only). The early-type outer shape sits above both predictions: 0.49 against 0.14 (form B) and -0.16 (LCDM). The
   discrepancy is common to both models in this chain (unseen neighbours from the flux limit, unmodelled gas at Mpc
   radii, satellite truncation: KO2's limits). It is not specific to form B.
3. Late types read PASSES for form B. That is not a discriminating pass: LCDM's information reading sits within 2.4
   s_tot of the data too, and the two are NOT SEPARATED.

## Limits

- The residual KA-R2 entries are not explained. Only 80 lenses of 181,477 were checked independently.
- The rival is KRR1's comparator: NFW truncated at R200c, no 2-halo term beyond the catalogued neighbours, baryon point
  M_gal (KRR1 used M*; the gas is about 1 % of M200), exact Moster inversion (KRR1 rounds log M* to 1e-4).
- Every limit of KO2 / RGK1 carries over: A3's convention 4 G DeltaSigma = G M(<R) / R^2, neighbours at the lens's
  distance, flux-limited pool, the 0.05 systematic in s_tot.
- numpy prints RuntimeWarnings in matmul during the solve, as in KO2 / RGK1; the reproductions are exact.

## Lean

`KO3.lean` (16 d statements, the Sidak line, KA-R3 pulls, like-for-like rows, from the post hoc A2 readings) compiles with
`lake env lean` in `fable_independent_2026/lean_2026`, exit 0 (`compile.txt`). `KO3_MUTATE.lean` (every word flipped)
fails with 20 errors, exit 1 (`compile_MUTATE.txt`). The Lean certifies the arithmetic of the post hoc readings, not a
frozen word.

## Priors against outcome (section 9)

- KA-R2 passes on rung 1, 65 %: no. Rung 2, 20 % more: no (1 entry per sample).
- Early FAILS (data above), 90 %: yes, post hoc. Late PASSES, 80 %: yes, post hoc.
- R_L about 0.10 (0.03-0.25): wrong. It is -0.15, because the truncated NFW is more point-like than expected in this ratio.
- Early rival FAILS, 85 %: yes (information). Like for like LEVEL 55 % / FORM B CLOSER 35 %: FORM B CLOSER (information).
- KA-R3 passes, 90 %: yes.

## Compute

- Every stage log tallied, wall about 2.55 h (CPU about 2.4 h), one heavy process at a time, nice 15:
  - columns: ko2 412 s, rung 1 371 s, rung 2 434 s;
  - plants: A_c 1,100 s, LCDM 1,757 s, LCDM_TW3 2,311 s, LCDM_A1 2,318 s;
  - KA-R2 / TW1: 5 x about 46 s;
  - fits: 11 x 18-34 s;
  - Lean about 1 min.
- Peak 2.4 GB (rung-2 tables).
- Caches: about 6.6 GB of tables and columns in the session scratchpad, not committed. Every committed file is under 2 MB.

## Files

- FROZEN_CRITERIA.md, CRITERIA_SHA256.txt, AMENDMENTS.md (A1, A2), RESULT.md.
- Scripts: `ko3_columns.py`, `ko3_kar2.py` (K3B1 ii-b copy), `ko3_lcdm_layout.py`, `ko3_plants.py` (RKB1 copy),
  `ko3_fit.py`, `ko3_lean_gen.py`.
- Outputs: `ko3_*.json` / `.out`, where `_MUTATE` marks a twin; `logs/` (paths scrubbed).
- Lean: `KO3.lean`, `KO3_MUTATE.lean`, `compile*.txt`.

Kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
