# SNK1 RESULT: a crossing-triggered energy sink for the dwarf deficit (2026-11-23)

Scratch TEST lane, untracked (commit freeze until Gaia DR4): nothing added, committed, pushed or downloaded; no existing
file edited (CLA4's nbody / kernel / setup copied here; only the copy changed). Criteria `FROZEN_CRITERIA.md`, sha256
afd81b7822e8430abdee2a172a7fb2fa6ee30ed3710433b9ef108b4ea8b19ced, frozen 2026-11-23T02:25:50Z, before any GPU run or D
value. The lead's addition (energy comparison, eps_mid) was written into the criteria before the freeze. One amendment A1
(budget, order, completeness rule) before any graded number. Not blind (disclosed). Cold dark energy is a gravitating
field component, never a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled.

## 1. Words

| | canonical | alt |
|---|---|---|
| **lane word** | **SINK DELIVERS BUT OVERSUPPLIES GIANTS** (eps 0.5) | **SINK SHORT** |
| eps 0.131 (eps_mid, removes about W_sw) | SINK SHORT | SINK SHORT |
| eps 0.25 | SINK SHORT | SINK SHORT |
| eps 0.5 | DELIVERS BUT OVERSUPPLIES GIANTS | SINK SHORT (one cell 0.792 against 0.794) |
| known answers KA0, KA-E, KA-D | PASS | PASS |
| applicable MUTATE | MU-S (eps = -0.25): delivered -> SHORT, **bites** | MU-B (demand x 0.6): SHORT -> delivered, **bites** |
| bill (DEX1 checks, sign reversed) | payable at every eps | payable at every eps |
| Lean (SNK1.lean, 5 theorems) | compiles, exit 0; SNK1_MUTATE.lean fails, exit 1 | |

Said plainly:
- **The sink works on the dwarfs, but it works as hard or harder on the giants.** At the same eps, the gain in delivered
  charge at 10.45 (1.23-1.31 at eps 0.131, 1.51-1.87 at 0.25, 2.34-3.86 at 0.5) is equal to or larger than at 9.0
  (1.11-1.33, 1.22-1.30, 1.55-2.09). DRQ1's spec needs the opposite: a gain of at least 1.44-1.68 at 9.0 with at most
  1.08 at 10.45 (canonical z 0, from DRQ1's own values). A mass-independent eps cannot do both. The sink has the dust
  halo's scaling, not the baryonic Tully-Fisher scaling DRQ1 asks for.
- **Delivering costs far more than the switch work.** Where dwarfs are delivered (canonical eps 0.5), the sink removes
  26-55 M_b v_f^2 per galaxy (median 37.6 at 9.4, 28.5 at 9.0), 3-6 times ACT2's W_sw (3.3-10.2).
- **No-free-parameter reading (lead's question): NO.** The eps that removes about W_sw (eps_mid = 0.131: 6.1 / 5.5
  M_b v_f^2 at 9.4, inside W_sw on both footings) leaves 9.0 at D_ext 0.53-0.68 (SHORT in every 9.0 cell) and already
  pushes 10.45 to 1.30-1.55. The dust's own orbital energy, at the amount the switch needs, does not deliver the dwarfs.
- **The bill is payable** at every eps tried, under DEX1's checks with the sign reversed: 1 + w_min at R_k is at most
  6.5e-6 (limit 1e-3) and the cosmic xi equivalent at most 1.8e-7 (band 1.1e-3). Payment is not what fails.
- **Resolution does not undo it.** The sink's gain is stable from R2 to E3 within 0.004-0.037 dex (limit 0.10).

So the sink route (a2) of DRQ1 fails on the mass scaling, not on energy or resolution. With DRQ1, this leaves earlier
dwarf formation (route c) as the last open route on paper for form B's dust-delivered halo at log M_b <= 9.4.

## 2. D table (rung R2, own masses; canonical D_2 / D_3 geometric means over seeds, z 0; full table in snk1_grade.out)

| mass (seeds) | control | eps 0.131 | eps 0.25 | eps 0.5 | MU-S -0.25 (one seed) | MU-D 0.5 at k 1 (one seed) |
|---|---|---|---|---|---|---|
| 9.4 (0, 8, 19) | 0.722 / 0.669 | 0.945 / 0.917 | 1.200 / 1.222 | 1.501 / 1.798 | 0.333 / 0.286 (s0) | 1.663 / 1.924 (s0) |
| 9.0 (1, 3, 6) | 0.568 / 0.576 | 0.638 / 0.638 | 0.713 / 0.739 | 0.881 / 1.045 | 0.258 / 0.228 (s1) | 0.780 / 0.786 (s1) |
| 10.45 (0) | 0.559 / 0.517 | 0.689 / 0.679 | 0.843 / 0.884 | 1.308 / 1.608 | - | - |

Alt values are 0.906-0.910 of canonical in every cell. Gains (canonical = alt to 0.001), z 0 k 2 / k 3 and z 0.3 k 2 / k 3:

| eps | 9.4 | 9.0 | 10.45 |
|---|---|---|---|
| 0.131 | 1.31 / 1.37, 1.33 / 1.39 | 1.12 / 1.11, 1.26 / 1.33 | 1.23 / 1.31, 1.29 / 1.29 |
| 0.25 | 1.66 / 1.83, 1.69 / 1.81 | 1.25 / 1.28, 1.22 / 1.30 | 1.51 / 1.71, 1.76 / 1.87 |
| 0.5 | 2.08 / 2.69, 2.18 / 2.75 | 1.55 / 1.82, 1.68 / 2.09 | 2.34 / 3.11, 2.89 / 3.86 |

Seed scatter of the gain: 0.004-0.05 dex at 9.4; 0.07-0.21 dex at 9.0. D(R_k / 2) rises with the sink too (9.4 eps 0.5:
2.3-2.4 against 0.44-0.53), so the sink over-concentrates the centre before it fills R_k at 9.0.

**Dwarf values under the sink** (D_ext,sink = DRQ1 D_ext x G x rho; carried bound D_ext2 in brackets), canonical:

| cell | eps 0.131 | eps 0.25 | eps 0.5 |
|---|---|---|---|
| 9.0 z 0 k 2 / k 3 | 0.613 / 0.587 | 0.710 / 0.710 | 0.885 (0.849) / 1.004 (0.955) |
| 9.0 z 0.3 k 2 / k 3 | 0.662 / 0.684 | 0.688 / 0.728 | 0.873 (0.767) / 1.078 (0.943) |
| 9.4 z 0 k 2 / k 3 | 0.936 / 0.940 | 1.234 / 1.308 | 1.556 / 1.924 |
| 9.4 z 0.3 k 2 / k 3 | 0.811 / 0.781 | 1.108 / 1.114 | 1.311 / 1.554 |

Alt: eps 0.5 gives 0.804 / 0.911 / **0.792** / 0.978 at 9.0 and 1.19-1.75 at 9.4; eps 0.25 and 0.131 are SHORT at 9.0
(0.53-0.66). At eps 0.5 the delivered canonical case is NOT ROBUST AT D_ext2 (9.0 z 0.3 k 2 bound 0.767), and 9.4 lies
above 1.26 (1.31-1.92).

## 3. Resolution check (9.4 s0, E3 = eps_c / 3.375, N_g 66, against CLA4's E3 s0 control)

rho = G(E3) / G(R2), measured at every eps (no interpolation was needed): log10 rho = -0.007 to +0.012 (eps 0.131),
+0.011 to +0.037 (0.25), -0.003 to +0.016 (0.5); same on both footings. The controls fall 9-15 % from R2 to E3 (CLA4's
trend); the sink runs fall 6-16 %, slightly less, so the gain holds or grows a little. One seed, one finer step: the
sink's gain is resolution-stable at this level; the underlying D_ext still carries DRQ1's resolution fall.

## 4. 10.45 check

Graded: DRQ1's CLA2 P1 value (1.163 / 1.179 canonical, 1.054 / 1.068 alt, z 0) x G(10.45). Canonical: 1.43 / 1.55
(eps 0.131), 1.76 / 2.02 (0.25), 2.72 / 3.67 (0.5); alt 1.30-3.32; all above 1.26. Bracket B (resolution fall applied
to giants): 1.12-1.16 at eps 0.131 (within the band), 1.37-1.51 at 0.25 and 2.13-2.75 at 0.5 (above). Reported,
not graded: this lane's own 10.45 control at R2 sits at 0.56 / 0.52 canonical, far below CLA2's rung-0 fit (one draw,
new kernel, finer rung). With that raw reference the sink gives 0.84 / 0.88 at eps 0.25 and 1.31 / 1.61 at eps 0.5, so
the eps that delivers 9.0 still oversupplies 10.45. The 10.45 draw is a single draw with no ladder; it is the weakest
input of this lane.

## 5. Energy removed (M_b v_f^2, seed medians at z 0; canonical / alt) and the payable bound

| eps | 9.4 | 9.0 | 10.45 | against W_sw (3.30-9.63 / 3.68-10.22) |
|---|---|---|---|---|
| 0.131 | 6.08 / 5.53 | 5.59 / 5.09 | 2.97 / 2.70 | inside at the dwarfs, below at 10.45 |
| 0.25 | 12.89 / 11.72 | 8.40 / 7.64 | 6.60 / 6.01 | above at 9.4, inside at 9.0 and 10.45 |
| 0.5 | 37.63 / 34.23 | 28.47 / 25.89 | 35.73 / 32.50 | 3-6 x above |

- Against ACT2's S3 sink R = 0.25-0.87: 3-150 times larger. Against DRQ1's sizing 2.7-5.9 for concentrating dN: 0.9-2.3x
  at eps 0.131, 6-14x at eps 0.5. The sink is inefficient. It shrinks every crossed orbit, not only those that must
  cross R_k, and most of its energy goes into the centre (D(R_k / 2) above 2).
- The energy is not linear in eps: 12.9 at 0.25 and 37.6 at 0.5 (9.4, mean over footings), because the shrunken orbits
  cross more often and more charge reaches k = 2.
- eps_mid = 0.131 was picked by snk1_emid.py from that bookkeeping alone (target 6.75 = the middle of 3.3-10.2;
  piecewise linear through 0); it landed at 6.08 / 5.53 at 9.4, inside W_sw.
- **Payable bound** (DEX1's checks with the sink's own numbers, the sign reversed):
  - peak removal rate over 100 Myr with all of it flowing through R_k gives 1 + w_min <= 7.5e-7 / 1.1e-6 / 6.5e-6 at
    eps 0.131 / 0.25 / 0.5 (limit 1e-3). That is a bound of at least 4,400-8,400 M_b v_f^2 per galaxy.
  - xi equivalent <= 2.7e-8 / 5.5e-8 / 1.8e-7, against X54's 1.1e-3; Omega <= 3.3e-7, against K-DESI's 3.15e-4.
  - A sink sends energy into dark energy, so in CPL terms wa < 0, toward DESI's chain means. The size is negligible
    (reported, not scored).

## 6. Known answers and MUTATE

| check | result |
|---|---|
| KA0: eps = 0 with the sink path executed vs CLA4 R2 s0 | positions and n_peri **bitwise identical** at z 0.3 and 0; D and f_k differ by 0 in all 8 cells: PASS. The crossing counter reproduces CLA4's k counts exactly (14,636 particles at n_peri >= 2 at z 0) |
| KA-E: bookkeeping, 29 sink runs (incl. eps 0) | per-event check error <= 2.3e-6; sum(dEp) / Esink = 1.000000; sunk = (n_peri >= k) for every particle at both outputs: PASS |
| KA-D: DRQ1 values read | 0.550 / 0.509 / 1.163: PASS |
| prescreen KA (CLA3 9.0 draws 0, 1, 3, 6) | pass / fail reproduced; 10.45 draw = s0 |
| MU-S (eps = -0.25 at k 2), canonical (applicable) | gains 0.48-0.58 -> dwarfs SHORT (min 0.26): **bites** |
| MU-B (demand x 0.6), alt (applicable) | min D_ext / 0.6 = 1.32 -> delivered: **bites** |
| MU-D (eps 0.5 at k 1, every element at its first crossing; reported) | gains 2.5-3.2 at 9.4 but 1.09-1.86 at 9.0 -> dwarfs SHORT on both footings (9.0 s1's centre moved to a log M_b 8.59 object) |
| Lean | SNK1.lean: Q1 the sink scales the relative kinetic energy by 1 - eps; Q2 identity at eps 0; Q3 1.163 x 2.340 > 1.26; Q4 0.4721 x 1.6759 x 1.0011 < 0.794; Q5 needed 9.0 gain > 1.44 while the 10.45 ceiling < 1.084. Compiles, exit 0, warnings only (`compile.txt`). SNK1_MUTATE.lean (Q3 reversed) fails: unsolved goals, exit 1 (`compile_MUTATE.txt`). Arithmetic only |

## 7. Caveats

- 9.0 s3: the control's centre sits on a merging object (own log M_b 9.105, f_k 0.02), while the sink runs' centres sit
  on an 8.4 object. That seed's gains compare different halos. Dropping it (reported only) moves the 9.0 gains to
  0.97-2.11. It lowers the decisive alt cell, and every word is unchanged.
- Other centre switches: 9.0 s6 eps 0.25 (f_2 0.59); 10.45 eps 0.5 (own mass 10.31 vs 10.49); MU-D 9.0 s1 (8.59). They
  are graded at their own mass as frozen.
- Single draws at 10.45 and single seeds in MU-S / MU-D. The 9.0 dwarf values rest on DRQ1's flagged CLA3 rung-0 fit.
- The sink is a velocity rescaling about a tracked centre velocity. It is not derived from any action. It tests whether
  any energy loss at the k-th crossing can supply the dwarf charge.
- The alt SHORT at eps 0.5 is decided by one cell, 0.792 against 0.794. The canonical word at the same eps already shows
  that delivering dwarfs over-delivers giants by a factor of 2-3.

## 8. Amendments

A1, written before any graded number: three other lanes' CPU jobs slowed this lane's runs about 3.5x. A1 does four
things:
- raises the no-start limit to 16,000 s of wall;
- reorders the stages so eps 0.5 runs at every mass first;
- grades an eps only if it is complete (all three eps were complete);
- notes that 9.4 s0 eps 0.5 was SIGTERM-checkpointed and resumed.
No threshold, rule or word changed.

## 9. Compute (logs/spent.json, logs/spent_failed_attempt1.json, logs/nbody.log)

- GPU jobs, one at a time, nice 19, under `caffeinate -i`, started only after ESW1's runner ended (03:24:40Z):
  - 35 job entries, **10,021 s of wall (2.78 h)**: one 10 s crash (MPS float64 in the bookkeeping, fixed), one 93 s
    segment stopped for A1, and 33 completed runs;
  - by stage: KA0 566 s; 9.4 eps 0.5 2,222 s; 9.0 controls and eps 0.5 1,971 s; 10.45 318 s; E3 eps 0.5 470 s;
    MUTATE 995 s; eps 0.25 1,384 s; eps_mid 1,373 s; E3 eps 0.25 / eps_mid 714 s.
- Wall is inflated by CPU contention from other lanes. Uncontended, the same runs took 130-260 s each (R2), so the GPU
  work is about 1.5-2 h.
- CPU: the prescreen a few seconds; the grader about 1 min; Lean 10 s plus the MUTATE run.
- runs/ is 193 MB, with no checkpoints left.

## 10. Files (all in this folder)

- Criteria: FROZEN_CRITERIA.md, FROZEN_SHA256.txt, AMENDMENTS.md.
- Code:
  - snk1_nbody.py (CLA4 copy plus the sink), cla4_kernel.py and cla4_setup.json (copies);
  - snk1_common.py, snk1_prescreen.py -> snk1_prescreen.json, snk1_emid.py -> snk1_emid.json;
  - snk1_drive.py, launch.sh.
- Grading: snk1_grade.py -> snk1_grade.out / .json.
- Lean: SNK1.lean, SNK1_MUTATE.lean, compile.txt, compile_MUTATE.txt.
- logs/: nbody.log, drive.out, status.txt, spent.json, spent_failed_attempt1.json, drive_start.txt, grade.log.
- runs/: 29 sink runs (incl. the eps = 0 KA0 run) and 4 controls (snk1_*.npz).

Adopts nothing. kappa = 1/2 FITTED; not theory closed.
