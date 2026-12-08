# EHS1 RESULT: on B21 NO EDGE FITS (canonical) / FITS INSIDE 1.1 MPC ONLY, EXCEEDS SUPPLY (alt): G3M fails at every f; on host-free HF230 (A2) NO EDGE FITS (canonical, G100 only) / ONE EDGE FITS ALL FIVE GROUPS at f 0.4-0.6, EXCEEDS SUPPLY (alt)

2026-12-08, 20:25 UTC. **Information only. Adopts nothing. Changes no gate word.** Rule 6 and P9 stay ADOPTED;
G11a and G0b stay FAILS. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Cold dark energy is a gravitating field
component, never a particle. No fetch. Post hoc, not blind.

Record: criteria `EHS1_CRITERIA.md` (origin ccd0597c74), addendum A1 field rows (origin 286afa84bf), addendum A2
HF230 scan (origin de08a6257e), departure D1 (origin 3f35927cc2, a print fix at the MUTATE row; nothing
recomputed). Each was committed alone, before the numbers it touches. Runs: `ehs1.py` -> `ehs1.out` / `ehs1.json`
(logs `run_ehs1.txt`, stopped at MUTATE print; `run_ehs1_rerun.txt`, resumed from saved rows); `ehs1_hf230.py` ->
`ehs1_hf230.out` / `.json` (`run_ehs1_hf230.txt`, 1103 s).

## The question

Can ONE edge r_e = f x r_ta fit all five KiDS G11a groups? The edge applies to the lens, every neighbour and the
host. Inside r_e the law's halo is unscaled. Beyond it there is nothing (N), or the remaining supply laid as rule 6's
reference dust out to r_ta (D).

## Words (B21 stack, EFG1's harness, CENTRAL, variant c)

| footing, field | variant N | variant D |
|---|---|---|
| canonical, g_ext 0 (PRIMARY) | **NO EDGE FITS**, WITHIN SUPPLY (best f 0.3) | **NO EDGE FITS**, WITHIN SUPPLY (best f 0.3) |
| canonical, 0.01 / 0.014 | NO EDGE FITS, WITHIN / WITHIN | NO EDGE FITS, WITHIN / WITHIN |
| alt, g_ext 0 (PRIMARY) | **FITS INSIDE 1.1 MPC ONLY**, EXCEEDS SUPPLY (best f 0.5; four inner groups inside for f >= 0.5) | **FITS INSIDE 1.1 MPC ONLY**, EXCEEDS SUPPLY (best f 0.4) |
| alt, 0.01 | FITS INSIDE 1.1 MPC ONLY, EXCEEDS | FITS INSIDE 1.1 MPC ONLY, WITHIN |
| alt, 0.014 | FITS INSIDE 1.1 MPC ONLY, WITHIN | FITS INSIDE 1.1 MPC ONLY, WITHIN |

**No f puts G3M inside 2 sigma, on any footing, variant or field.**

### The scan, g_ext 0, variant N (logA = log10 data / model; sigma in brackets)

| f | canonical G1M | canonical G3M | chi^2/48 | alt G1M | alt G3M | chi^2/48 |
|---|---|---|---|---|---|---|
| 0.15 | +0.481 (13.5) | -0.211 (-2.2) | 553 | +0.442 (12.8) | -0.251 (-2.8) | 527 |
| 0.3 | +0.192 (7.2) | -0.485 (-7.4) | 428 | +0.151 (5.9) | -0.526 (-8.5) | 424 |
| 0.5 | +0.039 (1.8) | -0.676 (-13.9) | 517 | -0.001 (-0.1) | -0.717 (-15.7) | 560 |
| 0.75 | +0.008 (0.4) | -0.809 (-21.1) | 758 | -0.033 (-1.6) | -0.850 (-23.6) | 864 |
| 1.1 | +0.018 (0.8) | -0.947 (-29.1) | 1161 | -0.023 (-1.1) | -0.988 (-32.4) | 1354 |
| 1.5 | +0.019 (0.9) | -1.109 (-34.7) | 1536 | -0.022 (-1.0) | -1.150 (-38.5) | 1802 |

The full grid, variant D and the field rows are in `ehs1.out`. On canonical G200 sits at +2.1 to +2.5 sigma for
f >= 0.3, so the four inner groups are never inside together.

**What the B21 numbers say.** G1M comes inside once r_e reaches about 0.35-0.5 Mpc (f 0.4-0.5). G3M gets worse with
every step outward: from -0.21 dex at f 0.15 to -1.1 at f 1.5. The premise was "the law out to about 1.1 Mpc, ended
before 1.3 Mpc". The run says no edge does that on B21. The 1.3-2.7 Mpc DeltaSigma counts the mass already enclosed
inside 1.1 Mpc, from the lens, the neighbours and the host. Any halo big enough to fill G1M overshoots G3M. Variant D
moves G1M toward the data at small f (+0.09 dex at f 0.15-0.3), but G3M sits at -0.67 throughout.

## Information stage A2: the same scan on the host-free HF230 lenses (FMC6's harness, HFG1's own data form)

| footing | variant N | variant D |
|---|---|---|
| canonical | **NO EDGE FITS** (G100 +0.098, +2.3 sigma, at every f); outer four inside at f 0.5-0.75 | NO EDGE FITS (G100 +2.3 sigma at every f); outer four inside at f 0.15-0.75 |
| alt | **ONE EDGE FITS ALL FIVE GROUPS** at f 0.4, 0.5, 0.6; best f 0.5: G1M -0.029 (-0.8), G3M +0.033 (+0.6), chi^2 79.7 / 48 (p 0.0027) | ONE EDGE FITS ALL FIVE GROUPS at f 0.15-0.6; best f 0.5: G1M -0.029, G3M +0.007, chi^2 77.9 (p 0.0041) |

- Supply at the best f, isolated: **EXCEEDS SUPPLY** on both footings (charge inside r_e in the lightest bin 68.7 /
  75.6 M_b against 59.49 / 59.50). The supply word uses the B21 charge table, per A2.
- On canonical N, the f 0.6 row has G1M -0.005 and G3M +0.007, with only G100 failing (the same innermost-group fail
  as HFG1's rule 6). The chi^2 (87 / 48, p 5e-4) is not used for the word, as frozen. It would fail KRR1's row rule
  (p >= 0.01) on both footings, at every f, like rule 6's own 83.0 / 79.7.

## State beside the word (the coordinating chat's record check)

1. **HFG1** (`closure_2026_12_04/HFG1_host_free_g11a_own_errors/RESULT.md`): on HF230, rule 6's outer groups already
   fit (+0.034 / +0.031 dex at 0.5-1.1 Mpc). The word is FAILS via the innermost group (+0.109, 2.6 sigma canonical)
   and the chi^2. B21's 0.5-1.1 Mpc shortfall is absent around host-free lenses. EHS1's B21 rows and HF230 rows agree
   with this: on HF230 the edge scan matches rule 6's grade, and neither turns G11a.
2. **FMC6** (`closure_2026_12_05/FMC6_kids_line_for_form_c_layouts/RESULT.md`): it already graded the law to r_ta
   with no cold component (EHS1's f = 1, N, reproduced exactly in K0-FMC6: G3M -0.151 / -0.192, FAILS). Its reading:
   "KiDS asks for rule 6's structure". EHS1 adds that a shorter edge, f 0.4-0.6, also meets HF230's outer groups. On
   HF230 this is one more near-copy of rule 6 that KiDS cannot separate from it. It is not a new fit.
3. **XJ1** (`closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/RESULT.md`): the forest by edge, marked with
   R_fold = 0.49 r_ta (A2):

| f | XJ1 forest mark |
|---|---|
| 0.15, 0.2, 0.3 | FOREST HOLDS (<= 0.75 R_fold) |
| 0.4 | BETWEEN 0.75 R_fold AND R_fold (not tabulated) |
| 0.5, 0.6, 0.75, 0.9 | AT / BEYOND R_fold: NO VERDICT canonical / FAILS alt at R_fold; FAILS by 2 R_fold |
| 1.1, 1.3, 1.5 | FAILS (>= 2 R_fold) |

   HF230 alt's best f 0.5 sits at R_fold: the forest reads FAILS on alt there. Of the alt five-group rows, only f 0.4
   (N and D) and f 0.15-0.3 (D only) avoid that mark. R_3 is about 0.07 r_ta on these harnesses (OSK1 0.0728; EFG1
   R_set 51 kpc against r_ta 0.691 Mpc). The grid's smallest f (0.15) is about twice R_3.

## Controls

| check | result |
|---|---|
| K0: EFG1's rule-6 row and form-A row (and form A at g_ext 0.01) | rel 0.0 on both footings, PASS |
| K0b: f = 1e6 equals form A | rel 0.0, PASS |
| MUTATE: lens alone cut, neighbours and host unbounded, at the best f | G3M amplitude A goes to -0.042 / -0.021 (the model rises far above the data): BITES on both footings (D1's rule for A <= 0) |
| Lean: `EHS1.lean` (12 word theorems + 12 supply theorems) | exit 0 |
| Lean: `EHS1_MUTATE.lean` (one planted row) | exit 1 |
| A2 K0-HF: rule 6 via the hook vs HFG1 G1M / G3M | diff 0.0, PASS |
| A2 K0-FMC6: law to r_ta vs FMC6; edge f = 1 N vs FMC6 | rel 0.0, PASS |

## Information stage 2 (no word): G13a's outer band, TAS1's analytic route

On M3's median cluster (r_ta 7.85 Mpc, M_b = 9.6e14 / 6.41 = 1.50e14 Msun), the law's halo is cut at the B21 best f
(canonical 0.3, r_e 2.35 Mpc; alt 0.5, r_e 3.92 Mpc). Its DeltaSigma over the uncut law halo (to 50 Mpc), per TAS1
bin:
- The ratio is 1.000 inside 0.8 Mpc.
- In the outer band (>= 1.42 Mpc) the mean ratio is **1.103** (canonical; 1.026 at 1.71 Mpc and 1.181 at 2.49 Mpc)
  and **1.010** (alt).
- An edge inside the band raises DeltaSigma there, because Sigma drops faster than the mean inside R.
- G13a's outer key wants the model up (G-OUT-M3 Z +4.41 / +4.07 at eta 0, TAS1). Its size is about 0.04 dex at most,
  far short of TAS1's fitted shell.
- No grader run, no Z.

## Limits

- The supply word compares the lens bins' own charge to SWE1's supply. Neighbours and the host are not charged.
- x_ta is the RGK1 node nearest each mass (0.05 dex grid, z 0.3), isolated. The field rows do not move r_ta.
- The XJ1 mapping uses one R_fold / r_ta ratio (0.49, z 0.3, self-similar). XJ1's junction is at forest redshifts.
- HF230 was run at g_ext 0 only (A2).
