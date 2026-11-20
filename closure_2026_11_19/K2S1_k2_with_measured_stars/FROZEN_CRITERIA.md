# K2S1 frozen criteria: CAG3's candidate K2 (NOT ADOPTED) combined with SBC1's measured stellar masses

Written 2026-11-19 BEFORE any K2-with-measured-stars number existed and BEFORE any grading script of this lane was written.
Hash and UTC time in `FROZEN_SHA256.txt`. Amendments go in `AMENDMENTS.md` before the result they affect.
The lane is not blind: CAG3, SBC1, CAG2, CAG5, ESH1, GPC1 results are known (numbers quoted below).
kappa = 1/2 and X FITTED. Cold dark energy is a gravitating field component, never a particle. Not theory closed.
K2 is a candidate, NOT ADOPTED, throughout. No rule is proposed or adopted. Nothing edits the scorecard, any row or `project_apeiron`.
Nothing is committed. No new constant, no retuning: K2's definition (`CAG3.../cag3_rules.py`, mode "K2", sha256 in CAG3's
FROZEN_SHA256.txt) and SBC1's stellar rules (`SBC1.../sbc1_stars.py`, rules frozen in SBC1's FROZEN_CRITERIA.md) are used verbatim,
read only.

## How K2 obtains M_b,tot (read from the code before freezing; model-internal check `k2s1_mbtot.py`, no data comparison)
- K2 normalises the cold dark energy on the record's collisionless zoom profile so that its mass at r_ta is X_nat x M_b,tot
  (`pp["Mfair"] = NAT_RRAT x Mbt`, X_nat = 5.2715). M_b,tot is NOT a cosmic baryon fraction of an independent patch mass, and it is
  NOT "retained gas + stars + an expelled-gas estimate". It is the record's own chain (X73 `_gc2_ext`, unchanged by K2):
  M_b,tot = (1 + f*) x M_gas,ext(< r_ta), where M_gas,ext is a beta model (r_c = 0.15 R500, beta 2/3) normalised to the MEASURED
  M_gas500 at R500 and continued with density slope -2.777 beyond R500 out to r_ta, and r_ta = r_ta_com(M_b,tot) / (1 + z) is solved
  self-consistently (r_ta_com uses Om / Ob, so r_ta grows with M_b,tot).
- On ESH1's 62 clusters (f* 0.034, h 0.672): M_b,tot / M_gas500 median 4.31 (16-84 4.04-4.44); r_ta / R500 7.5;
  d ln M_b,tot / d ln M_gas500 = 1.18 (super-linear through r_ta); f* 0.034 -> 0.323 multiplies M_b,tot by 1.338.
- **So M_b,tot still depends on the measured gas, slightly more than linearly.** K2 moves the charge inward (collisionless profile);
  it does not cut the tie to the measured gas. A cluster with half the gas still gets less than half the charge. The gas-rich
  passing samples are therefore not over-predicted by an M_b,tot that ignores their gas; the risk to them is K2's inward move itself
  (already +0.05 dex over X-COP at record stars) plus the extra stars, which raise M_b,tot. That is tested below on every gas-rich key.

## What is combined (no new constant)
- Model: the record's form B cluster path with K2 replacing the cold function (CAG3 hook, mode "K2"). Stars: SBC1 per-cluster f* =
  M*/M_gas, applied as the record applies f* (Mb = Mg (1 + f*), constant with radius; enters M_b(r) and M_b,tot).
- Primary stars = SBC1 primary: A22c (Akino+22 x (1 + 0.07 ICL)) for eRASS1 x HSC, CCCP, CLASH, XXL, eFEDS, KiDS stack, X-COP
  (K18 direct for the 4 matched X-COP clusters); M19 (0.75 L_K x 1.07) for LoCuSS; C18 x 1.07 for SPT. Mass arguments and gas exactly
  as SBC1's FROZEN_CRITERIA.md.
- Brackets (each applied everywhere, as SBC1): ICL 0, ICL 0.40, IMF x 1.5, IMF x 1.78. Reported only: K18 (SBC1 bracket).
- Reference: K2 at the record's f* 0.034 and 0.0615 (= CAG3's K2 numbers), and base (record law) at measured stars (= SBC1).

## Keys (both footings canonical a0 9.3603e-11 / alt 1.1312e-10; both h 0.672 / 0.686; never pooled)
1. **HSC (ESH1)**: H-Z combined LEVEL L_out (1.9-3.05 Mpc), LEVEL L_anc (0.5-1.4 Mpc), SHAPE A; H-A all 63 L_out as cross-check.
   Words: ESH1's word function per cell; the key word is the common word of the 4 cells, else NO VERDICT (cells disagree).
   Base (record, f* 0.034): L_out STILL FAILS, A PASSES.
2. **CAG2 per-cluster**: LoCuSS, CCCP, CLASH, XXL L_S (CAG2 grader and words). Base: LoCuSS / CCCP / CLASH PASSES, XXL NO VERDICT.
3. **CAG5**: SPT x HST all 13 (base PASSES); eFEDS 2e14 / z 0.35 (base STILL FAILS) and 5e13 / z 0.35 (base NO VERDICT, no power).
4. **Record grader** (CAG3's KiDS driver = SHP20 / ZN4 grader, mode "K2", constant f* per job, SBC1's A2 c_f-table path; cache in this
   lane): all 15 KiDS keys, |Z| <= 2 passes, read at the X7 stack's median A22c f* (0.323) by linear interpolation of Z in
   log10(1 + f*) on the job grid 0.034, 0.0615, 0.10, 0.15, 0.20, 0.30, 0.45, 0.60, 0.80 (SBC1's rule). **Row 20 = G-OUT-M3**, read
   at BOTH the median (0.323) AND the heavy tercile's own f* (0.222); G-OUT-all and G-MID-T3 named. X-COP: |mean| <= 0.05 and
   rms <= 0.10 at X-COP's measured median f* (0.121). Groups |Z| <= 2. SPARC: grader output byte-identical (sorted JSON) to the
   record's BASE_0.034 job.
5. **Rows 35 / 37 (dwarfs)**: galaxy path. Confirmed untouched if the K2 hook is reachable only through `zn1_fn` "fs" mode and the
   row 35 / 37 graders do not call `zn1_fn` (stated from code; no number).

Base-passing keys (for BREAKS) = keys that pass with the record law at BOTH record f* (0.034 and 0.0615), all cells.

## Words per key
- **PASSES**: passes in every cell (samples / HSC: the grader's word PASSES in all cells; KiDS: |Z| <= 2 in all 4 cells).
- **BREAKS**: a base-passing key fails: sample word STILL FAILS or FAILS LOW; KiDS |Z| > 2 in any cell; X-COP mean or rms over the
  line on either footing; groups |Z| > 2; SPARC changed; HSC shape A not PASSES.
- **STILL FAILS**: a key failing at base still fails on the same side (KiDS Z > 2 / HSC level STILL FAILS / sample STILL FAILS).
- **FAILS LOW (overshoot)**: a key failing high at base now fails on the other side (KiDS Z < -2, sample FAILS LOW). Not a BREAK
  (the key did not pass at base) but it does not close.
- **NO VERDICT**: no power, cells disagree, or a sample at over 2 sigma with offset < 0.12 dex. For a base-passing sample the latter
  is written **NO VERDICT (STRAINS)** (SBC1's STRAINS qualifier): not a BREAK, but it blocks CLOSES.

## Overall word (primary stars)
- **NO VERDICT**: any known-answer check below fails, or MUTATE does not bite.
- **BREAKS <keys>**: any base-passing key BREAKS.
- **CLOSES ROW 20 AND THE GAP**: no BREAKS, no STRAINS; HSC L_out and L_anc PASSES in all 4 cells; row 20 |Z| <= 2 in all 4 cells at
  BOTH the median and the tercile reading.
- **PARTLY**: otherwise (no BREAKS, but not all of CLOSES).
- **FRAGILE** flag: any of the four brackets (ICL 0 / 0.40, IMF x 1.5 / x 1.78) changes the overall word or the BREAKS set.
  Brackets are graded at canonical, both h, on every key (record grader at the bracket's KiDS / tercile / X-COP f*).

## Hand estimate (before any run)
- HSC: K2 at f* 0.034 gives L_out +0.10 to +0.12 (CAG3). Stars raise M_b,tot by ~0.11 dex at f* 0.23 and K2's charge scales with it:
  **L_out ~ +0.01 to +0.03 +- 0.028, PASSES**; L_anc ~ 0.00, PASSES; shape unchanged, PASSES.
- KiDS: K2 at 0.034 has G-OUT-M3 +1.51 / +1.33, G-OUT-all -1.20, G-IN-all -1.01. Stars at 0.323 moved base G-OUT-M3 by -2.9 and
  G-OUT-all by -1.5; under K2 (a larger prediction) the move is ~1.3x: **G-OUT-M3 ~ -2.3 at the median (overshoot), ~ -1.0 at the
  tercile; G-OUT-all ~ -3 BREAKS**.
- X-COP: K2 at 0.0615 is -0.053; stars to 0.121 add ~ -0.02: **~ -0.07, BREAKS X-COP**.
- LoCuSS / CCCP (measured stars alone -0.022) gain K2's ~0.06 dex at R500: **~ -0.08, Z ~ -5: STRAINS**; CLASH ~ -0.10 STRAINS;
  SPT ~ -0.08 +- 0.07 PASSES; XXL ~ -0.09 NO VERDICT. eFEDS 2e14 ~ +0.15 +- 0.07 STILL FAILS (near the line); 5e13 ~ +0.28 STILL FAILS.
- **Expected overall: BREAKS X-COP, G-OUT-all (and likely more KiDS keys); HSC level PASSES. Not FRAGILE on the BREAKS side.**

## Known-answer checks (all must pass, else NO VERDICT)
- **KA1 (CAG3 K2 at record stars)**: this lane's K2 HSC H-Z combined L_out at f* 0.034 and 0.0615, canonical, both h, equals CAG3's
  `cag3_hsc.json` K2 cells within 1e-6; the record-grader K2 jobs at 0.034 / 0.0615 equal CAG3's cached K2 jobs (Z within 0.005,
  X-COP mean within 0.001).
- **KA2 (SBC1 base at measured stars)**: base (record law) at primary stars reproduces `sbc1_results.json` within 1e-4: H primary
  canonical 0.672, LoCuSS / CCCP / CLASH / XXL canonical 0.672, SPT canonical 0.672, eFEDS 2e14 primary 0.672.
- **KA3 (ESH1 base)**: base at f* 0.034 reproduces ESH1's H-Z combined L_out +0.2392 (canonical 0.672) within 1e-6.
- **KA4**: hook mode "off" equals the unhooked predictor (H L_out, max diff <= 1e-12).

## MUTATE (must bite)
K2's change applied with the opposite sign (CAG3's K2MUT, max(2 f - g, 0), monotone) at the primary measured stars. Bites if, on HSC
H-Z combined L_out, in every cell (2 h x 2 footings), the mutant moves L_out (relative to base at measured stars = SBC1) in the
opposite direction to K2 and by at least half of K2's move. Reported, not required: the same on LoCuSS L_S and KiDS G-OUT-M3 (median
reading, from K2MUT jobs at 0.30 and 0.45).

## Limits stated in advance
- The record grader takes one f* per job; per-cluster f* inside the KiDS grader is not built (SBC1 limit 1). Row 20 is therefore read at
  two f* values. Stars follow the gas radially (SBC1 limit 2). X-COP graded on hydrostatic masses (CAG3 limit 3).
