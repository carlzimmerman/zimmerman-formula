# LCK3 RESULT: CONSISTENT (canonical) / CONSISTENT (alt)

Criteria `../FROZEN_CRITERIA.md` section 3, committed alone first (local 23f5b0d6da). Readings of the rule are in `DEPARTURES.md`, written after the sweep and meant to be before T-A was computed. The audit notes this order cannot be checked: the files were untracked and share a time stamp with `lck3.py`. Information only; no gate word moves; kappa = 1/2 FITTED; footings never pooled.
`SWEEP.md` is the read-only sweep of the record: every z ~ 0 determination with a stated error, what each assumes, which rows reuse the same galaxies, and the rows kept out as withdrawn or contaminated.

## 1. One coupling, five data sets (T-A, the word)

| data set | row | canonical | alt | stat / sys (canonical) | what it assumes |
|---|---|---|---|---|---|
| SPARC rotation curves | SHO15 | 0.533 +- 0.087 | 0.441 +- 0.072 | 0.039 / 0.078 | law x/(1+x), round relation, mass-to-light marginalised (route B), ladder and flow distances at H0 67.4 |
| Milky Way, Gaia DR4 curve | SHO36 L2 | 0.545 (-0.115 / +0.156) | 0.453 (-0.097 / +0.128) | 68 % 0.462-0.639 at central baryons; the rest is the five-row baryon envelope | the action's full field in the disc's true geometry (L2); baryon census; shared 3 % level error |
| KiDS-1000 weak lensing | W4-06 | 0.520 +- 0.252 | 0.430 +- 0.209 | 0.091 / 0.235 | isolated blue lenses of Brouwer et al. 2021, window g_bar 10^-13.3 to 10^-11.9, nu_simple, lens stellar mass +- 0.2 dex |
| MIGHTEE-HI | CFG493 P2 | 0.444 +- 0.154 | 0.367 +- 0.128 | 0.034 / 0.150 | HI line widths, width recipe, flux tie, nu_mono |
| WALLABY DR2 | CFG493 P3 | 0.266 +- 0.105 | 0.220 +- 0.087 | 0.064 / 0.083 | gas points, Hubble-flow distances (lever +2.28 in log a0 per log D), nu_mono |

| footing | mean | chi2 / dof | p | word | largest pair | cluster ceiling (SHO32) |
|---|---|---|---|---|---|---|
| canonical | 0.456 +- 0.053 | 4.72 / 4 | 0.317 | **CONSISTENT** | SPARC vs WALLABY, 1.96 sigma | mean + 2 sigma 0.56 < 1.41: CONSISTENT WITH CEILING |
| alt | 0.377 +- 0.044 | 4.72 / 4 | 0.317 | **CONSISTENT** | SPARC vs WALLABY, 1.95 sigma | 0.47 < 1.17: CONSISTENT WITH CEILING |

The two footings give the same word and nearly the same chi2, as they must: each value is one measured a0 divided by sqrt(rho), and the footing changes only rho.

**Which pair disagrees most, and why.** SPARC (0.533) against WALLABY (0.266), 1.96 sigma; next is the Milky Way against WALLABY, 1.79. Without WALLABY the other four give p 0.96. The gap is consistent with the distance scale, the leading candidate on record, but that does not prove it is the cause. WALLABY rests on Hubble-flow distances, and its a0 moves by +2.28 in log for each log of distance (CFG493's lever). Inside SPARC the same split is printed again and again: SHO15 route A gives 0.567 on ladder distances and 0.343 on flow distances. SHO23 route (a), disc field, gives 0.587 against 0.368: a gap of +0.468 +- 0.209 in ln a0, relabelling chance 5.1 %. CFG397, h102 and p46 split the same way (SWEEP.md). Other routes split much less: SHO15 route B gives 0.569 against 0.524, and SHO23 route (b) gives 0.535 against 0.447 (relabelling chance 35 %). MIGHTEE also rests on flow distances and sits at 0.444. So the split depends on the route, and the distance reading explains part of the gap at most.

## 2. Information (no word)

- **Statistical errors only: TENSION**, p 0.006 on both footings, largest pair SPARC against WALLABY at 3.6 sigma. The agreement rests on the systematic errors, chiefly distances and the baryon scales.
- **KGD1 L1 in place of W4-06** (all isolated lenses, 1.009, 68 % 0.669 to 1.525): p 0.12, still CONSISTENT. The largest pair becomes WALLABY against this lensing row, 2.09 sigma.
- **Other SPARC rows in place of SHO15** (SHO23 full field 0.494, SHO23 gas-dominated 0.522, the BTFR row K558-A 0.450, SHO15 at its cautious 21.5 %): p from 0.36 to 0.46, all CONSISTENT.
- **Within SPARC** (same galaxies; pair z at correlation 0 / 0.8): largest SHO15 against K558-A, 0.73 / 1.58. The rest are under 1.2.
- **Splits of one data set, as printed (T-C).**
  - Milky Way, L2, inside against outside 12 kpc: 0.803 against 0.615 canonical, 1.0 sigma on the 68 % intervals. Both halves ask for a larger kappa than the full-range 0.545 (SHO36 lines 31-32).
  - SHO23 disc field, inside against outside two disc lengths: 0.711 against 0.495. No interval is printed, and SHO23 warns the whole sample fits worse with the disc field.
  - Ladder against flow: the pattern above.
- Shared systematics among SPARC, MIGHTEE and WALLABY are not modelled (DEPARTURES item 4). CFG493's own GLS over those three gave chi2 2.010 / 2, p 0.366: consistent, with the correlations in.

## 3. What this does and does not show
- Five independent data sets agree with each other on one kappa at z ~ 0 within their stated errors, on both footings. That is agreement with each other, not with 1/2. The pulls of 1/2:
  - from the canonical mean (0.456 +- 0.053): 0.8 sigma;
  - from the alt mean (0.377 +- 0.044): 2.8 sigma;
  - from WALLABY alone: 2.2 sigma (canonical) and 3.2 sigma (alt).
- SPARC, the Milky Way and lensing agree to 0.1 sigma as the rows stand. The Milky Way row carries its own caveats (SHO36 RESULT lines 27-38 and 47):
  - Both halves of the curve ask for more (above).
  - Without the shared 3 % level term, the full range gives 0.733 (68 % half-width about 0.025, which SHO36 calls too small).
  - The halo-free star counts would push it higher still.
  With 0.733 in place of 0.545, T-A depends on the error assumed:
  - the row's envelope errors: p 0.053, CONSISTENT by a hair;
  - errors scaled in proportion: p 0.12, the audit's check;
  - SHO36's own +- 0.025: INCONSISTENT.
  The frozen representative is L2 with the envelope, so the word stands, but it is fragile to the Milky Way's level term.
- The spread comes from the HI surveys. Distances are the leading candidate on record, not a demonstrated cause.
- This does not tell the coupling reading from "kappa = 1/2 fitted". Both need one a0 everywhere at z ~ 0 (criteria 3.6). What it tests is that a0 is universal, which the law already assumes.
- Not new in kind. CFG493 (SPARC, MIGHTEE, WALLABY, p 0.366), FTG1 (those plus the Milky Way) and KGD1 (SPARC, lensing, Milky Way, dwarfs, wide binaries: NOT DECIDED between 1/2 and 0.461) have pooled or compared these before. What is new is the consistency test with the 12-21 values (SHO15, SHO36 L2) and W4-06, on both footings, with a frozen rule.
- Rows that do not enter, because the frozen words ask for a total error with a systematic or for a determination of kappa:
  - In the band:
    - wide binaries, KGD1 W1, 0.431 [0.291, 0.638];
    - the Local Group dwarfs, KGD1 D5, 0.656 [0.441, 0.969].
    Adding both gives p 0.47.
  - Off the band (named after the audit, all recomputed here):
    - KGD1 W2, 0.311 [0.270, 0.357]: adding it gives p 0.11.
    - WBY1, 0.695 (+0.057 / -0.027): Delta chi2 = 1 only, fit chi2 96/15. Adding it gives p 0.001, INCONSISTENT.
    - Z08 ATLAS3D, 1.010 [0.962, 1.061], and Z08 all-542, 0.907 +- 0.060: stat only, slope-fixed line. Each gives p below 1e-6, INCONSISTENT.
    - A81 strong lensing, 1.183 +- 0.377: SWEEP calls it kappa-blind.
  - Their errors are statistical only or the rows do not determine kappa, so the frozen rule keeps them out and the word stands. But at their stated errors WBY1, ATLAS3D or all-542 alone would make T-A INCONSISTENT. The CONSISTENT word holds only for rows with a systematic budget. The classical, M31 and ultra-faint dwarfs sit high and are open-ended (KGD1 D1, D3, D4). Their excess is the record's known pressure-supported liability, not a value of kappa.

## 4. Checks
K2: kappa = 1/2 returns 9.36032e-11 and 1.13120e-10, ratio sqrt(0.6847). K3: p = 1 for equal values; a planted 3-sigma pair gives p 0.00270. K7 and K8: all 20 input numbers and the split numbers appear verbatim in their source files.
4 of 4, exit 0. Mutation (`lck3_MUTATE.out`: rho_crit on canonical, errors halved in K3): K2 and K3 fail, exit 1.
Lean (`../LCK_WORDS.lean`): `lck3_canonical_consistent`, `lck3_alt_consistent` by `decide` on p in units of 1e-4; the false twins in `../LCK_WORDS_MUTATE.lean` fail.

## Files
`SWEEP.md` (read-only sweep, written by an Opus agent and read by the lead before use), `DEPARTURES.md`, `lck3_inputs.json` (every value with its source file and verbatim string), `lck3.py`, `lck3.out`, `lck3.json`, `lck3_MUTATE.out`, `lck3_MUTATE.json`. Run: `nice -n 15 python3 -B lck3.py`.
