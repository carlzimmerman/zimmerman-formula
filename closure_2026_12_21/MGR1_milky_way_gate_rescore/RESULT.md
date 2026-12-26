# MGR1: gate G12 (the Gaia DR4 Milky Way curve) re-scored with the repaired outer speeds

2026-12-21. Criteria 696d950ed4, committed before any repaired score. Information only; adopts nothing; the official word changes only by Carl's decision.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled. In the plane form B is CFG553's sealed RM-v curve ("form B with a round cold component").

**Result: G12 PASSES (FRAGILE) on both footings.** On its own stars and by its own rule, with the outer giants thinning out as fast as measured, the curve still reads LEVEL.
Canonical moves toward the halo (Delta -0.48 to -6.11; the gate fails at -9), alt a little away from it (+0.23 to +2.02). **The pass is worth little: with an ordinary halo as the truth the gate would hardly ever have failed.**

| | canonical | alt |
|---|---|---|
| T1 the gate by its rule, 39 bins | **PASSES**, Delta -6.11 (chi2 form B 40.3, best halo 34.2) | **PASSES**, Delta +2.02 (32.2, 34.2) |
| T2 could it have failed? | **COULD NOT FAIL**: Delta -0.7 to -2.0 with a halo as the truth | **COULD NOT FAIL**: -0.35 to -4.25 |
| T3 Cepheids and Gaia-placed giants, measured errors, 17 ring speeds | **WOULD PASS**, Delta -4.6 (p form B 0.14, halo 0.36) | **WOULD PASS**, Delta -1.0 (p 0.30, 0.36) |
| 14 single changes | one turns T1 to FAILS (section 2) | the same one |

Delta = chi2 of the best of the four halos predicted in advance minus chi2 of form B; negative favours the halo. Best halo in all of these: 1.38e12, the heaviest, with the lightest baryons allowed.

## 1. What the repair does to the gate's curve (km/s)
| R (kpc) | 8.2 | 10.2 | 12.2 | 14.2 | 16.2 | 18.3 | 20.2 | 22.2 |
|---|---|---|---|---|---|---|---|---|
| official (SB1, release day) | 229.3 | 226.9 | 224.9 | 219.7 | 216.8 | 212.1 | 202.1 | 194.8 |
| repaired | 230.6 | 228.3 | 233.7 | 235.1 | 234.7 | 229.0 | 213.7 | 211.2 |
| form B canonical / alt, catalogue baryons | 226.3 / 231.6 | 222.6 / 228.4 | 217.0 / 223.2 | 211.5 / 218.1 | 206.7 / 213.5 | 202.5 / 209.5 | 199.4 / 206.5 | 196.7 / 203.9 |

- Between 12 and 22 kpc the repaired curve stands up to 30 km/s above form B canonical and 23 above alt (catalogue baryons), and the gate still passes both. That is its error model: 3 % per bin, 3 % common, 2 % for the model, baryons free by 10.5 %.
- It is probably lifted too far: at 12 to 16 kpc it is 8 to 9 km/s above the Cepheids and the Gaia-placed giants. With the two lower measured rates it is 2 to 4 above them, and Delta is -5.3 and -4.9 on canonical: same word.
- The slope rows get no better: the logarithmic slope over 15 to 27.5 kpc is -0.342 +- 0.077 (official -0.309 +- 0.072) against -0.157 to -0.137 (canonical) and -0.145 to -0.126 (alt).
- With random errors only (no weight, by the frozen file rule) both models are excluded on both footings.

## 2. Why the pass says little
- **T2.** If the Galaxy had one of the four predicted halos, the whole-curve row would still pass form B at least 87 times in 100. With T3's smaller errors, at least 97 in 100 (after the fact).
- **The rule for several analyses.** A row fails only if all analyses agree. Our own curve would hardly ever read "halo preferred" if one of those halos were the truth, and as long as it reads LEVEL it blocks a fail by any other team's curve (certified in Lean). Monari et al.'s published V(20), 217.9 +- 2.8,
  is 4.7 sigma above form B canonical (2.1 above alt); Dillamore et al.'s 214.9 +- 3.5 is 2.9 (0.8). They get different labels on canonical, so the row reads "analysis dependent".
- **What takes the power away** (added the same day, `mgr1_power.py`). LFL1's own table of required errors comes back, 6 entries of 6. With the gate's bars per bin and no common error, the two heavier halos would have failed form B canonical clearly (Delta -17 and -36).
  The 3 % common error of the whole curve removes that (-0.9 and -2.0). A curve to 27 kpc with 3 % per bin and a common error of 1 % could fail form B on both footings (-12.6 / -10.2); with a common error of 2 % canonical stays above the line at any error per bin down to 1 %.
- **The allowance for the model.** In T3 form B canonical passes thanks to the 2 % model floor, about 4.5 km/s per ring. At 1 % it would read PREDICTED HALO PREFERRED (-9.3); with none, both models are excluded on both footings (after the fact).
- **The one change that fails.** Letting the density slope fall back to 1/3 at 18 kpc puts a cliff of 20 km/s into the curve; both slope rows then read BOTH EXCLUDED, so the halo is out as well. It is an artefact of the assumption, but the frozen rule calls the word FRAGILE for it.

## 3. What the speeds do show (after the fact, no frozen word)
- **A step near 12 kpc in both tracers.** Speed minus form B, beyond 12 kpc against inside 11 kpc: Cepheids +11.1 +- 1.5 (alt +10.2 +- 1.5), giants +10.8 +- 2.7 (alt +10.4 +- 2.7) km/s.
- **No allowed model follows it.** Form B on either footing, the four halos and the halo fitted to DR3 leave a step of 9 to 15 km/s at any allowed baryon scale, 7 to 11 sigma of the listed errors.
  Those errors hold nothing for structure in the disc (arms, warp, streaming). NCM1 and GAX1 found that streaming alone does not remove the excess.
- So the misfit is not special to form B. The best halo is somewhat closer: it leaves +6.3 km/s beyond 12 kpc, form B +9.6 canonical and +8.1 alt.

## 4. Correction
GDL1's trial (-15.1 on canonical) was made on MWD1's curve of DR4 giants. The gate does not use that curve; it uses SB1's release-day curve, where the same kind of repair gives -6.1. The trial said nothing about the gate's word.

## 5. Checks
- Known answers: SB1's curve and bootstrap band returned exactly; the official score -0.475 / +0.227 with every label; the release-day diagnostic -0.73 / +0.30; the full-covariance score equal to LFL1's to 2e-15; GAX1's ring excesses to 0.001 km/s.
- Mutations M1 to M4 pass. Each of the nine checks was fed one planted fault and turned to FAIL, alone (`mgr1_bites.out`).
- `MGR1_LEAN.lean`: 12 statements hold; all 12 of the false twin fail.

## 6. Limits
- Not blind (criteria, section 0). Not reviewed by a second reader.
- SB1's distances are not re-measured. The thinning rate comes from GAX1's sample of giants and is measured to 18 kpc only.
- T3 is self-built and assumes steady circles apart from the listed errors. Its Cepheids at 8 to 10 kpc are 3 to 7 km/s faster than in OCR1C's curve; the cause was not traced. With OCR1C's values T3 reads -6.1 / -1.1, the same word (p of form B canonical 0.011).
- **Put right on 26 December, after the [audit by Astra 63](../../astra_63_push/claude_sabotage_events/EVENTS.md).** This line said that inside 27 kpc the comparison cannot come out in form B's favour and that a tie is its best result. **That is false,** and a page of 2 December had already said that it is not to be repeated ([DR4LFC1](../../closure_2026_12_02/DR4LFC1_lfl1_inner_reach_correction/CORRECTION.md)). With small enough errors the comparison can read FORM B PREFERRED, when stars and gas weigh less than the middle of their allowed range: in the lower 45 per cent of it on canonical, the lower 34 per cent on alt ([scan](../../closure_2026_12_02/DR4LFC1_lfl1_inner_reach_correction/BAND_SCAN_2026-12-18.md)). With errors of the size registered for older curves of this kind it reads LEVEL everywhere. This puts right what the test could have shown. It is no result for form B, and no word on this page changes. The same false sentence stands in section 7 of `FROZEN_CRITERIA.md`, which is not edited.
- The halo has the freedom of four masses.

## Files
`mgr1_prep.py` (star file, kept outside the repository), `mgr1_core.py` (pinned scorers), `mgr1.py` (T1 to T3), `mgr1_sb1_repaired_mwb1.json` (the repaired curve in the scorers' format), `mgr1_extra.py` (sections 2 and 3, after the fact), `mgr1_power.py`, `mgr1_bites.py`, `mgr1_lean.py`; outputs `.out` and `.json`; `DEPARTURES.md`.

## Later the same day: who decides the gate

Carl's decision (b), [`CARLS_DECISION_2026-12-21b_G12_WHO_DECIDES.md`](CARLS_DECISION_2026-12-21b_G12_WHO_DECIDES.md): published DR4 measurements decide G12 and the self-built curve is information. `g12_rule.py` (output `g12_rule.out`, `.json`) applies it: NOT DECIDED on both footings, all 13 planted checks pass. A published curve that follows a halo now fails form B on each footing; under the old rule the self-built curve blocked that. The decision file calls a fail on canonical likely once Monari's covariance is out; the script, run after it, says it is closer than that: the gap is -10.1 with independent points and -9.5 to -7.7 with neighbours correlated over 1 to 8 kpc, against the line of -9.

**Missing from that decision file (added on 26 December).** It lists what was known when the rule was written, Khoperskov et al.'s speed at the Sun, level, among it. It leaves out the same paper's density of dark matter near the Sun. A day earlier that had read EXCLUDED (vertical) for form B on canonical, 3.61 sigma, by a row registered on 24 November ([DR4LIT7](../../deepseek_push/AGENTS_2026_12_21_DR4_SWING2/DR4LIT7_third_party_dr4_mw_score/RESULT.md)). This lane's criteria say that such rows are not part of the gate; that is a reading of the word "curve", and nobody had put the choice to Carl. With the row counted, G12 would read FAILS on canonical too. **Carl decided the same day that it counts;** the next section has it.

## 26 December: the density near the Sun counts

Carl's decision, [`CARLS_DECISION_2026-12-26_G12_DENSITY_COUNTS.md`](CARLS_DECISION_2026-12-26_G12_DENSITY_COUNTS.md): the density of dark matter near the Sun counts in G12, marked fragile, by the rule registered for it on 24 November. [`g12_density.py`](g12_density.py) applies it ([output](g12_density.out)). The speeds' votes come from `g12_rule.py` and the density's label from the sealed scorer, both unedited.

| | density, solar masses per cubic parsec | off the measured 0.0117 +- 0.0008 | word of G12 |
|---|---|---|---|
| form B, canonical | up to 0.0088 | 3.61 sigma: against | **FAILS, FRAGILE**, by this row alone; before, NOT DECIDED |
| form B, alt | up to 0.0098 | 2.34 sigma: not against | FAILS, by the mass inside 50 kpc alone, as before |
| ordinary halos as counted | 0.0057 to 0.0063 | 6.8 sigma: against | FAILS, as before (20 and 50 kpc, now also this row) |
| the same, drawn in by their galaxy | 0.0090 to 0.0102 | 1.9 sigma: not against | FAILS, as before (50 kpc) |

- **Form B's card is 9 / 5 / 3 on each footing.** The reachable maximum stays 11/17 and 10/17: with today's votes standing, new data that follow form B exactly would leave canonical at NOT DECIDED.
- **The halos are those HEQ1 graded for the speeds;** their stored speeds come back within 0.07 km/s, and the bare ones' density agrees with the textbook formula.
- **No tightened halo escapes the gate now.** By their speeds, those 0.10 to 0.16 dex lighter than the average were NOT DECIDED (HEQ1 had tried one, 0.1 dex lighter). By the density they fail, 3.7 sigma and more. From 0.2 dex lighter to 0.1 dex heavier every one fails, on each footing. A halo fitted to the Milky Way alone was not read here.
- **Checks:** all pass. With the error doubled, and with the row left out, the checks that must fail do. The first run had joined the speed curve by straight lines, which made the tightened halos' density hang on the step by 0.8 per cent; a check caught it.
- **Not blind.** The rule was changed with the result known.
