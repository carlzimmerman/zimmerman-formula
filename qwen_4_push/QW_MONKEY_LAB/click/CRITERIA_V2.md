# Monkey v2 (formula stage): frozen criteria, 2026-12-13

Frozen before any real v2 run. The v1 CRITERIA.md rules apply unchanged (sealed third per family, within-family
shuffle null, beat the family-mean model on the sealed third, every family within 2 sigma, BOTH footings
separately; a click is a CANDIDATE for a frozen lane, never a result). Changes from v1:

1. **New variable `fg`** (gas fraction M_gas / M_b, linear 0..1), built by `build_v2_gas.py` into
   `data_v2_gas.json` from the record's own data only. Measured for SPARC (rotmod, outermost radius, mass-to-light
   0.5 / 0.7) and HUD-G10c (1.33 M_HI / M_b, HIW1 central convention). Stated 0 for SLACS (gas-poor early types)
   and WB-G2 (stars). X-COP, G13a, KiDS-ISO and KiDS-G11a have no per-row gas fraction in the record: one flagged
   family value 0.5, which carries nothing past the family-mean bar. External field and formation age are NOT in
   v2: the record has no per-row values for most families; adding them would mean inventing data.
2. **Why fg:** at the same lyN the HUDs (fg median 0.85) need less than the law and the gas-poor centres need more;
   v1's six variables cannot tell them apart. SPARC's own fg spread (0.10-0.83, 10th-90th percentile) is the
   within-family lever a real click must use.
3. **New seal seed 20261213** (v1 used 20261212); runs live in `click_runs_v2/`, never in v1's folder.
4. **Cards:** `deck_v2.json` = v1's 22 cards + GAS + WALLS (the proved dead classes).
5. **Known artifact classes, never a click even if the rule passes:** formulas that only separate families by
   redshift (log(log(lz1)), min(lz1, c)), near-zero slopes (a constant), and cancelling huge coefficients.

Dry run (400 generations, no Qwen, deleted afterwards): runs, saves, resumes; no both-footings click.
Adopts nothing; changes no gate word.
