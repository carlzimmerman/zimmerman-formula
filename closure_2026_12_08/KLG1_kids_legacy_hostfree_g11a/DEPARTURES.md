# KLG1 departures

Each entry is committed alone, before the number it touches. kappa = 1/2 and 5.41 FITTED. Footings never pooled.
Adopts nothing; changes no gate word.

## D1 to D3: findings of the independent review (written 2026-12-08 22:06 UTC, before any Legacy file is on disk and before any Legacy number)

The review (an Opus subagent that was not told what the author intended) read the four committed scripts against
`KLG1_CRITERIA.md`. It found no mismatch that would change a primary word. Its sha256 values for KSY1's, HFG1's and
LFX1's sources match the ones the scripts check. No script is edited. Three points are recorded.

**D1. What "randoms built exactly as KSY1 built them" means on Legacy.** KSY1's loop draws one random per lens as a
source position, with `rng.integers(0, len(raS), NL)` and seed 20261203. The draw therefore depends on the
catalogue's row count and row order. On Legacy the random positions are different from KiDS-1000's, and they are drawn
over all 1347 tiles, including area that holds no lenses. Random i carries lens i's redshift and mass bin but is not
near lens i. So the frozen phrase holds for the procedure only, not for the positions or the footprint.
- What it touches: only the F1 fragility row with randoms subtracted. That row can set the FRAGILE mark; it cannot
  set the primary word.
- Decision: the row runs as coded, unchanged. The result states this limit beside any FRAGILE mark that this row alone
  sets.

**D2. MUTATE runs on the Legacy profile only.** `klg1_grade.py --mutate` writes `klg1_MUTATE.out` / `.json`
whatever the label, so a KiDS-1000 run would be overwritten. The frozen MUTATE is the Legacy one (criteria section 6);
no KiDS-1000 MUTATE is run.

**D3. Arrival check on the decompressed file.** `klg1_arrival.py` on the 7 GB `.gz` could force a full
decompression in memory. The coordinating session computes the sha256 and size of the downloaded `.gz`, gunzips it to
a plain `.fits` beside it, and runs the arrival check on that file with `--fits`. Both hashes are reported.

**Notes that are not departures.**
- HFG1's own build checks (KA-sets, KA-ISO, KRR1's builds) feed the lane's NOT EVALUABLE gate through the imported
  code. They do not depend on the catalogue.
- The Legacy grade does not itself re-check K0; the order of work does (K0 passes before the download starts).
- The frozen MUTATE scales the data down by 0.185 dex at 0.5-1.1 Mpc. W10's gap had the data high, so this is the
  opposite direction. It is run as frozen: either sign is a planted misfit the grade must catch.
