# MIC1 FROZEN CRITERIA: form B's own cluster rule with measured stars AND measured gas, on every cluster sample

Written 2026-12-21, committed before any script of this lane exists and before any number of the combination is computed.
**No rule of the theory changes.** Only two inputs change, both to measured values.

## Why

- The record's cluster chain counts stars as 0.034 (or 0.0615) of the gas. SBC1 (2026-11-19) found that every measured
  catalogue gives 0.09 to 0.58, 3 to 10 times more, and that measured stars remove 0.088 dex of the 0.239 dex gap against
  the independent HSC shear.
- Addendum A4 (2026-12-16) raised the gas of the eRASS1 clusters from raw photons. It was graded on KiDS-Legacy only, with
  the old star count.
- The two have never been combined, and A4 has never been tested on the HSC shear, which had no part in choosing it.

## Disclosure (not blind)

Known before writing: every number in SBC1, K2S1, CAG1-6, GPC1, GLC1-3, ESH1, KLC1, RAW13b and A4.
Hand estimates before any run, in the A4-gas cell: HSC level +0.02 +- 0.03 dex; KiDS-Legacy G-OUT-M3 Z about -0.4;
risks: G-OUT-all near -1.9 and G-IN-all at h 0.686 near -2.2 (overshoot).

## Inputs

| input | values |
|---|---|
| stars | S0: the record's 0.034. **S1 (main): SBC1's primary rule per cluster, unchanged** (Akino+22 relation at the catalogue M500 and z, x 1.07 for intracluster light; LoCuSS and SPT their own measured stars) |
| gas, eRASS1 clusters | G0: catalogue x 10^0.005, slope 2.777. G1: A4's F per tercile, slope 2.825. **Gcal (main): lg F_A4 - D, with D from lane GDC1**, slope 2.825 |
| gas, pointed samples | each sample's own published gas, untouched |
| shear | KiDS-Legacy (the card's), HSC-SSP (ESH1); KiDS-1000 beside |

Stars ride on the gas profile, as in the record, so per-cluster stars enter the grader exactly as a per-cluster factor
(1 + f*_i) / 1.034 on that cluster's gas. f*_i uses the corrected gas in its denominator. The catalogue gas tercile of an
HSC cluster is ESH1's stored `tercile_like`.

## Lines (each sample's own registered line, both h, both footings)

- L1: KiDS-Legacy, all 15 keys, |Z| <= 2. The card's key G-OUT-M3 is also named alone.
- L2: HSC, ESH1's word function on the outer level, the 0.5-1.4 Mpc level and the shape: PASSES.
- L3: X-COP |mean| <= 0.05 dex and rms <= 0.10, at its measured stars (SBC1, unchanged by this lane).
- L4: LoCuSS, CCCP, CLASH, XXL, SPT: CAG2 / CAG5's word function at measured stars (SBC1, unchanged by this lane).
- L5: eFEDS groups at 2e14 and 5e13, printed in the same sentence as the headline whatever it says.

## Headline (main cell S1 + Gcal)

- **CLOSED ON INPUTS**: L1 to L4 all pass.
- **CARD KEY AND HSC PASS, BREAKS <list>**: G-OUT-M3 and the HSC outer level pass, something else in L1 to L4 does not.
- **PARTLY**: exactly one of G-OUT-M3 and the HSC outer level passes.
- **DOES NOT CLOSE**: neither.

[FRAGILE] if any of these, alone, changes the headline: gas G0; gas G1; D +- sigma_D; ARF x1.1 gas; stars Kravtsov+18;
intracluster light 0 / 0.40; stellar mass x1.5 / x1.78 (heavier star mix); slope 2.777.

Also printed: S0 + G1 on HSC (A4 out of sample), S1 + G0 everywhere, and the LCDM same-rules reading on HSC (halo mass
from the same baryons at the cosmic share, 0.90 x 0.157), so a pass is never read as an edge over LCDM.

## Checks

- KA1: tercile F through the per-cluster path returns A4's MAIN cells (+1.256 / +1.546) to 0.005 on all 15 keys.
- KA2: record gas returns KLC1's Legacy cells (+3.663 / +3.379) to 0.005.
- KA3: a uniform f* 0.323 on KiDS-1000 returns SBC1's interpolated G-OUT-M3 (+1.49 / +1.30) to 0.03.
- KA4: HSC base +0.2392 and S1 + G0 +0.1515 (SBC1) to 0.001.
- MUTATE: stars x10 must move G-OUT-M3 by more than 2 in Z and the HSC level by more than 0.05 dex.
- If a KA fails, the word is NOT EVALUABLE.

## Not run, and why

K2 with A4's gas: K2 over-predicts LoCuSS, CCCP and CLASH at a combined Z of -4.5 to -6.9 (K2B1). Those samples carry
their own pointed gas, so A4 cannot repair that failure. K2 stays CLOSED whatever A4 does elsewhere.

## Limits stated in advance

- Star masses come from a relation at the catalogue M500, which is itself lensing-calibrated; M* goes as M^0.85, so a 10 %
  mass error moves the level by about 0.003 dex.
- Stars are more centrally concentrated than the gas; the inner keys would rise slightly if that were modelled.
- A pass here is a pass of the RULE "5.41 x baryons held as cold dark energy", which is fitted and not derived.
- Adopts nothing. Changes no gate word: G13a's registered star cells are 0.034 and 0.0615, and only a dated decision of
  Carl's can change them. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; cold dark energy is a gravitating field
  component, never a particle.
