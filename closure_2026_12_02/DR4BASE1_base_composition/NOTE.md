# DR4BASE1: what the DR4 base extract holds, against DR3 (counts only; before any catalogue exists)

2026-12-02, about 17:25 UTC, while the registered builder was in its last stage (F) on DR4. Read-only on the builder's
cached stage files. No registered cut is applied as a cut, no catalogue is built, no velocity is read, nothing is
fitted. kappa = 1/2 FITTED; footings never pooled. Nothing here is a result or a verdict; DR3 numbers are for scale.
Script `base1_counts.py`, output `base1_counts.out`.

## Counts

| | DR3 | DR4 |
|---|---|---|
| base stars (the frozen WHERE) | 4,582,547 | 5,013,512 |
| of them fainter than G = 20 | 331,311 (7.2 %) | 928,587 (18.5 %) |
| `ruwe` NULL | 0 | 797,180 (15.9 %) |
| proper-motion error above 5 mas/yr | 0 | 14,438 (5 rows at 1e10) |
| stage C candidate pairs | 380,438 | 2,005,178 |
| stage D pairs (after triple and cluster cleaning) | 214,002 | 307,799 |
| stage E chance pairs, all 30 realisations | 3,285,936 | 37,572,295 |
| chance pairs with a star fainter than G = 20 (realisation 0) | 69.7 % | 99.1 % |
| chance pairs with a `ruwe`-NULL star (realisation 0) | 0 % | 71.6 % |
| stars with \|b\| > 15, G < 17, parallax > 4, parallax S/N >= 40 | 1,390,755 | 1,402,051 |
| of those, `ruwe` NULL | 0 | 145,774 (10.4 %) |
| of those, `ruwe` < 1.4 | 1,193,389 | 1,107,660 |
| stage D pairs with both stars passing those conditions and `ruwe` < 1.4 | 43,088 | 37,964 |
| of those at 2-30 kAU | 11,107 | 9,932 |

## What the counts say

1. **Why stage F is slow on DR4.** The chance-alignment estimate is a kernel density over all shifted-sky chance
   pairs. DR4 gives it 37.6 million of them, 11.4 times DR3's 3.3 million; 99.1 % involve a source fainter than
   G = 20. DR4's base holds 2.8 times as many such faint sources as DR3's. The stage is working, not stalled; its
   run time is not known in advance (the builder prints nothing until it ends).
2. **The size of the pool.** After the builder's own pair search and cleaning, 9,932 DR4 pairs at 2-30 kAU have both
   stars passing the star-level conditions above with `ruwe` < 1.4; on DR3 the same count was 11,107, and DR3's final
   sample was 6,210 pairs. Every remaining registered cut can only remove pairs from this pool (image multiplicity,
   extinction, mass window, radial velocity, the multiple-star screen, the third-star cones, chance alignment, the
   velocity-error cut). So the DR4 sample cannot exceed about 9,900 pairs, the registration's nominal 30,000 is out of
   reach under the frozen cuts, and the forecast figure of about 8,000 is near the top of what is possible. The final
   number is not known until the primary build.
3. **Empty RUWE.** 10.4 % of the bright, nearby, well-measured stars have a NULL `ruwe` in DR4 and fail cut 7 as
   coded (owner decision 2026-12-02d, "Keep as coded"). That is the main reason the pool is smaller than DR3's.
4. **The five rows with a proper-motion error of 1e10** are bright stars (G 9.9 to 15.4); they sit in 3 stage C
   pairs. The audit's worry (DR4WBA I2) that such a row could wipe out pairs around it did not materialise.

## What this does not say

Nothing about gamma-hat, about any label, or about which way the result will go. The registered power forecasts
(decision 2026-11-05c, section 2) are stated for sample sizes of 8,000 and 30,000 pairs and for 6,210; which applies
is decided by the primary build's pair count, not by this note.
