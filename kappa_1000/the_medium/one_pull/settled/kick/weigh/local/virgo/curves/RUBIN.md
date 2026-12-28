# Rubin's curves of 26 small discs in Virgo against the local action (28 December 2026)

**CANNOT TELL on both footings. No row of the data or of the action changes it. That was expected: with the noise these curves really have, the test is too weak.**

They lean mildly the way the [line widths](../README.md) did, towards the law and away from the action. They add no word of their own, and the two tests must not be added up: same discs, tilts, masses and places.

Lines first: [LINE_RUBIN.md](LINE_RUBIN.md), committed before a speed of a disc inside Virgo was opened. Not reviewed by a second reader. Information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled.

## The numbers ([grade.out](grade.out); [one](read_one_canonical.out), [two](read_two_canonical.out), alt [one](read_one_alt.out), [two](read_two_alt.out))

| canonical / alt | seen | if the law is kept | if the action is right, PLAIN |
|---|---|---|---|
| **Reading one:** ln odds, law over the action, PLAIN (line 4.5) | **+2.1 / +2.2** | 1.3 / 1.4 in the middle, -1.5 to 3.7 / -1.6 to 4.0 | -1.6 / -1.8 in the middle, 0.9 at most in 95 of 100 |
| the same, KIND | +0.7 / +0.8 | 0.5 / 0.5 | -0.3 / -0.4 if KIND is right |
| **Reading two:** discs 0.15 dex or more under their like | **4 / 4** | 4.5 / 4.6 | 6.8 / 7.1 |

- **PLAIN is disliked:** made-up Virgos in which it holds reach such odds in fewer than about 1 of 20.
- **KIND is not touched.** The odds are 2 to 1.
- Every row of the data gives odds on the law's side in reading one, from +1.2 to +4.0 over PLAIN. None reaches the line.
- Even a reach of 400 kpc, which the line widths ruled out, is only disliked here (+3.9 over PLAIN, canonical).

## Why it is so weak

- **Few small discs.** Only 4 of the 26 are below 1e9 Msun, 7 below 10^9.5. In most of the other 19 the action takes little or nothing over the short stretch a slit sees.
- **Rubin's curves scatter more than I had assumed:** 0.09 to 0.14 dex outside Virgo, and 3 of 21 discs there are far too slow with no cluster to blame.

## Corrections to the page before

- [Its table](README.md) gave Rubin's curves a chance of 0.56 to 0.84 to confirm HARD PRESSED. **With measured noise it is about 0.02.** The scatter there was my assumption, and the star masses were on the lighter scale.
- **Hydrogen maps of all 55 are weaker too** ([small noise](after_maps_0.03.out), [Rubin's noise](after_maps_0.083.out)): a chance of **0.30 to 0.72** to rule the action out if the law is true, not 0.83 to 0.97. For HARD PRESSED 0.85 to 0.97.

## Are Virgo's discs too fast?

The line widths had them 0.04 to 0.06 dex fast. Here reading one says +0.05, but with the centre speed held at Rubin's own it says 0.00 ([after_fixed.out](after_fixed.out)). With star masses on the lighter scale it is +0.15. **So these curves give no sign of it that would stand.**

## Slips

- **In two discs, NGC 4351 and NGC 4383, the outer half of the curve exists on one side only.** With the centre speed free the fit then means nothing (+0.58 and +0.88 dex). Seen after the reading. With the centre held fixed the odds are the same, +2.06 against +2.08.
- Rubin's centre speeds were first read from the wrong column. Found on the discs outside Virgo, before the lines.

## Files

`rubin.py`, `rows.py`, `after.py` (beside, no vote).
