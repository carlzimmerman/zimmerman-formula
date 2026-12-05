# AFS2 DEPARTURES (append-only; each entry committed before it is used)

> A formula that holds out is a description of these data, not a theory and not a replacement of rules 5 and 6.
> kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D1 (2026-12-05, before any candidate is evaluated on a real held-out target): known answer (b) fails at the frozen size; the NO POWER line is set by the smallest planted law the test does detect

**Seen at this point:** the incumbent check and the known answers (`CHECKS.md`). That covers the incumbent's held-out
residuals (already seen in AFS1) and synthetic held-out targets only.

**What failed.** The frozen planted law E_P = 0.2 sw(2 (lm + 1)), on synthetic held-out targets at the data's own
errors, is NOT detected:
- the bootstrap passes, but the real gain sits just under the within-class permutation null;
- canonical: G 0.0109 against W 0.0119; alt: G 0.0092 against W 0.0100.

**A power scan on the same synthetic targets** (`afs2_power.py`, `power_scan.json`; amplitude A = 0.2, 0.5, 1.0):
detected at A = 0.5 and at A = 1.0 on both footings. The class-equal rms of E over the powered held-out classes is:

| amplitude | canonical | alt |
|---|---|---|
| A = 0.2 | 0.096 dex | 0.088 dex |
| A = 0.5 | 0.2405 dex | 0.2211 dex |

So the frozen test detects a system-level law only when its effect on the powered classes is about 0.2 dex rms or
more.

**Change.** The NO POWER line of section 3 item 3 (0.02 dex rms per class) is replaced: a comparison reads NO POWER if
the class-equal rms of (E_candidate - comparator's log10 g/g_law) over the powered held-out classes is below the
smallest detected plant's: 0.2405 (canonical) / 0.2211 (alt). Words and pass lines are otherwise unchanged.

## D2 (same time, same numbers seen): the incumbent as used, after the section 4 check

Section 4's rule was applied as frozen; this entry records what it did.
- **KiDS:** AFS1's incumbent (KRR1 at z = 0, AFS1 D3) is NOT the record's form B. Mean sh is -0.544 / -0.577, against
  PD1 P2's -0.133 / -0.150. PD1's kids() run read-only on the same 59 points reproduces the record exactly (-0.1332 /
  -0.1498; worst -0.6345 / -0.6755), so it replaces AFS1's KiDS incumbent.
- **X-COP:** AFS1's incumbent mean residual is +0.155 / +0.147, against RB1 KA-1's +0.0185 / +0.0096. It is not
  reproduced, so X-COP is excluded from the incumbent comparison. X-COP also reads NO POWER, with one held-out cluster.
- **Held-out loss.** These changes move the incumbent's held-out class-equal loss over all seven classes from 0.2178 /
  0.2178 to **0.1570 / 0.1564**, now BELOW the bare law's 0.1737 / 0.1681. AFS1's statement that form B with rules 5
  and 6 fits these classes worse than the bare law rested on its D3 KiDS evaluation and does not stand.
- **Unchanged:** SPARC, LT, dSph (median absolute per-system difference 0.009 / 0.013 dex from X1's iso-AQUAL rows),
  HUD and ellipticals reproduce and are kept.
