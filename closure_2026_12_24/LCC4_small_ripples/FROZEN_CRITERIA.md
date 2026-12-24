# LCC4 frozen criteria: do small ripples really grow as RFM3 says, from the relativistic action?

2026-12-24, on Carl's request to prove the ripples next, after [LCC3](../LCC3_expanding_universe/RESULT.md). Committed alone with [LCC4_Statement.lean](LCC4_Statement.lean), before any proof. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0 and a0 > 0, so for both footings alike, never pooled. Cold dark energy, never a particle. No data are read.

## 1. The question

[RFM3](../../closure_2026_12_23/RFM3_relativistic_form_with_a_carried_state/RESULT.md)'s claim C8 has two halves: the pull of the small ripples stays below the threshold, and they grow like those of ordinary cold matter to 0.6 per cent. The second half was computed there from a growth equation that was **written down, not derived from the action**. Here the equation is to be derived: every field of the action rippled, every field varied at every place and time. Can it be proved, and is it exact?

**Seen while preparing, before this page:** it is not exact. RFM3's equation d'' + 2H d' = 4 pi G rho d with lam in H alone is the limit of waves much shorter than the horizon. The law for a wave of any length is in R2; the difference is of order (a H/q)^2.

## 2. The targets, in words

H = a'/a, rho = rest mass over a^3, the ripple of the metric is g_00 = -(1 + 2A), g_0i = d_i B, g_ij = a^2 (1 + 2C) delta_ij, matter is moved by v. "Allowed" means: to first order in the height of the ripple the action stays stationary under every change of every field, at any place and time.

| | statement |
|---|---|
| **R1** | the equations of small ripples, of any shape: a ripple is allowed if and only if they hold. Nothing is pushed: y and kap of the ripple are the same everywhere, the flux only builds up below the threshold |
| R2 | a wave cos(q x): one potential for matter and light, A + B' = -(C + H B); Poisson's equation for it with the full G, whatever lam is; every kind of cold matter, whatever its charge and state, grows alike; and the mean height h obeys h'' + 2H h' = 4 pi G rho d, d = (h - 3H a^2 h'/q^2)/(1 + 12 pi G rho a^2/q^2). lam enters only through the size a |
| R3 | such waves exist for every start: any heights and speeds of all kinds at any time, for some time before and after |
| R4 | at lam = 0 this is the textbook law d'' + 2H d' = 4 pi G rho d, for waves of every length |
| **R5** | against ordinary cold matter (same matter, Lambda, wave; lam = 0): at equal size ripples have grown at least as much, and at most by the factor (size/size at the start)^(9 lam/10) more; waves of every length, through the matter age and Lambda's |
| R6 | RFM3's number: at lam = 0.001 from recombination to today less than 1 per cent; and RFM3's starts lie in the band that R5 allows |

## 3. What counts

- **PROVED:** R1 to R6 as frozen, no `sorry`, only Lean's three standard axioms, everything (LCC1 to LCC3 too) compiled again from source at the end.
- **PART PROVED,** with the names of those that are missing. A statement found false is said to be false and is not quietly changed; a corrected one stands beside it under a new name.
- **Altered statements, each to be proved false in Lean:** (F1) R2 with Poisson's G weakened by 1 + 3 lam/2, as the expansion's is; (F2) R2 with the height h itself in place of d as what pulls; (F3) R2 with the cold charge itself counted as weight beside the rest mass; (F4) R4 for the height h in place of d, that is, RFM3's equation taken as exact for a wave of any length; (F5) R5 with "at most as much" in place of "at least as much": the clock's lam would slow the growth.

## 4. Done before this page was committed

[lcc4_known.py](lcc4_known.py) holds the frozen equations against known answers by other routes: the action written with the slices' own curvature, other time slices of the uniform universe, Einstein's equations from curvature for a wave of the matter age, and direct integration of the growth. 13 of 13 pass ([output](lcc4_known.out)); with two wrong numbers put in, 5 of 13 fail ([output](lcc4_known_MUTATE.out)). While it was written three check lines failed from slips in the check itself (two overall signs, and lam put to zero in the ripple but not in the background); no statement was changed for them. This shows the statements to be likely true. It proves nothing.

## 5. What no word here says

- Not that the theory is right, and nothing about kappa, 5.41, the threshold, eps, K, q or 900 km/s. The growth is that of ordinary cold matter: this lane shows that the push, the clock and the calm charge leave it standing, not that anything new comes out.
- **Small means infinitely small.** How large a ripple may be before the push sets in is C8's first half (its pull 0.19 and 0.15 of the threshold), which needs the measured spectrum of ripples and stays computer work. What happens when ripples collapse to halos is not touched.
- **Only the ripples that go with density.** Gravity waves (C5) and swirls are left out of the ripple; that they do not mix with density to first order is textbook and is not proved here. That there are no new waves (C6) is not proved either.
- **Matter is dust with no random motion,** without radiation; so nothing here holds before the matter age, and ordinary gas has no pressure.
- **Each state f is a given constant.** Changes of state (meetings) are outside the action.
- The frame is fixed: the clock's time is used, and coordinates in which the slices are only stretched, not sheared. That such coordinates can always be chosen for these ripples is textbook and not proved.
- The equations of ripples at lam = 0 are textbook, and growth with lam is known from khronometric gravity and the cuscuton. What is ours is that the push, the clock and the calm charge go through with it, and perhaps the bound of R5, whose novelty was not searched.

Expected, written now: R1 0.8, R2 0.9, R3 0.85, R4 0.9, R5 0.9, R6 0.95.

Termination line: LCC4; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
