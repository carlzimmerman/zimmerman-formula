# SYN13 frozen criteria: does the blank star-mass fault in the KiDS catalogue change the lensing row G11a?

2026-12-21. Committed alone, before any shear stack or model of this lane. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings canonical (a0 9.3603e-11) and
alt (1.1312e-10 m/s^2) graded separately, never pooled. The lane rules of `FROZEN_CRITERIA.md` section 3 apply.

## 1. The fault

GAP1 (b431d94cce, by-product) found that the LePhare column MASS_MED is blank (-99) for 27 per cent of the KiDS bright sample. `lr_lenses.npz` (181,477 "isolated" lenses) and the neighbour counts behind G11a's model (SLS1, ISO1)
used a pool that drops them. MASS_BEST exists for all of them.

**Seen before this freeze** (`SYN13_clean_lens_list/lead_check/count13.py`, counts only, no shear): the blank galaxies are 239,058 against 661,720 counted, brighter (median r 18.8 against 19.5) and heavier (median log M* 10.69 against
10.42). On 6,000 random lenses 24.6 per cent keep a missed neighbour that breaks the rule. **The same blank galaxies 100 to 110 Mpc away along the line of sight give 25.1 per cent.** So the photometric distances are too coarse for the 10 Mpc
window to pick out true neighbours, and most of the 24 per cent may be chance. RAW11's information rows are also known: a stricter window (f20, f30) lowers the 0.5 to 1.1 Mpc excess from +0.113 to +0.076 and -0.015 dex (canonical, DR4.1).

G11a's graded data are Brouwer et al.'s published stack, not this list. Whether their own isolation used the same blank column is not known; look in the paper once and say so.

## 2. Part A, the data side (our own stack, RAW11's per-lens sums, nothing re-measured)

Three lens sets from W10 = the 181,477: **clean** (missed-neighbour lenses removed), **sham** (those with a blank galaxy 100 to 110 Mpc away removed; the same number of lenses within 5 per cent), **all**. Each graded by RAW11's GRADE-S at CENTRAL
against its own model (own mass bins, own neighbour recount from the pool Part B uses), DR4.1 and Legacy, both footings.

Deciding number: D = the change of log10(data / model) at 0.5 to 1.1 Mpc, clean minus sham, with a paired jackknife error on the same 200 patches.

- **LEAK MATTERS**: abs(D) at least 2 of its errors on both catalogues, same sign.
- **LEAK DOES NOT MATTER**: abs(D) below 2 errors on both, and the error of D at most 0.05 dex.
- **NO VERDICT**: anything else.

## 3. Part B, the model side (the graded row)

Neighbour counts redone with the full pool (blanks filled from MASS_BEST + 0.15, the same scale as the rest), with SLS1's and ISO1's own counting code, for the lens set each stored grade used. Then G11a graded exactly as ISO1 and KRR1
grade it on the published 48 points: form B, the law alone, and form B with the stored counts.

- **WORD HOLDS**: form B still above 73.68 at CENTRAL, and no R_3 variant changes word.
- **WORD WOULD CHANGE**: form B at or below 73.68 at CENTRAL.
- **NO VERDICT**: the stored counts or grades are not returned.

Also reported: the shift at each of the five radius groups; the law alone; how much of the extra neighbour mass comes from galaxies of unknown true mass; RAW11 graded with the new counts.

## 4. Known answers and controls

The stored neighbour file returns exactly with the old pool. RAW11's stored information rows (W10, f20) return to 0.002 dex. MASS_BEST against MASS_MED where both exist: median and spread. A plant: Part B with every blank galaxy moved to a random position on the sky must give no change beyond
its noise. MUTATE (blank galaxies' masses times 30 in Part B; data halved in Part A) changes a word and exits 1.

## 5. What it would mean, written now

If both words are "does not matter" and "holds", every lane that read this list stands, and that is the result. If Part B changes the word, nothing is adopted: it goes to Carl with an independent repeat first.

Expected: Part A LEAK DOES NOT MATTER 0.6, NO VERDICT 0.25, MATTERS 0.15. Part B WORD HOLDS 0.9.

Termination line: SYN13; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
