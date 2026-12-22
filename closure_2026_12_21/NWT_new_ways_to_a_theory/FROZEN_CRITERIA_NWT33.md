# NWT33 FROZEN CRITERIA: with the law on everywhere, how much cold dark energy does each system want, and is it one curve?

Committed before any script or number of this lane. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. The lane rules of `FROZEN_CRITERIA.md` section 4 apply in full.
Lane NWT34 works out, without seeing this file, what a kick would leave behind. Section 5 joins the two.

## 1. The question

Reading: the law reads baryons only and works at every distance (SYN11's action, long reach); cold dark energy adds its own Newtonian weight and does not feel the law. NWT28: the full counted lump is far too much in galaxies. NWT27: with the law
off, no single share fits clusters, groups and cluster edges. Never asked in one place: with the law ON everywhere, what share of its counted lump does each system want, from dwarfs to clusters?

**Known before this freeze** (a quick look by the coordinator with NWT27's loaders, no errors worked out, canonical / alt), so finding them again is no news. Share of the 5.41 NFW wanted: X-COP 0.70 to 0.75 / 0.67 to 0.72 inside 0.5 R500, 0.54 / 0.50 at 0.7 R500;
groups at R2500 0.76 and 0.97 / 0.70 and 0.91 (lighter and heavier half), at R500 0.32 and 0.62 / 0.20 and 0.53. SPARC alone wants about none. CK3 (kicked carrier, another reading): groups want a retention of about 0.3 to 0.4, rising 0.2 per dex.

## 2. Part A: the map

For each system: cold mass wanted inside the measured radii = observed minus law(baryons), with errors that include star masses, gas, distance, hydrostatic bias (0 to 20 per cent low, stated as a range, not fitted) and sample scatter; and the same divided by the counted lump
(NWT28's count with the 0.84 correction, extended to groups and clusters by the same code).
Systems: SPARC in five mass classes including dwarfs below lg M_b 9.5, at two radii; the Milky Way from published DR4 curves; KiDS isolated lenses in four bins (KRR; state what a 5, 10 and 15 per cent lower data level does, because NWT32 is open); X-ray ellipticals;
groups at R2500 and R500; X-COP by radius; the G13a clusters. Give the map against lump mass and against the lump's own Newtonian escape speed.

## 3. Part B: is it one curve?

Kept share s, a smooth function of the lump's escape speed alone (then, separately, of lump mass alone) with at most three numbers, never falling, times the counted lump; the kept part either keeps the lump's shape or is puffed by one more number.
**Graded with the gates themselves:** G10a 0.0660; G11a 73.68 on KRR; X-COP mean 0.05 dex; groups by NWT27's rule at R2500, and R500 beside it; G13a |Z| <= 2 in both h cells; Milky Way by G12's published-curve rule.
Word, per footing: ONE CURVE FITS (all rows at one setting) / ONE CURVE FITS BUT FOR (one row, named) / NO ONE CURVE (name the clash).
Beside it, always: the same with no law at all (Newton plus s times the lump, same freedom), so that it is seen whether the law earns its place.

## 4. Controls and MUTATE

s = 0 returns the law alone on every row (0.0541 / 0.0537; 127.03 / 95.08; X-COP +0.467 / +0.435); s = 1 returns NWT28's budget rows after the 0.84 correction. MUTATE: observed cluster masses x 0.6 must change the word or the named clash; exit 1. Lean for the logic.

## 5. The join, done by the coordinator after both lanes have committed

This lane leaves a function `rows(keep, footing)` that takes keep(lump mass, radius, system type) = kept share inside that radius, and returns every row above. NWT34 leaves such functions for the kicks that survive its cosmology lines. The join runs them as they are, with nothing refitted.
Join word: KICK FITS (one kick passes every row) / KICK FITS BUT FOR (one row) / KICK FAILS. A favourable word counts only after a blind review of both lanes.

Hand estimate before any number: ONE CURVE FITS 15 per cent, BUT FOR one row 40 (G11a or the groups), NO ONE CURVE 45.
