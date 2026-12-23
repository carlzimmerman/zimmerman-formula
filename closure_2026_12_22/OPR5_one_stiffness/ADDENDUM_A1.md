# OPR5 addendum A1: the pairs have been weighed, and for galaxies as heavy as those in the pairs no stiffness is left at the 10 per cent ceiling. By the frozen vote the word stays CANNOT TELL

2026-12-22. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. mu_K in per Mpc.

**What changed.** WGH1 (f96b09cf38, `../WGH1_weighed_pairs/RESULT.md`) measured the halo weight of lone pairs by lensing: 0.88 +- 0.13 of the simulated ones. MGP1 had assumed 1 +- 0.25. Its table replaces MGP1's row in the join. **The rules of `FROZEN_CRITERIA.md` are unchanged.** Not blind: WGH1's numbers and the likely outcome were known when `opr5_a1.py` was written.

| A clock stiff early and soft later: value allowed today | Canonical | Alt |
|---|---|---|
| Before WGH1, hard limits | 0 to 3.52 | 0.63 to 3.35 |
| **Now, hard limits, galaxy of 1e10 Msun (the frozen vote)** | **2.28 to 3.52** | **2.58 to 3.35** |
| **Now, hard limits, galaxy of 1e11 Msun** | **nothing** (needs at least 2.28, may have at most 1.98) | **nothing** (at least 2.58, at most 1.89) |
| Strained limits added | nothing | nothing |
| **Word by the frozen rules** | **CANNOT TELL** | **CANNOT TELL [FRAGILE]** |
| Word with the ceiling of a 1e11 Msun galaxy (reported, no vote) | NOTHING LEFT | NOTHING LEFT |
| One constant | EMPTY, as before | EMPTY, as before |
| One switch in place | ONE SWITCH LEFT [BY RULE ONLY], as before | the same |

## In plain words

Two demands on today's clock now collide. Lone pairs fall as fast as light says, so the clock may not be softer than about 2.3 (canonical) or 2.6 (alt). The action makes a galaxy's halo by itself only if the clock is soft enough, and the heavier the galaxy the softer: 3.5 / 3.35 at 1e10 Msun, 1.98 / 1.89 at 1e11.

**The galaxies in the pairs have about 1e11 Msun of stars each.** For them the two demands do not meet. For lighter galaxies a gap of about 2.3 to 3.5 is left on paper, and both the pairs and the lensing of lone galaxies strain it.

One number has to serve every galaxy, so the 1e11 row is the fairer reading. It does not vote because the frozen rules chose the 1e10 galaxy. The lead put the 1e11 ceiling on this lane's page (0935e8ee91) before WGH1's result was committed.

**What this closes, if it holds:** form B's equation making its own halos with one soft clock today. **What it does not touch:** form B as adopted, whose halos are put in by rule and whose rules carry no slow fall. The price is the same as before: that rule has no equation behind it.

## What it hangs on

- **The ceiling is a tolerance, not a measurement.** 10 per cent extra pull at the halo's edge is allowed. At 20 per cent a gap opens at 1e11 Msun: 2.28 to 2.82 on canonical, 2.58 to 2.69 on alt (too narrow to count). At 5 per cent alt has nothing left even at 1e10, which is why alt stays FRAGILE.
- **The pairs decide the bottom.** Without them the hard limits start at 0 again. Without their widest ring (after the fact) the bottom is 1.61 / 1.89: canonical then has 1.61 to 1.98 at 1e11, alt nothing.
- **Leaving out lone-galaxy lensing or the companions (CLF4) changes no word.**
- 2.28 and 2.58 are straight lines between WGH1's graded values 2 and 3.5. WGH1 graded nothing above 3.5, so nothing is assumed there.
- WGH1's own open points carry over: old and fresh sky differ by about 2 errors, and most weighed pairs lie farther away than the timed ones.
- A clock that went soft only after redshift 0.5 is still not on record with the measured weight.

**Next step that would settle it:** solve the halo of a 1e11 Msun galaxy at mu_K 2.3 to 2.8 and test that extra pull against real outer rotation curves and lensing, in place of the 10 per cent tolerance.

**Fault found on the way.** The first run carried WGH1's last graded value up to every stiffer clock, which section 3 of the criteria forbids here, and it turned the word for a switch in place into CANNOT TELL. Repaired before this page was written; the printed output is from the repaired script. Control: with MGP1's old row the script returns the old result.

Files: `opr5_a1.py`, `opr5_a1.out`.

**Added 2026-12-22, after OPR6** (`../OPR6_heavy_galaxy_halo/RESULT.md`): with real rotation curves of heavy galaxies in place of the 10 per cent tolerance, the collision at 1e11 Msun is not there. The curves are strained only from 3.80 (canonical) / 3.10 (alt) per Mpc, above the pairs' floor of 2.28 / 2.58. The gap is left by weak data, not by agreement, and OPR6's own word is CANNOT TELL [FRAGILE], because no stiffness fits the lensing. The words of this addendum are unchanged; what falls is the reading that heavy galaxies leave nothing.

**Added 2026-12-22, 22:34, after KTP1** (`../KTP1_known_truth_pairs/RESULT.md`): with the slow fall planted in a whole simulated sky the pairs' floor stands on both footings, blind program the same: 0 to 2 per Mpc stay ruled out. This page may lean on that floor of 2. **KTP1 gives no floor between 2 and 3.5** (at 3.5 it reads 4.98 / 4.91, main world only, no vote), so 2.28 / 2.58 stay what they were, straight lines between WGH1's values, neither confirmed nor changed. The floor is narrow at 2, hangs on the lensing weight of the pairs (fresh sky alone: FLOOR GONE) and rests on pairs with a satellite. The pairs' score is the root of a chi-square of four numbers: 5 is about 4.1 standard errors. No word of this page changes.

Termination line: OPR5 A1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
