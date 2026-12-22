# BRC: balls round the centre. FROZEN CRITERIA, committed before any lane starts
2026-12-22. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt, never pooled. Cold dark energy, never a particle.
**Not blind.** The coordinator's quick look (`quick_look/NOTE.md`) came first. The five numbers below marked "by hand" were set with its scores in view. The lanes test; they may not re-tune, except where a lane says "scan".

## Why
PKW5 showed that "the stronger pull wins" fails when it is decided per soft window: law and halo add up. OVL1 decides it at each point with a local field, and then outside pulls enter and discs strain. Here it is decided at each radius of a sharp ball round an object's own centre. An even pull from outside does nothing by construction, because the energy reads only matter inside balls.

## The energy
U = Newton's energy of all matter - T1 - T2.
- **T1, the galaxy law on ordinary matter.** For each peak p of the ordinary matter blurred by a Gaussian of variance s = r^2/3: T1 = Sum_p Int_{r > L} dr D_p(r) V1, V1 = Int_0^{Mb} [H(m, r) - G C/r^2]_+ dm. Mb and C are the ordinary and the cold matter in the sharp ball of radius r round p.
- **T2, the far law on all matter.** The same with the peaks of all matter: V2 = Int_0^{M} [H2(m, r) - G m/r^2]_+ dm, H2 = law(sigma G m/r^2), law(b) = b/2 + sqrt(b^2/4 + a0 b), M = Mb + C. Stars, gas, cold matter and light feel T2 alike.
- **The centre factor** D = [det(-s Hess rho_s / rho_s)]^(1/2) x [rho_s/(rho_s + X rho_mean)]^(3/2) at the peak. rho_mean is the cosmic mean of the matter that the term reads. X = 100 in T1, 1 in T2.
- **H and H2 are solved, not chosen:** a lone point mass must give law(b) - b at every radius (T1, no cold) and [law(sigma N) - N]_+ (T2), with the push that comes from D itself counted. `quick_look/var2.py` does it for T1.
- **C and M are counted less the cosmic mean.**
- **By hand:** the power 1/2, the blur s = r^2/3, X = 100, **sigma = 0.05**, the cut L (30 pc to start). That is five, besides kappa, 5.41 and L*. Say so wherever a pass is reported.
- The two terms add. Also report the row with only the larger of the two extra pulls.

## Lanes. Each commits CANDIDATES.md alone before its first number, then programs, then results
| lane | question | words |
|---|---|---|
| BRC1 health | Is it a sound energy? Both variations; momentum and energy; the law between two bodies; peaks that merge or are born (is the force finite, integrable, a kick?); a galaxy off centre in its own halo; is the energy bounded; are discs stable | HEALTHY / HEALTHY EXCEPT (named) / FAILS AT (named) |
| BRC2 discs | G10a and G10b on SPARC with counted halos and without; pull toward the disc at the Sun, 66.4 +- 2.2; the least L that the outer star clusters allow, line 90 pc; dwarfs | ALL FIT / FAILS AT (named) |
| BRC3 outside pulls | The 3,968 discs of SYN14 (needs 0.55 less than 3 errors away, or 0.55 less than 3 errors tall = NO POWER); LVM1's companions; what a neighbour does to a body's own pull (line 5 per cent at 10 radii) | HOLDS / STRAINED (3 to 5) / RULED OUT (over 5) / NO POWER |
| BRC4 lenses and hot gas | G11a's KRR 73.68, Li et al. 30.58, X-COP 0.05 dex, groups at R2500, G13a; scan sigma 0.02 to 0.16. **Is a law needed at all?** Compare with the same halos and no law, and T2 alone | JOINS / JOINS BUT FOR (named) / DOES NOT JOIN |
| BRC5 growth and gas | Matter growth within 2 per cent and gas at k 3 within 5 (PKW2's lines and mesh), T1 and T2 on; do halos grow heavier under T2, and does BRC4's halo count still stand? | GROWTH HOLDS / GROWTH FAILS / FRAGILE |

**A complete theory is not on offer here.** G11a misses in the quick look (133 / 119). The best word possible is "an action with no outside pull that misses only G11a, with five numbers by hand".

## Known beforehand, and to be said in every result
1. With counted halos and no law at all SPARC already passes (0.0589). So passing G10a is no evidence for T1.
2. T1 letting go at X = 1 gives good lenses and is ruled out by the straight discs (7.0 / 7.9 errors); at X = 100 the discs have no power and the lenses are those of halos alone. T2 is there because of this.
3. sigma = 0.05 was picked on Li et al. and KRR. A pass on those two rows at that sigma is a fit, not a forecast.

## Rules for all lanes
Lines are the record's; graders are read, not rewritten. A control that must fail (MUTATE) exits 1. Lean for the exact statements, with an altered twin that fails. Verify a pass as hard as a fail. RESULT.md leads with the word per footing. DEPARTURES.md for every change. Folder: `BRCn_<name>/` beside this file. A favourable word counts only after a blind review.
