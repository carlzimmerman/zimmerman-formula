# DGT1 RESULT: TOO SMALL OR THE WRONG SIGN, both footings, not fragile

2026-12-24, lane of GPN1. Rules: FROZEN_CRITERIA.md (commit c2a1deb80a, alone, before any galaxy model was run). A calculation: how much do speeds change with gas share x if the theory's full equation, div[ mu(g/a0) g ] = -4 pi G rho_ordinary with mu(x) = x/(1+x) - 0.003, replaces the simple form used ring by ring?

**Putting the true shape of the discs into the equation does not make gas-rich discs slower at their edge. It lowers their speed inside, where the data do not ask for it, so the law's miss in "edge minus inside" gets worse.**

## The numbers
Shares carry the error of the calculation only, not of the need. Slope on x of log(V full / V simple), dex per factor ten in gas over stars at one ordinary mass. Error = half the range over eleven other ways to build the discs. Rivals: halos by star mass meet every need; the simple form gives 0 by construction.

| | needed | canonical | alt | share explained |
|---|---|---|---|---|
| **last ring, S_edge** | -0.062 +- 0.019 (line widths) | **+0.0023 +- 0.0032** | **+0.0024 +- 0.0032** | -4 +- 5 % |
| **edge minus inside, S_diff** | -0.072 +- 0.021 fresh | **+0.0163 +- 0.0051** | **+0.0164 +- 0.0052** | -23 +- 7 % |
| the same | -0.050 +- 0.014 SPARC | | | -33 +- 10 % |
| the line width itself (no vote) | -0.062 | +0.0006 +- 0.0038 | +0.0007 +- 0.0039 | -1 +- 6 % |
| at 2.2 disc lengths (no vote) | | -0.019 +- 0.004 | -0.020 +- 0.004 | |
| 30 / 60 / 100 / 300 kpc (no vote) | -0.059 +- 0.017 (companions) | -0.002 / +0.002 / +0.001 / +0.000 | same | 0, at most 4 % |

The word is the same in all twelve rows on both footings: S_edge runs from -0.003 to +0.004, S_diff from +0.010 to +0.020. No row comes near a quarter of the need. Full and quasi-linear equations agree to 0.0013.

**With the full equation the law's misses become** (observed minus forecast):

| | simple form | full equation |
|---|---|---|
| line widths | -0.062 +- 0.019 | -0.064 +- 0.019 |
| edge minus inside, 164 fresh measured discs, canonical / alt | -0.072 / -0.070 | -0.092 / -0.090 (+- 0.019, chance only) |
| edge minus inside, SPARC, shifted by the made-up discs' S_diff (SPARC itself not solved) | -0.050 +- 0.014 | about -0.066 +- 0.015 |

## Why
- **At the last ring** only 2 to 6 per cent of the ordinary mass lies farther out, however gas-rich the disc. The full equation gives 0.8 to 1.4 per cent more speed there, nearly the same for all.
- **Inside** two or three disc lengths it gives 4 to 10 per cent less speed, more so where the pull is weak. Gas-rich discs have fewer stars, spread wider, so they lose most.
- **How wide would the matter have to lie?** In a Kuzmin disc, where the answer is exact, geometry takes 0.05 dex at the last ring only if about 80 per cent of the mass lies beyond it (`dgt1_after_reach.out`). Real discs hold 2 to 6 per cent there.

## Companions
They are 30 to 300 kpc out, far beyond the disc. Geometry cannot help there, and does not. A side remark: the 0.003 in mu lifts speeds at 300 kpc by 0.036, 0.018 and 0.009 dex (alt 0.039, 0.020, 0.010) for ordinary mass 10^9.7, 10^10.3, 10^10.9, the same at every gas share. Companion lanes that use the simple form should count it in the level. It does not touch the slope.

## What was new and what was not
**Mostly a confirmation.** GSH1 (RESULT_A2.md) had already put its 164 fresh discs through the quasi-linear form and found +0.001 at the edge and +0.019 in edge minus inside. New here: the theory's own equation with its 0.003, solved directly, in those same 164 discs (+0.0021 +- 0.0005 and +0.0199 +- 0.0028, canonical; `dgt1_after_discs_*.out`); the line-width discs, their ring and the width itself; thickness and flaring; the far field; the bound on how wide the matter must lie.

## Tests of the method (`dgt1_test.out`, before the rules)
Round bodies: right to 0.0001 dex. Kuzmin discs: right to 0.002 dex. A planted slope of -0.0176 comes back as -0.0178, an absent one as +0.0001. A finer grid moves S_edge by less than 0.0002 and S_diff by +0.0005.

## Attack on this result
1. **The made-up discs are smooth:** no bulge, no molecular gas, no arms, no warp. Bulges sit mostly in gas-poor discs and make them rounder inside, which should make the wrong sign stronger. Not computed.
2. **Star sizes that do not lean on gas share** (r7) bring S_diff down to +0.010, still the wrong sign.
3. **Ring at 0.7 of the usual:** the layout GSH1 assumed (1.12 and 1.28 times a point's pull) is then off by -0.016 per unit of x, in the simple form as well. At the ring GSH1 used it is off by +0.001. So GSH1's main number stands, but its variant with the smaller ring (x5) carries a layout error of that size.
4. **Hydrogen that falls more slowly** (r4) gives -0.009 against GSH1's fixed layout, nearly all of it from layout, not from the equation: at most a seventh of the need. GSH1 counted a layout lean of 0.025 among its errors.
5. The equation takes the cold dark energy as settled and in full supply. Short supply is GWP17's and GWP18's question, not this one.
6. **The outside pull of neighbours** (remark only): form B and the theory on record have none, and GSH1 has shown it is not the way out.

## What it means for the puzzle
The shape of the discs is closed as a way out. It also cannot be left out: a theory that keeps this equation has to explain edge minus inside of about -0.09, not -0.07, in the fresh discs. Whatever mends the puzzle must work at the edge and out to 300 kpc and leave the inside alone.

## What would settle it further
Solving SPARC's own galaxies with their measured star and gas profiles, bulges included, would replace the shifted SPARC number above. It will not change the word unless most of a gas-rich disc's mass lies unseen beyond its last ring.

## Departures
The first canonical run was stopped by the 88 second limit after eleven of twelve rows. The program was then changed only so that a run can go on in parts (file handling); r11 and all of alt ran after that. "Inside" is the mean here, the middle value in GSH1. The 164 measured discs were run after the fact on a coarser grid (main row there +0.0024 and +0.0164).

Files: `dgt1.py`, `dgt1_canonical.out`, `dgt1_alt.out`, `dgt1_after.py`, `dgt1_after_fine.out`, `dgt1_after_reach.out`, `dgt1_sizes.py`.

DGT1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
