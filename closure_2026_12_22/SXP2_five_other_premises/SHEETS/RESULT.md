# SHEETS: VOID (canonical) / VOID (alt). Sheets that carry the flux give either the wrong mass law or no even pull; the one version that gives both is form B with other names, where a0 and the vacuum energy stay two free numbers

**After review (BREAKER2, `../BREAKER/SHEETS.md`): UPHELD WITH CORRECTIONS.** Added by the lead; where this page differs, the review holds. The factor 1 + ln(R_o/r) is not fixed by Gauss's law, it is the pull across the sheets; without that part the pull is Newton's exactly and falls short by 35 / 39 at 300 kpc instead of 3.3 to 11.7, so both readings fail; a leak to name: sheets already in place that only shift or bend need no threshold and could carry energy, a TRADE near HCM1; with form B's own share instead of the deep law the one value of s has no finite partner.

2026-12-22. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Stopped at hurdle 2, as the brief asks. Numbers: `sheets.out`. Algebra: `Sheets.lean`. Premises and the three readings S1 to S3: `../board/SHEETS.md`.

## In plain words

The picture is half right. If flux could be kept on flat sheets once the pull is weak, the pull would fall as 1/r, and with a critical pull for leaving a sheet even the square root of the mass comes out. But flux kept on sheets is flux missing elsewhere. Averaged over all directions the pull is Newton's again, up to a logarithm. Galaxies pull evenly all round, so this fails. If instead the sheets open and close with the pull, a medium that settles does it the wrong way round.

## Hurdle 1: the ordinary mass

Data: V^4 = G M a0, pull proportional to the square root of M.

**S1, given sheets with spacing d: FAILS.** Far out g = 2GM/(r d), so V^4 goes as M^2. The data ask for d = 2 r_M, r_M = sqrt(GM/a0): a different spacing for each galaxy.

| mass (suns) | spacing needed, canonical | alt |
|---|---|---|
| 1e8 | 0.77 kpc | 0.70 kpc |
| 5e10 | 17.3 kpc | 15.7 kpc |
| 1e11 | 24.4 kpc | 22.2 kpc |

Over a factor 1000 in mass the pull is wrong by a factor 32. The switch also sits at a length, not at a pull (as K603).

**S3, sheets whose number, spacing, tilt or opening answers the pull: FAILS, for every energy the sheets may have.** Let f be the share of space open along the pull. The static total is f g^2/(8 pi G) + e(state).
- The state with the least total at a stronger pull never has a larger f (`share_falls`). Two lines of algebra; nothing is assumed about e, tension included. So stable sheets close, or turn aside, as the pull grows. This is the reverse of what is needed: the extra pull would be largest near the Sun.
- Then the pull grows at least as fast as the mass (`pull_at_least_linear`): again wrong by at least 32 per factor 1000.
- The same holds for the whole system with the potential solved for, sheets of any shape and any links between them (`response_grows`): the response per unit mass never falls with mass. The data need it to fall.
- Form B in these words is f = g/(a0 + g). No energy gives that share as a least total (`not_form_B`). It sits at a top of the total, not at a bottom.

**Empty space.** Form B's f goes to zero with the pull. So no sheet may be open where nothing pulls. The open sheets then cannot be what fills empty space with energy.

**S2, a critical pull g_c for leaving a sheet: PASSES this hurdle.** Flux fills space down to r_c = sqrt(GM/g_c), then stays on the sheets it is on, about r_c to each side. This gives V^4 = 2 G M g_c/L, with L the logarithm of (outer edge/r_c). So the square root does not need form B's law put in. Two prices:
- a0 is put in, as g_c. Nothing links it to the sheets' tension.
- Flux across the sheets must be stopped completely below g_c. That is a medium that cancels Newton's own term exactly, up to a cap: a tuned edge like HCM1's (K863).

## Hurdle 2: direction. S2 fails here

- **One family of parallel sheets.** The flux per sheet must add up to M, and the middle sheet must carry V^2 = sqrt(G M a0). So the mean half-height of the flux is r_M exactly: 8.6 kpc canonical, 7.8 alt, for 5e10 suns. With the evenest profile allowed it ends at 2 r_M. Above that height the pull along the sheets is zero. Stars, satellites and light at 100 kpc over the pole see none of it. The unevenness is 100 per cent, against the few per cent allowed. All galaxies would share one preferred plane, and a disc standing across the sheets could not turn in circles.
- **Crossed families, or sheets in all directions.** A star then feels the mean over the sheets through its place, and that mean is fixed by Gauss's law, whatever the profile over the sheets (`mean_pull`):

  mean pull = (GM/r^2) (1 + ln(R_o/r)), R_o = where the flux ends.

  This is linear in M and falls as 1/r^2 but for the logarithm. The same mean is what stacked light bending measures, since the galaxies in a stack lie at all angles to the sheets.

| r, 5e10 suns, canonical | form B over Newton | sheets, R_o = 3 Mpc | sheets, R_o = 5 Gpc | short by |
|---|---|---|---|---|
| 30 kpc | 4.0 | 5.6 | 13.0 | too strong |
| 100 kpc | 12.1 | 4.4 | 11.8 | 2.7 / 1.0 |
| 300 kpc | 35.3 | 3.3 | 10.7 | 10.7 / 3.3 |
| 1000 kpc | 116 | 2.1 | 9.5 | 56 / 12 |

Lensing shows a pull falling about as 1/r to some hundred kpc. Even an edge as far as the horizon falls short by 3 at 300 kpc, and it is then 3 times too strong at 30 kpc. If the sheets fill only a share of space, all rows rise by one common factor. That does not repair the shape: from 30 to 300 kpc the misfit changes by a factor 15 (edge 3 Mpc) or 11 (edge 5 Gpc). Alt: same pattern, see `sheets.out`.

**The dilemma in one line.** 1/r by geometry needs sheets that keep one direction over the whole galaxy, and then the direction shows. Evenness needs all directions, and then the geometry is three-dimensional again.

## What is left: form B with other names

Let the sheets carry induced gravitational charge instead of ducting flux. Then the total is linear in g and the theorem above does not apply. This is form B's polarization P, with its W(p) and its exact K = 4 pi G put in. The cube in W could come from sheets that only collide, whose energy goes as (number)^3. But their net tension must vanish: any tension leaves a threshold, below which nothing answers. For 5 per cent in the pull at 0.01 a0 the threshold must stay below 1e-5 a0. Such sheets then hold at most about 1e-5 a0^2/(4 pi G), which is 1e-7 to 2.5e-7 of the vacuum energy wanted (s = 40 to 103). **So the sheets that answer cannot be the sheets that carry the vacuum.** a0 comes from their collisions, rho from something else: two free numbers. On its own this version would be a TRADE; it is not this lane's premise.

## Hurdles 3 and 4: not reached

- Weight, stated only: a network at rest that is stretched has w = -2/3. For w = -1 new sheet must be made at the rate that keeps the area per volume fixed. Nothing in the premises makes it (near row K746).
- No s for the geometries, since no version is alive. **Values of s tried: one**, by hand, before the program: deep law only, energy of fully opened sheets set equal to the vacuum's, s = 1/6, kappa 8.68 / 7.19. Outside the window on both footings; its reading (S3) is dead.

## Walls of KTN1 section 4

1 not the answer in other words: S1, S2 pass, S3 with form B's share fails. 2 premises before the number: yes, not blind. 3 time: not worked out. 4 Sun and planets: S3 FAILS (extra pull largest at strong pull); light: S2 FAILS. 5 every pull: S2 not worked out. 6 shape: S2 has its own, not set against SPARC, since it already fails.

## Not shown

- S2's fields are worked out by hand for r well outside r_c, with the flux entering the sheets at about r_c. The evenest profile is an estimate; the mean half-height and the mean pull do not depend on it.
- `share_falls` needs a medium at rest at its least total, coupled as open share times g^2. A driven medium, one stuck at a top, or one that carries charge is outside it.
- That a star feels the mean over the sheets through its place is a premise. If each star kept to sheets that carry flux, it would see 1/r, but stars at the same place would then feel different pulls.
- The sheets' own weight is left out. Weight that shifts at vacuum density is slow (HCM1 section 5).
- The range of the lensing signal is quoted from general knowledge of the literature, not measured here.

## Nearest rows

K843 (sheet, by name only), K603, K746, K863, K365 and K562 (tension solved for the target). TKB1 concerns quantum numbers of a two-dimensional screen, not flux.

## Files

`sheets.py`, `sheets.out`, control `sheets_MUTATE.out` (must fail); `Sheets.lean`, `lean.out`, control `Sheets_MUTATE.lean`, `lean_MUTATE.out` (must fail). Five theorems, standard axioms only, no unproved step; the third compile was the first clean one (the proof of `mean_pull` was rewritten, no statement changed except that an unused premise was dropped). All checks pass; both controls fail as they must.

Termination line: SXP2 SHEETS; information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
