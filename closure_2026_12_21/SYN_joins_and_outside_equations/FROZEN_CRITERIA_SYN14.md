# SYN14 frozen criteria: the measured discs against a law that pulls ordinary matter only

2026-12-22. Committed alone, before any measured warp was compared with any prediction. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2) graded
separately, never pooled. Carl's yes for the download: 2026-12-22, two files of Zenodo 23343105 (Desmond and Ferreira 2026, CC BY 4.0): `dfw_catalogue.tar.gz`, `dfw_measurement.tar.gz`; checksums equal the published ones.

## 1. The question

If the law reads baryons only and the cold part falls as Newton says (NWT9, NWT26, SYN11), stars and gas feel an extra pull dA from their neighbours and the cold halo does not. The disc then sits off the centre of its halo, toward the neighbours, and bends like a shallow bowl. SYN12 forecast 2.4 sigma
for lone discs and 5.9 to 7.4 with group members, without the real discs. Here each of the 3,968 real discs gets its own forecast, size and direction, from its real neighbours.

**Seen before this freeze:** the paper's own result (no pattern for its own model, either sign), the sample's masses, sizes, distances and statistical errors, the sky coverage of the neighbour tables. **Not seen:** any measured warp beside any forecast, or the warps' distribution.

## 2. The forecast

1. **Neighbours, all from tables on disk:** SGA-2020 (positions, r and g magnitudes, redshifts), SDSS redshifts, 2MRS. Star mass from r and g - r, scaled to the discs' own catalogue masses; gas as in SYN12. Hot gas left out (kind to the theory). Galaxies with a redshift and no magnitude get the typical faint mass, and are left
   out once. Groups by friends of friends with a link that grows with the survey's thinning.
2. **Unknown depth.** Only the sky positions are sharp. Depths of group members are drawn from a round group; other neighbours from redshift, 200 km/s of random motion each, and the known clustering. At least 24 draws. The forecast is the mean over draws; the spread enters the fit as extra variance.
3. **dA:** the nonlinear sum of the disc and all neighbours, not a sum of single laws, with NWT26's reach at its lens edge (n = 8, n = 10) and once without a limit. The method must return SYN12's grid solution and the exact two-body force within 20 per cent, or be scaled to them with the scale stated.
4. **The bend:** ring model with the law's own stiffness (SYN12's operators), each disc's real size and mass and the paper's halo for it, as seen edge-on, through the paper's matched filter and its measured loss from seeing. Four cases: halo slope 0.5 or 1; halo **rigid** (as in the paper and SYN12) or **live**. Live: the
   cold density answers to the moved potential, rho = rho(Phi), so its centre follows the disc in part. SYN12 named this as open; it lowers the bend.
5. **Sign:** z along +v = N sin(phi) - E cos(phi), the paper's frame; w1 has the sign of dA along v.
6. Discs whose dA exceeds what the halo can hold are taken out, and counted.

## 3. The fit

w1 (r band, matched filter) = A x forecast + b + noise. Noise: a Gaussian core, its width free in four bins of angular size, plus wide outliers that carry no signal; the errors and A^2 times the spread of the draws added. A may have either sign. The theory says A = 1; form B says A = 0. Error of A: from the
likelihood and from 1,000 random flips of the forecast's sign; the larger counts.

**Before the real fit:** mocks made of the measured warps with random signs, with A = 0 and A = 1 put in, must return A within its error and the stated error within 20 per cent. If they do not, the method is mended before the real fit is opened.

## 4. Words, per footing

The forecast's size is uncertain by about a factor 1.8 at two sigma (SYN12), so the theory is given 0.55 and not 1. z = (0.55 - A)/error. Judged for n = 8 and n = 10, in the case (slope, rigid or live) that is **kindest to the theory**.

- **RULED OUT BY THE DISCS**: z at least 5 for both reaches in the kindest case.
- **STRAINED**: z from 3 to 5.
- **SEEN**: A/error at least 5 and A from 0.55 to 1.8. Not to be believed before an independent repeat, the i band, and discs without a close neighbour on the sky (its light can fake this sign).
- **NOT DECIDED**: anything else. If 0.55/error is below 3 in the kindest case, say **NO POWER**.

If the word depends on rigid or live, say so in the first line. Group members and lone discs are fitted separately and printed beside the word, whatever they say. The no-limit case and form B (A = 0, no bend) are printed without a word of their own; if A differs from 0 by 3 errors, say that something bends discs.

## 5. Controls

Two-body force; SYN12's grid; the halo that is not live returns the rigid one; the paper's own suppression with its own halo and Newton's stiffness within 15 per cent; i band; close neighbours out; top 1 per cent of forecasts out; the paper's outlier list; forecasts turned by 90 degrees (along the disc) must give no signal; forecasts
handed to the wrong disc must give none. MUTATE: signal A = 1 added to the data; the word must change and the run exit 1. A second program by someone who has not read the first repeats dA and A before the word is reported.

Expected, written now: RULED OUT 0.35, STRAINED 0.15, NOT DECIDED or NO POWER 0.4, SEEN 0.1.

Termination line: SYN14; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
