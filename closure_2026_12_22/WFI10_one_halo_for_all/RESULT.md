# WFI10 result: no single halo mass fits bent light, companion speeds and companion numbers. Light and speeds can be made to agree on lighter halos; the number of companions then does not fit

2026-12-22. Criteria b1e2367fe3 (alone), amendments A1 2bb7c5cf9c, A2 931ccf626f, A3 14b4a02410, all before the fit to the sky. **Information only; adopts nothing; no gate word moves.** kappa = 1/2, 5.41 and L* FITTED. Footings never pooled; none enters the words. "Cold" means cold dark energy, never a particle.

## Answer

**Repeated the same evening.** (1) A blind second program (`second_program/`): light 0.57 +- 0.06 (here 0.65 +- 0.05; by class 0.52, 0.68, 0.51), companions 0.97, 0.88, 0.58 of the simulation's, no one halo for light and numbers (28.0 for 8, chance 5e-4). Same word; its light is lower by 0.08. **Most of that difference is a slip in the blind program's simulated signal** (a concentration from a halo without an edge put into one with an edge, 7, 9 and 13 per cent too strong; found by WFI17): put right, its light is about 0.62. (2) DECADE's light instead of KiDS's (`wfi10_fit_new.out`): NO ONE HALO FITS on both skies (chance 2e-5 and 2e-4). Light over what the halo does to matter is then 0.68 +- 0.17 (DESI) and 0.62 +- 0.12 (fresh), so **"light and speeds agree" holds only for KiDS with DESI's own galaxies and is not firm.** (3) Noisier star masses do not explain it at the noise measured (WFI13). A slip in the row "0.1 dex more scatter" on DESI: 23.2, not 20.8; same word.


| | DESI's own galaxies (main) | fresh SDSS sky |
|---|---|---|
| light, speeds and numbers, one halo mass per class | **NO ONE HALO FITS** (chi-square 28.9 for 5, chance 3e-5) | **NO ONE HALO FITS** (21.6 for 5, 6e-4) |
| rows that change it, of 8 | only the one that leaves the numbers out | the same one |
| light over what the same halo does to matter | 0.97 +- 0.10, **LIGHT AND SPEEDS AGREE** | 0.69 +- 0.11, 2.5 errors, CANNOT TELL |

**In plain words.** Three ways to weigh a lone galaxy were set against the same simulated galaxies. Light says the halos are about half as heavy as the simulation's. Speeds can live with that if the simulation's doubtful companions (orphans, followed by formula) are dropped. But halos that light would have far fewer companions than the sky shows.

| star mass (log) | 10.6 to 10.9 | 10.9 to 11.2 | 11.2 to 11.7 |
|---|---|---|---|
| light over the simulation's | 0.62 +- 0.09 | 0.74 +- 0.07 | 0.60 +- 0.03 |
| halo mass light asks for, dex | -0.33 | -0.23 | -0.47 |
| halo mass speeds ask for, DESI, no orphans / half / all | 0.00 / 0.09 / 0.17 | -0.13 / -0.05 / 0.01 | -0.43 / -0.34 / -0.27 |
| pull from speeds on DESI over that of light's halo, no orphans | 1.09 | 1.11 | 1.09 |
| halo mass numbers ask for, no orphans / all | 0.07 / 0.01 | 0.06 / -0.02 | 0.01 / -0.18 |
| companions on the sky over the simulation's, as it is | 1.05 | 0.94 | 0.67 |
| the same for light's halo, no orphans | forecast nearly none | about 2.6 | about 3.2 |

The number of companions over the simulation's is the same on both skies (1.05, 0.94, 0.67 each).

## What it means

1. **"Galaxies pull like ordinary halos" may be said only with both numbers beside it:** 0.93 +- 0.06 (blind 0.91 +- 0.07) from speeds, 0.65 +- 0.05 from light. WFI2's and WFI4's agreement with 1 rests on the simulation's companions. In light galaxies the speeds hardly notice a lighter halo at all (0.93 of the pull at 0.2 dex less), so there they are a weak test of halo mass.
2. **Whether light and matter feel different pulls: CANNOT TELL.** On the galaxies used for the light they agree within 10 per cent; on the fresh sky, other galaxies with star masses put on DESI's scale by us, light is 2.5 errors lower. The check could not have reached 3 errors for a factor of 0.70 (A3).
3. **It looks like a known open puzzle.** Halo models tuned to how many galaxies there are and how they cluster forecast more bending than is seen, by 20 to 40 per cent for heavy galaxies (Leauthaud et al. 2017, "Lensing is low"). UniverseMachine is tuned in that way. Named causes in print: galaxies placed in halos by more than halo mass, gas blown out, a smoother universe, the satellites' treatment. Halo masses from light in print lie 0.15 to 0.35 dex below UniverseMachine's (WFI8); ours 0.23 to 0.47. We did not read these papers in full for this page.
4. **It is no help to the law.** Fed by stars it needs, by light, 1.1 / 2.2 / 3.4 star masses (canonical; alt 0.9 / 1.9 / 3.0), by speeds 4.0 / 4.4 / 5.0 at the least (3.3 / 3.7 / 4.2). One star mass does not serve both, least of all where light alone would let plain stars do. Its need from light climbs threefold with star mass.
5. **It is no win for standard cosmology either:** the misfit is with its own simulation. The framework's cold field is meant to give the same halos, and carries the same misfit.

## Every host counted once (post hoc, `wfi10_hosts_*.out`)

Light counts every galaxy once; the speeds above count every companion once, so rich hosts weigh more. Repeated with every host counted once: mean pull over halos 0.98 against 0.96 on DESI, 0.92 against 0.94 on the fresh sky. **The weighting is not the reason.** The law then needs 3.7 / 3.8 / 3.9 star masses on DESI (alt 3.1 / 3.2 / 3.2) without orphans.

## Not settled

- **RBS1 read less need from speeds without any simulation:** 2.7 star masses for red and 1.1 for blue lone galaxies of 10.9 to 11.3, with every companion taken to be bound to its host and on random orbits. Here only true satellites are moved by the law, and neighbours keep the box's speeds. The difference is one of method and is not resolved; RBS1's own range runs from 1.6 to 4.8 for red ones.
- **A fourth scale, far neighbours at 3 to 12 Mpc (WFI12): CANNOT TELL**, leaning to the simulation's halos by the heavy galaxies.
- One simulation carries all three forecasts. How many companions a halo of given mass has is its weakest part (WFI5).
- The light above comes from KiDS by one program; the repeats are named at the top.
- Range of halo masses reached: -0.43, -0.53, -0.71 dex. Beyond -0.3 dex few simulated hosts are left.

## Checks

First run: (a) failed (redshift error) and the tilt ran into stripped satellites; both repaired in A2 (`wfi10_checks_first.out` kept). Then: (a) DESI's nine speeds within 0.005 and the three amplitudes within 0.001; (b) a planted -0.20 dex with half the orphans found as -0.20, -0.20, -0.21 and 0.55; (c) a planted light deficit of 0.70 found as 0.73 +- 0.14, 2.8 errors where 3 were asked: right value, too little power, line not moved.

**Expected before:** ONE HALO 0.35, NO ONE HALO 0.45, CANNOT TELL 0.2.

Files: `wfi10_box.py`, `wfi10_fit.py`, `wfi10_checks.out`, `wfi10_fit.out`; post hoc `wfi10_hosts.py`.

Links: [Leauthaud et al. 2017](http://ui.adsabs.harvard.edu/abs/2017MNRAS.467.3024L/abstract), [Lange et al. 2021](https://arxiv.org/abs/2011.02377), [Amon et al. 2023](https://arxiv.org/abs/2202.07440), [Chaves-Montero et al. 2023](https://academic.oup.com/mnras/article/521/1/937/7028805), [UNIONS 2026](https://arxiv.org/abs/2606.23651). Read as search summaries and abstracts only.

## Addendum, 23 December 2026 (WFI20: done again, two programs; the word stays, the size does not)

`../WFI20_one_halo_hosts_found_again/RESULT.md`. Hosts of one star mass were weighted here; companions then fall too steeply. With the lone hosts found again chi-square is 17.3 on DESI (blind 17.9), not 28.9, and 14.8 (17.7) on the fresh sky, not 21.6: NO ONE HALO FITS stands, FRAGILE. The last row of the table above ("nearly none, about 2.6, about 3.2") becomes 2.0, 1.7, 1.8, and 2.8, 2.0, 2.2 if hosts are kept strictly alone. **Do not quote 2.6 and 3.2.**

Termination line: WFI10; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
