# CXC2 departures and choices

**D1. Coarser cells for one shape, and a better first guess.** At about 21:27, after 24 cases with n = 1 had ended and before any case with another n had, the chain with n = 3 was stopped: at R = 0.5 Mpc its cells of 17 kpc needed more than seven minutes for one case. They are 25 kpc now (R/20, as in CXC1's repeats). The first guess of the start speed for clocks with n of 1.5 and more is 2.5 times higher, to save tries. For R = 0.35 Mpc the cells are 28 kpc instead of 25 (R/12.5, as many across the halo as for R = 0.5), and the first guess is 3.2 times free fall for clocks and 2.2 for bodies. None of this changes what is read or how it is graded. No case with R = 0.35 had ended.

**D2. First guess from a finished neighbour.** A case starts from the start speed of a finished case with the same n, R, speed and kind, if there is one. The scene itself is checked every time (5 per cent).

**D3. Distance.** A run is read at the first time step at which the galaxies are at 721 kpc or more. In practice that is 721 to 730.

**D4. Masses with the law's pull.** On the footing rows the pull is raised by 15 or 18 per cent and the halos are made lighter by the same factor, because the light feels the extra pull too. What the light sees is then the same as without it.

**D5. Too fast from rest.** Halos of R = 1.5 Mpc start 3 Mpc apart. Started nearly from rest (0.14 times free fall) they still move apart at 4,250 km/s in the scene. So for them there is no scene at 2,700 km/s, whatever the start. The search now stops when a start at 0.23 times free fall or less is still too fast, and the case is written down as "no scene". It counts among the listed cases, as the page says.

**D6. Rows added without a vote, at about 21:43,** after 48 of the 60 cases of n = 1 had ended. The kindest of them stands at R = 1.5 Mpc, where halos of bodies have no scene at 2,700 km/s and the control is therefore no help. So the same checks and the law's pull are also run at R = 0.5 Mpc, b = 300, 2,700 km/s, where the control is good (`r05_...`). Passages wider than any published model of the Bullet, b = 450 and 600 kpc, are run for clock and bodies (`wide_...`).

**D7. Checks at the kindest case only, at about 21:40.** The rows with one thing changed and the rows with the law's pull are run at whichever n = 1 case stands kindest when all of them are in; the grader refuses them at any other case. The kindest became the smallest halo, R = 0.35 Mpc, passing at 300 kpc (misfit 72.5). The rows of D6 at 0.5 Mpc stay as extra rows without a vote.

**D8. A fault of the search, found at about 22:35, after the words for n = 1 and after the passing case of n = 3 had been seen.** The page asks for the first time the galaxies are 721 kpc apart after the closest passage. The program gave up earlier, at the first moment the galaxies came closer to each other again. For n = 3 with R = 0.5 Mpc that hides scenes: the outcome jumped from "turns round at 352 kpc" to 3,045 km/s with a hair of extra speed. Mended (`patient`): a run now ends when the galaxies have fallen back to half their largest distance, or 3 Gyr after the passage. The cases of n = 3 and n = 2 at R = 0.5 Mpc that read "no scene" are run again; where the mended run finds a scene it takes the place of the case. This can only add scenes, so it can only make a clock's word milder. For n = 1 no case had read "no scene" for this reason; eight slower starts were followed to the end (`cxc2_patient.py`, `cxc2_patient.out`).

**D9. One row more, no vote:** the n = 3 case that passes, on cells 1.5 times finer (`n3_finer`).

**D10. Four cases of n = 0.5 at 4,740 km/s had been left out of the chains.** They were run last, at 22:39.
