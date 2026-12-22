# R5: the settling cloud on 33 galaxies outside SPARC (2026-12-21)

**UNDECIDED, LOW POWER, FRAGILE.** On new galaxies the frozen rule gains +1.0 in -2 ln L over the round relation (+0.2 errors) and +7.8 over the action (+0.6 errors). It is neither supported nor contradicted. The gain seen in SPARC (about +0.6 per galaxy) is not repeated here (+0.03), but this sample could hardly have shown it.

CRITERIA.md: frozen 2026-12-21 22:21:41 EST, before the first comparison (`CRITERIA_SHA.txt`), sha256
9e48878b6c01656f7772b898471ee7a4983d88e7b6bc8b9d3fe9e3cd2dfe625b. Simulations ended 22:24:17, then the test ran once (`parts/order.txt`). Not edited since; see DEPARTURES.md.

## Result (COMPUTED, `r5_test.out`), gain in -2 ln L
| radii, a0 free | galaxies, points | settling over round | without best 3 | settling over action | round cloud over round |
|---|---|---|---|---|---|
| **clean (decides)** | 32, 393 | **+1.0 = +0.2 errors** | -3.2 | **+7.8 = +0.6 errors** | -8.8 = -0.7 |
| clean inside | 23, 186 | -2.3 = -0.5 | -5.7 | +11.0 = +1.3 | +3.8 = +0.4 |
| beyond two lengths | 29, 207 | +3.5 = +1.7 | +0.8 | -2.0 = -0.3 | -7.7 = -1.4 |
| all | 33, 455 | +5.1 = +0.9 | +0.4 | +12.4 = +0.8 | -12.5 = -0.9 |
| dwarfs alone, clean | 9, 112 | -2.1 = -0.4 | -6.2 | +6.9 = +0.6 | -11.1 = -1.1 |
| THINGS alone, clean | 2, 28 | +0.3 | | +0.4 | 0.0 |
| PHANGS alone, clean | 21, 253 | +2.7 = +1.4 | 0.0 | -1.7 = -2.8 | -1.9 = -2.2 |

Clean, a0 held: canonical -0.3 and +8.2; alternative +0.9 and +7.9. Same word on both. FRAGILE because the gain changes sign without its three best galaxies.
Size of the action's disc effect, clean: +0.16 +- 0.64. The sample cannot tell 0 from 1.

## Power (COMPUTED, 6 simulated samples each, clean, `r5_power.out`)
| truth | settling over round | settling over action |
|---|---|---|
| round relation | +0.2 (-2.9 to +2.2) | +9.7 (-0.7 to +20.6) |
| action's field | +2.3 (-0.6 to +4.2) | -10.1 (-20.2 to +0.6) |
| settling rule | +4.5 (+1.7 to +6.2) = 1.8 errors | +10.9 (+0.8 to +21.6) = 1.7 errors |

- The observed +1.0 is typical of a true round relation or action. It is below all six samples made with the settling rule, by about two of their scatters. Six samples, and the simulations contain no mass-model errors, so this is a hint against, not a result.
- With a true settling rule, SUPPORTS came in none of the six samples (2 errors over the round relation in 3, over the action in 2, never both).
- Why so weak: the CO curves lie where the baryons already pull at about 1.6 a0, so the laws differ there by only 1 to 2 per cent in speed. Only nine dwarfs reach low pulls (2 to 5 per cent).

## Attack on this result
- PHANGS gas is spread by rule, not measured; star masses come out 0.09 dex above the catalogue (median), inside the allowed 0.10 dex.
- Dwarf star and gas parts are read from vector figures, exact to 0.06 km/s in the total curve.
- NGC 1569 is a starburst; it passes the frozen rules and contributes +0.4. DDO 101 alone gives -4.0, DDO 52 +1.8.
- Two dwarfs carry the gain over the action (DDO 52 +8.3, DDO 101 +7.7).

## What to get (ARGUED)
If errors grow with the square root of the number of galaxies, 3 errors need about 90 galaxies like these.
Best source: BIG-SPARC (Haubner et al., arXiv 2411.13329; about 4000 galaxies, curves and mass models). No public release was found on 2026-12-21.
Second: more nearby HI discs beyond two disc lengths at low pull. Missing is a table of star and gas profiles together with the curve; THINGS NGC 3031, 3621 and 4826 have curves here but no profile in Leroy et al. 2008. Tables for DiskMass, Ponomareva and Mancera Pina under the catalogue names tried gave nothing.

Files: r5_extract.py, r5_sample.py, r5_fit.py, r5_after.py; SAMPLE.tsv (every galaxy and why); data/FETCH_LOG.md. kappa = 1/2, 5.41 and L* stay FITTED; footings never pooled; no gate word moves.
