# SYN6 RESULT: no paper gives a complete theory; three give a calculation worth running now

2026-12-21. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED; footings canonical / alt never pooled. Criteria `../FROZEN_CRITERIA.md`,
queries and rules `CANDIDATES.md` (cd2387c6db, alone, first), `DEPARTURES.md`. Everything read through a tool is PROVISIONAL. UNREVIEWED. Numbers marked [calc] are from `syn6.py`.
"Not in the record" means: no .md file of the dated closure and rebuild folders names the arXiv number.

**CORRECTED by the lead (`lead_check/NOTE.md`): items 2 and 3 below were already in the record. Item 2 was graded and CLOSED as CFG643 (12 October): the baryons cannot supply the energy. Item 3 was graded on
23 September. Only item 1 is new. The word USE on items 2 and 3 is withdrawn.**

## The top three, in plain words

**1. A new test that a "law reads baryons only" theory will probably fail.** (arXiv:2610.24618, Desmond, October 2026; with 2509.01713, Fornax.)
If stars feel the extra pull and the cold part does not (NWT9, NWT26), the two fall differently toward a neighbour. The disc is then dragged off the centre of its own cold halo and bends into a bowl. The paper
looked for this in 3,968 edge-on discs. Allowed difference: 1.3 per cent of gravity for forces reaching 0.4 Mpc, 0.4 per cent for 2 Mpc (its cautious values).
- Equation: z(x) = -(dG/G) a |x|^3 / (G M_halo(<|x|)).
- [calc] For a galaxy whose neighbours' baryons pull at 1e-13 to 1e-14 m/s^2, the difference is 5 to 15 times gravity (alt 5 to 17), several hundred to several thousand times the line, wherever the law still reaches.
- [calc] For the Fornax dwarf at 147 kpc it is 0.7 to 1.9 (alt 0.8 to 2.1). In the paper's simulations 0.2 is mild and 0.6 strips the stars. There the force acts on the cold part, not on the stars.
- **Run now:** this row on NWT26's surviving corner, whose reach today is long. No new data needed for a first word.
- **Why the test might not bite:** both papers model the opposite case or a simple Yukawa force. The law is not linear, so the paper's map of forces cannot be rescaled exactly. Real
  neighbours sit at mixed distances. Screening by motion was not tested. It does not touch a theory in which everything falls alike, form B included.

**2. One component, counted once, with a switch that is a clock and not a chosen speed.** (arXiv:1712.01316 and 1912.07626, Famaey, Khoury, Penco, Sharma. Older, never cited here.)
Baryons exchange heat with the cold part. Where there has been time, the cold part settles into a halo that obeys **exactly our law**, g = (g_N/2)(1 + sqrt(1 + 4 a0/g_N)). Where there has not, it
stays an ordinary heavy halo. The authors say this is why clusters are off the law. They did not check groups.
- Equations: heating per cold mass = C a0 s rho_b/rho; settling time tau = (3/2C)(rho/rho_b) s/a0, s the random speed of the cold part, C a number of order 0.1.
- [calc] With the paper's own C = 1/16 and the measured cold share and speed: tau is under 13.8 Gyr for **147 of 147** SPARC galaxies, and over it for **20 of 20** groups at R2500 (alt 19 of 20) and **7 of 7** clusters.
  At a cold share of 5.41 the switch sits at a circular speed of 444 / 537 km/s.
- **Not a success yet.** C is only known to a factor of about four. The sorting works for C between 0.025 and 0.100 (alt 0.020 to 0.083); at C = 1/4, also in the paper, it is gone. Systems
  above the law have a larger cold share by definition, which helps the sorting. a0 is put in by hand: kappa is not touched.
- **The version with real collisions fails here** [calc]. (a) The energy must come from the baryons: a 200 km/s disc would lose its orbital energy in 0.5 to 0.8 Gyr (alt 0.4 to 0.6). (b) With the paper's
  cross-section a star is opaque by a factor 1e12, so stars would count by surface, not mass, and star-rich discs would leave the law. If stars were transparent instead, the Earth's orbit would shrink by
  2e-9 to 5e-9 per year. The paper says stars and gas count alike; it does not allow for the cold part running out of energy inside the star. What is left is a collective exchange (the authors suggest one on parsec scales), with no action written.
- **Run now:** solve the heat equation of 1912.07626 (eq. 29) in time, one dimension, from a cold share of 5.41, for SPARC discs, the 20 groups and X-COP, with C fixed by the law's own height. Question: does the law appear in
  the discs by today and not in the groups at R2500, with one C and one conductivity?
- **Why it might fail:** inside discs the cold share must fall far below 5.41, so the rest has to go outward, and the outer lensing (G11a) sees it. Stars in wide pairs would be
  Newtonian, which fails the wide-binary gate as worded. Out to turnaround the law's halo needs more cold than there is (NWT5, T16).

**3. Seventeen galaxies that can tell speed from surroundings.** (arXiv:2603.23591, Bilek, Renaud, Samurovic, March 2026.)
Early-type galaxies of similar star mass (1e10 to 1e11), tracked by globular clusters out to 22 to 140 kpc. The isolated ones and the members that are not central follow the galaxy relation. The central ones of groups and clusters do not, down to a host of 8e12 solar masses (NGC 5128), and they leave it closer in when the host is heavier.
- Equation: none; the finding is that the departure radius falls with host mass.
- **Run now:** put the 17 on the FLP1 and GAP1 axes: excess over the law at the last radius against (i) the galaxy's own law speed, (ii) the law speed of all baryons in the host, (iii) hot-gas temperature. If (i) does not
  order them and (ii) does, a switch must read the whole host. That is a requirement on any theory, and it covers the empty range 250 to 400 km/s.
- **Why it might fail:** no table of accelerations, only fit parameters (some with negative star mass, usable as curves only); 17 objects; the orbits of the clusters are assumed; host baryons must come from elsewhere.

## Table

| paper | in the record? | equation or finding | word | reason |
|---|---|---|---|---|
| 2610.24618 Desmond, warps | no | dG/G below 1.3e-2 (0.4 Mpc), 3.8e-3 (2 Mpc), 1.7e-3 (8 Mpc) | **USE** | item 1 |
| 2509.01713 Zamlung, Fornax | no | force on the cold only, share 0.6 strips the stars | **USE** | second line of item 1 |
| 0903.4458 Kesden; astro-ph/0608095 | no | tidal tails; 10 per cent excluded if streams are symmetric | WATCH | list only; older line for the same test |
| 1712.01316, 1912.07626 heat exchange | no | tau = (3/2C)(rho/rho_b) s/a0; settled state is our law | **USE** (heat equation only) / FAILS (contact version: discs, stars) | item 2 |
| 2603.23591 Bilek | no | centrals leave the relation, others of similar mass do not | **USE** | item 3 |
| 2608.04894 Uruena Palomo, a0 from outer baryons | no | a = sqrt((a0 + a_N)(a_s + a_N)), a_s = G Int rho/abs(r - r')^2 outside r | FAILS (Saturn, X-COP, groups) | no new constant, and it cuts the shortfall from +0.33 to +0.18 (groups, R2500) and +0.44 to +0.28 (X-COP, 0.45 R500), alt +0.29 to +0.14, +0.40 to +0.24 [calc]; not enough. Leaves 5e-11 m/s^2 at Saturn. No mechanism given |
| 2602.06082 Zhang, heavier stars in clusters | cited once, not used | star masses 3 to 5 times canonical; at least 88 per cent of what MOND needs | WATCH | groups at R2500 would drop from +0.33 / +0.29 to +0.16 to +0.06 / +0.13 to +0.03 [calc]. Clashes with stellar motions in ellipticals (2611.08612 has star mass already above the total in 2 of 7 galaxies with a milder change). NA2 fails compact baryons on X-COP shape, groups and the Bullet |
| 2611.08612 Slob, massive quiescent galaxies, z 0.7 | no | dark share within one light radius 0.54, or 0.02 with heavy stars everywhere | WATCH | bounds the row above |
| 2405.10019 Monjo, Banik, one formula for galaxies and clusters | no | extra pull = c/(gamma t), gamma set by (2GM/r)/(r/t)^2 | FAILS (one mechanism) | the formula is turned round by hand for clusters; no working early universe by its own account |
| 2305.13974 Gandolfi, cold part coupled to curvature | no | lap Phi = 4 pi G [rho + rho_b + L^2 lap rho], L about M^0.54 from galaxies to clusters | WATCH | ordinary halos stay, L is fitted per system; a scaling, not a switch |
| 2605.20217 Kamada, cold density set by the baryons' potential | no | rho = mu Phi_b^2/c^4, mu about M_b^(-3/2) | FAILS (law) | mu must be reset for each galaxy; no a0; clusters not done |
| 2607.26841 Liberati, superfluid against condensate | no | superfluid form is a limit of a relativistic AQUAL; kinetic terms do not match | WATCH | formal link only |
| 1409.0012 Khoury, two scalars | no | one field as dust that does not clump, one carries the law | FAILS (clusters) | by its author a higher a0 is needed in clusters |
| 2609.29114 Yang, two-level cold part | no | threshold at 1026 km/s, from a chosen splitting | FAILS (no particle; threshold fitted) | changes centres only, keeps halos |
| 2609.29495, 2511.13929, 2601.20070 Oikonomou | no | pressure law with radius-dependent index | FAILS (law) | the law is asked for, not derived; no clusters |
| 2612.03078 Sengupta | cited, not graded | anisotropic stress; a0 = alpha^2 c^4/(G M_b) | FAILS (law) | a0 differs from galaxy to galaxy |
| 2607.29314 Dantas | no | extra pull = constant per system | FAILS (law) | constant chosen per system; fails at lensing radii |
| 2609.36943 Villani, shrinking extra dimensions | no | growth without a cold part, a^1.87 | WATCH | no CMB, no galaxies in it |
| 2609.07503 Hu, viscous term | no | deep law from a drag term | FAILS (law) | a0 varies with mass, by its own abstract |
| 2607.19435 Shamari, entropy index | no | force law from a modified entropy, index chosen per class | FAILS (one mechanism) | abstract only |
| 2608.12404 Kanatchikov, spin-connection foam | no | a* = 8 pi G hbar kappa', a scale linked to a hadronic mass gap | WATCH | abstract only; order of magnitude, no number for kappa |
| 2609.20865 Hernandez, power-law curvature and matter terms | no | flat curves, lensing | WATCH | list only; clusters and planets unknown |
| 2611.21034 Albertini, spin-0 wave | no | the clock-type wave carries positive energy outward; strong coupling may leave a bare singularity | WATCH | bears on any khronon theory's health in collapse |
| 2612.18429 Neal, ultra-diffuse discs | no | oval discs cannot explain the slow ones | WATCH | keeps that row a real problem for every law |
| 2605.26965 Tian, 63 groups in sigma | cited, not used | groups lie near the MOND line in velocity spread | WATCH | seems to disagree with FLP1's X-ray groups; optical groups, a different mass range and radius. Its table is public |
| 2608.02175 Oliveira, scale-dependent growth | no | 2.2 sigma hint of slower growth | WATCH | no bound given |
| 2612.18036, 2611.08702, 2605.10022, 2604.10811, 2612.25635, 2610.21699, 2609.38796, 2604.22613, 2608.19245, 2610.09987, 2611.03770 | yes | | KNOWN | in LIP1, CLR1, INV1, TSC1, MGMI1, A0ZB1, MDZ1, LIT1 |

## What I did not find
- No paper that fixes kappa or 5.41. The 2026 papers on the origin of a0 give c H0, c^2/R or a matched number.
- No action, 2025 or 2026, with a law that reads baryons only beside a cold part that gravitates normally. The nearest (two metrics, dipolar) are in NWT17.
- No published switch at 300 to 400 km/s apart from tau in item 2, which its authors did not turn into a speed.
- Nothing usable from causal sets, elastic media, open or stochastic gravity beyond NWT18's sources.

## Queries that returned nothing usable
b3 (density threshold, no galactic halo; only dwarf-galaxy condensates); d2 (emergent, entropic, causal set, elastic, open system with galaxies: 39 hits, two relevant); f1 (growth with the law switched off on
linear scales: none; the MOND runs overproduce structure); g1 (khronon stability and strong coupling, April to December 2026: 10 hits, one relevant); unified dark, mimetic, k-essence with galaxies: 5 hits, none; conduction with rotation
curves and baryons: 23 hits, none new; fossil groups and massive discs, 2025 to 2026: 36 hits, no mass profile against the law; NGC 4594 hot halo (2609.18006): no masses given; groups and massive ellipticals, June to December 2026: 3 hits, one listed.
Web searches run: a1, b1, c1, c2, d1, d2, e1, f1, g1, heat exchange, curvature coupling, hybrid models, heavier stars in clusters, super spirals (Ogle 2019, already used through CFG40).
arXiv queries: MOND (Sep to Dec 2026; 2024 to 2025 titles; with clusters 2024 to 2026; with dark matter Jan to Aug 2026), radial acceleration relation 2026, rotation curves (Sep to Dec 2026), baryonic Tully-Fisher (35 of 70 read), couplings and fifth forces,
equivalence principle, long-range forces with tails and warps, a0 with Lambda 2026, phase transitions, condensates with clusters, field theories of the cold part Nov to Dec 2026, lensing masses Nov to Dec 2026.

## Checks
`syn6.py` exit 0: the paper's eq. 2.8 is the record's law; a thin far shell gives G M/R^2; FLP1's group shortfall +0.322 is returned. `SYN6_MUTATE=1` (law replaced by Newton) exits 1. No Lean: nothing exact is claimed beyond the textbook root.
Expected beforehand: no complete theory (right); at least one USE (right); a particle-free mechanism at 250 to 425 km/s without a fitted threshold 0.1 (not met: 444 / 537 at the paper's C, and C is loose); a published number of ours in trouble 0.15 (none; the warp test bears on the unpublished baryon-only readings).

Termination line: SYN6; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
