# SHO5: literature on the offset reading and on the high-acceleration tail (2026-12-21)

Information only. No Lean (criteria section 5). kappa = 1/2 stays FITTED.

## Answer in five lines

1. **The offset reading is not new.** Zhao 2007 (arXiv:0710.3616) and Halle, Zhao, Li 2008 (arXiv:0711.0958) set the zero of the free function in strong, Solar-System-like gravity and read its value at zero field as the dark energy. That is P1 + P2. Blanchet and Skordis 2025 (arXiv:2507.00912) write the same boundary condition for the khronon: J = 0 at high acceleration, J = Lambda at zero field.
2. **The coefficient is the same integral, and it is not fixed by any principle.** Zhao's eq. 10 is Lambda = Delta a0^2/c^4 with Delta = 2n^2/((n-1)(n-2)), which is 9 for his n = 3. The shape index n is chosen to fit data. Elsewhere the link is "of order one" or free.
3. **No published principle was found that ends the law at tens of a0.** The thermal and de Sitter arguments give 1/x tails (one gives 1/x^2, one an exponential), so none gives a hard end. Published hard ends are put in by hand, or sit near 10^3 a0 for the Sun with free parameters.
4. **Between 10 and 1000 a0 nothing found reaches the needed precision.** The best direct claim is an excess of 10 percent at 10 a0, falling as x^-1.02 (elliptical galaxies, arXiv:1707.08280). It favours the simple 1/x tail but rests on stellar mass-to-light gradients.
5. **Solar System data exclude the plain 1/x tail** near 10^5 a0 and above, and the Cassini quadrupole tests the function near 2 a0. Neither tests an end between 28 and 61 a0.

Conventions: x = g/a0, Delta = 2 Int x(1-mu) dx, Lambda = Delta a0^2/c^4, a0 = kappa c sqrt(G rho_Lambda), kappa = sqrt(8 pi/Delta). Entries marked [calc] are this lane's arithmetic, not the paper's statement. Where a paper gives a0 in terms of Lambda directly, kappa [calc] is only a change of units.

## Question 1. Who tied the dark energy to the free function?

"Offset" = Lambda is identified with the function's zero-field value, or with the difference between its two ends.

| paper | what is identified | coefficient | status |
|---|---|---|---|
| Bekenstein, Milgrom 1984 | nothing. F enters through its derivative; F and a0 are put in by hand | none | full text read; no cosmological constant. They hope cosmology may later fix F and a0 |
| Milgrom 1999, vacuum | not an offset. Inertia from the de Sitter Unruh temperature excess | a0 = 2 c^2 sqrt(Lambda/3); a second expression gives c^2 sqrt(Lambda/3). kappa = 5.79 and 2.89 [calc] | derived for linear motion from a heuristic premise; the author calls its meaning unclear. About 10 times too large |
| Zlosnik, Ferreira, Starkman 2007 | F can contain a constant -2 Lambda/M^2, with M of order a0 | order unity | natural size only; cosmology uses a different branch of F |
| **Zhao 2007, V-Lambda** | **offset**: Lagrangian integrated from infinite gradient, so it vanishes where gravity is Newtonian; the zero-field value is Lambda | Lambda_0 c^2/(8 pi G) = 2 n^2 P0/((n-1)(n-2)), P0 = a0^2/(8 pi G); about 9 P0 for n = 3. kappa = 1.67 [calc] | **coefficient fixed by the shape; shape chosen**. His Friedmann equation also rescales G by 2^n = 8, set from the matter fraction; the effective value is then 72 P0, kappa = 0.59 [calc] |
| **Halle, Zhao, Li 2008** | **offset**: zero point set at Solar System gravity; Lambda_0 is the pressure difference between very strong and very weak gravity | about ln(10^16) = 36 a0^2. kappa = 0.83 with their number [calc] | tail 1/x^2, so the integral diverges as a logarithm; the cutoff is the field at the Earth's orbit, not derived. Direct integration of the standard function to 10^8 a0 gives 18.6 [calc], half of theirs; the factor 2 was not traced |
| Zhao, Li 2010, dark fluid | potential scale Lambda_0 of a dynamical field | order unity | chosen polynomial potential |
| Blanchet, Le Tiec 2008, 2009 (dipolar) | minimum of the potential W is Lambda | Lambda = 3 alpha^2 (2 pi a0/c^2)^2; alpha expected of order one, within about a factor 10 | **explicitly undetermined** by the model |
| Milgrom 2009, BIMOND | a0^2 M(0) in cosmology, a0^2 M(infinity) in the GR limit; the difference is written as an integral of M' and called order unity if M' falls fast enough | order unity | natural size; he says plausibility, not a corollary. Closest statement of the convergence condition |
| Blanchet, Marsat 2011 | f(0) = Lambda_0 and f(infinity) = Lambda_inf, noted as possibly different, then set equal | example "Planckian" f: a0 = (4/3) c^2 sqrt(Lambda/3)/(2 pi). kappa = 0.61 [calc] | **an illustration**: the authors say it has no physical justification. Its two ends are equal, so Delta = 0 and it is not an offset derivation [calc] |
| Blanchet, Marsat 2012 | same two constants; tail constant k fixed "in order of magnitude" by the zero point of f | order unity | natural size |
| Skordis, Zlosnik 2021 (AeST) | Lambda sits in the time-like function K(Q), not in J(Y) | none | free parameter |
| Blanchet, Skordis 2024 | J(0) = Lambda; J(infinity) = Lambda_inf, a priori different | Lambda ~ a0^2/c^4 | free; only scaling stated |
| **Blanchet, Skordis 2025** | **offset**: J = 0 at high acceleration, J(0) = Lambda, called the measured cosmological constant | none given; the integral is not evaluated | postulated boundary condition |
| Milgrom 2020 (review) | a constant in F of order unity gives Lambda ~ 1/l_M^2 | 2 pi a0 ~ c^2 sqrt(Lambda/3), kappa = 0.46 [calc] | natural size plus an observed coincidence |
| Exirifard 2015 (Randers) | integration constant c1 of the Lagrangian is a cosmological constant | matched to the measured Lambda | fitted |
| Singh 2026 | not an offset. a0 = c^2/(xi l_dS). Uses F(y) = y - 2 sqrt(y) + 2 ln(1+sqrt(y)), the same algebra as the adopted J, and calls its constant irrelevant | xi of order one | matched, not derived |
| Berezhiani, Khoury 2015 (superfluid) | not an offset; a0 set by a meV coupling | a0 about c H0/6 | fit; coincidence noted. Uses a particle, so outside the working rules here |
| Verlinde 2016 | not an offset; entropy displacement by matter | a_M = c H0/6 in four dimensions. kappa = 0.48 for pure de Sitter, 0.58 with today's H0 and Omega_Lambda = 0.69 [calc] | derived within a heuristic scheme; spherical, isolated systems; deep-regime estimate, no tail |

What was not found: any paper that inverts the relation (from kappa to a cutoff X), or that proposes Delta = 32 pi. That only means it did not appear in these searches.

## Question 2. What fixes the high-acceleration tail?

| principle or source | tail of 1-mu | number for an end? |
|---|---|---|
| de Sitter Unruh excess (Milgrom 1999; minimum-temperature version, Klinkhamer, Kopp 2011 and Klinkhamer 2012) | 1/(2x) | no. Delta diverges |
| second Milgrom 1999 expression, x/sqrt(1+x^2) | 1/(2x^2) | no. Delta diverges as a logarithm |
| Fermi gas on a holographic screen (Pazy, Argaman 2012; Pazy 2013) | 1/x, coefficient found numerically by the authors | no |
| second-moment quantum argument in de Sitter (Luo 2026) | g_eff = sqrt((g_N + b)^2 - b^2), b = c^2 sqrt(Lambda/12); tail b/g, that is 1/(2x) with a0 = 2b [calc] | no |
| thermal soft bosons (Tuveri, Cadoni 2019) | exp(-sqrt(x)), the RAR form | no cutoff. Delta = 4 pi^4/15 (criteria file). Whether the step to the full RAR form is a derivation was not audited |
| Debye entropic force (Sheykhi, Sarab 2012) | Newtonian limit shown to leading order only | none stated |
| **well-posedness of a separate MOND scalar added to Newton** (Bruneton, Esposito-Farese 2007; Babichev, Deffayet, Esposito-Farese 2011) | the scalar force cannot fall inward, so at best a constant of order a0: **1/x is the fastest tail** [last step calc] | no. It forbids a hard end in that class. It is not a statement about a single-potential or khronon action |
| extended Vainshtein screening (Babichev et al. 2011) | the extra force dies below a radius set by a new length | radius, not a fixed acceleration; the constant is chosen to pass Solar System tests |
| superfluid coherence loss (Berezhiani, Khoury 2015) | law stops where the phonon flow exceeds the critical velocity | about 250 AU from the Sun for fiducial parameters, near 800 a0 [calc]. Depends on two free parameters and on the galactic position. **The only published physical end found in the 10 to 1000 a0 decade range** |
| Zhao 2007 cutoff | hard end at N a0, N about 10^5 | by hand, to keep the Hamiltonian bounded and the Solar System clean; Delta barely depends on it |
| Desmond, Hees, Famaey 2024 | sharp switch to Newton at a free scale | by hand, scanned against Cassini |
| Blanchet, Marsat 2012 | f -> constant + (a0/g)^alpha, tail x^-(2+alpha) | imposed so that GR plus Lambda is recovered; makes Delta finite, alpha free |

Solar System bounds on the tail:

| bound | result | reach |
|---|---|---|
| planetary perihelia (Sereno, Jetzer 2006) | for 1-mu = k0 x^-m with k0 about 1, m must be at least about 1.5; simple function excluded, standard allowed | planets. Milgrom 2009 questions the use of residuals as limits |
| outer boundary (Milgrom 2009) | m = 1 gives a constant extra pull of order a0, too large for the planets; m = 3/2 is the critical case | same |
| Cassini quadrupole (Hees et al. 2014) | Q2 = (3 +- 3) x 10^-27 s^-2 | probes the function near the Galactic field at the Sun, about 2 a0 |
| DE440 update (Park et al. 2026) | Q2 = (1.6 +- 1.8) x 10^-27 s^-2; the authors state that a faster approach to Newton above the Galactic field does not lower Q2 | same. **So Q2 cannot see an end at 28 to 61 a0**, and an end there does not cure the Q2 tension |
| combined with rotation curves (Hees et al. 2016; Desmond et al. 2024) | several function families excluded; 8.7 sigma tension for AQUAL/QUMOND under fiducial assumptions, 1.9 sigma without bulge galaxies | modified-gravity versions |

Consequence for the criteria file's functions [calc]: Delta is finite only if 1-mu falls faster than x^-2. Every "derived" tail above except the exponential one gives an infinite Delta.

## Question 3. Limits on departures from Newton, 10 to 1000 a0

For comparison, the simple function predicts an excess g/g_N - 1 of 9.2, 3.5, 1.8, 1.6, 1.0 and 0.1 percent at x_N = 10, 28, 54, 61, 100 and 1000 [calc].

| system | range | result | precision and caveat |
|---|---|---|---|
| nearly round ellipticals, 24 ATLAS3D + 4201 SDSS (Chae et al. 2019) | 10^-9.5 to 10^-8 m/s^2, about 3 to 83 a0 | excess = 10^p (x/10)^q, p = -1.00 +- 0.03 (+0.11 -0.06 sys), q = -1.02 +- 0.09 (+0.16 -0.00 sys) | **tightest direct result found**: 10 percent excess at 10 a0. Favours the simple function over the RAR form. The fit is a smooth power law and halo profile, so 3.5 percent at 28 a0 and 1.8 percent at 54 a0 are read off the fit [calc], not separate detections. With no mass-to-light gradient the RAR form can win |
| 19 round ellipticals, MaNGA + ATLAS3D (Chae et al. 2020) | mostly above a0 | a0 = 1.5 (+0.9 -0.6) x 10^-10 m/s^2 | simple function assumed, shape not tested |
| ATLAS3D centres (Tortora et al. 2014) | central regions | constant a0 with a fixed stellar mass function does not fit | the stellar mass function is degenerate with the law |
| ATLAS3D models (Cappellari et al. 2013) | inside one half-light radius | median dark fraction 13 percent | acceleration range not tabulated there; stellar mass systematics |
| X-ray ellipticals NGC 720, NGC 1521 (Milgrom 2012) | about 0.1 to just over 10 a0 | agrees with MOND, no discrepancy near the centre | minor tension in the inner few kpc of NGC 720 |
| strong lenses, 57 SLACS (Tian, Ko 2017) | surface density on average 7 times a0/(pi G) | discrepancy shrinks as acceleration grows; simple and RAR forms fit best | stellar masses from population synthesis |
| strong lenses, 9 systems (Ferreras et al. 2012) | outer images | five lenses with lensing mass over 50 percent above stellar | contradicts the previous row's reading |
| lens ESO 325-G004 (Collett et al. 2018) | kpc scale | slip gamma = 0.97 +- 0.09 | tests light against motion, not the force law |
| Milky Way nuclear star cluster (Feldmeier-Krause et al. 2025) | 5 to 30 pc, about 550 to 90 a0 [calc] | enclosed mass good to 3 percent statistically; extra core component under 0.5 percent inside 5 pc and under about 12 percent at 33 pc; cuspy one 6 to 25 percent at 33 pc | mass-to-light is free, so only the radial shape is tested. The simple function needs about 1 percent at 90 a0: short by roughly 10 times. Models in the literature differ by up to about 75 percent at 15 pc |
| wide binaries, separations under 2 kAU (Hernandez 2023; Chae 2023, 2024) | above about 10^-8 m/s^2, some 80 a0; 2 kAU is near 10 to 20 a0 [calc] | consistent with Newton | in Chae 2023 the hidden-companion fraction is tuned to give Newton there, so it is a calibration. Chae 2024 selects samples needing no companions, by the same condition. Neither quotes a percent-level bound |
| wide binaries, 2 to 30 kAU (Banik et al. 2024; Pittordis et al. 2025; Chae et al. 2026) | below about 10 a0 | the groups disagree | not informative above 10 a0 |
| rotation curves, 153 SPARC galaxies (McGaugh et al. 2016) | reaches tens of a0 (criteria file) | scatter 0.11 dex, about 29 percent | far too coarse for a 2 percent effect |
| Oort cloud comets (Vokrouhlicky et al. 2024) | 10^2 to 10^5 AU, crosses the whole range | Newton fits the binding energies, AQUAL does not | driven by the region near and below a0; no limit quoted for 10 to 1000 a0 |

No published limit was found that is stated as a function of acceleration from 100 to 1000 a0. To see an end at 28 to 61 a0, a test must resolve a step of about 1.6 to 3.5 percent [calc].

## What this means for the other lanes

- P1 + P2 should be credited to Zhao 2007 and Halle, Zhao, Li 2008, with the khronon form credited to Blanchet and Skordis 2025. The formula for Delta is not a new result.
- The word DERIVED gets no help from the literature: no source fixes the shape, X or Delta.
- The one claimed measurement in the window (Chae et al. 2019) leans toward a 1/x tail reaching some tens of a0. It neither shows nor excludes an end there.

## Not checked

- The MOND white paper (Lelli, Blanchet et al. 2026, arXiv:2612.15663, 346 pages): only the abstract page was opened; the PDF was too large to fetch. It is the most likely place for something this lane missed.
- Milgrom 1983 (tail analysis, cited through later papers) was not opened. FROM MEMORY, NOT CHECKED: it already discusses planetary limits on the tail.
- "Full text" below means the relevant sections were searched and read, not every line. No derivation in the cited papers was re-derived beyond the [calc] entries.
- Searches were in English, on a web search engine plus arXiv; there was no citation-tree search of Zhao 2007.

## Sources opened

A = abstract page only. T = abstract page and relevant sections of the text. DOIs as given on the abstract pages.

| id | authors, year | DOI | opened |
|---|---|---|---|
| ApJ 286, 7 | Bekenstein, Milgrom 1984 | 10.1086/162570 | full scan |
| astro-ph/9805346 | Milgrom 1999 | 10.1016/S0375-9601(99)00077-8 | T |
| astro-ph/0606197 | Sereno, Jetzer 2006 | 10.1111/j.1365-2966.2006.10670.x | T |
| astro-ph/0607411 | Zlosnik, Ferreira, Starkman 2007 | 10.1103/PhysRevD.75.044017 | T |
| 0705.4043 | Bruneton, Esposito-Farese 2007 | 10.1103/PhysRevD.76.124012 | T |
| 0710.3616 | Zhao 2007 | 10.1086/524731 | T |
| 0711.0958 | Halle, Zhao, Li 2008 | 10.1086/587744 | T |
| 0804.1588 | Zhao, Li 2010 | 10.1088/0004-637X/712/1/130 | T |
| 0804.3518 | Blanchet, Le Tiec 2008 | 10.1103/PhysRevD.78.024031 | T |
| 0901.3114 | Blanchet, Le Tiec 2009 | 10.1103/PhysRevD.80.023524 | T |
| 0906.4817 | Milgrom 2009 | 10.1111/j.1365-2966.2009.15302.x | T |
| 0912.0790 | Milgrom 2009, BIMOND | 10.1103/PhysRevD.80.123536 | T |
| 1104.2022 | Klinkhamer, Kopp 2011 | 10.1142/S021773231103711X | T |
| 1106.2538 | Babichev, Deffayet, Esposito-Farese 2011 | 10.1103/PhysRevD.84.061502 | T |
| 1106.4108 | Pazy, Argaman 2012 | 10.1103/PhysRevD.85.104021 | T |
| 1107.5264 | Blanchet, Marsat 2011 | 10.1103/PhysRevD.84.044056 | T |
| 1201.4160 | Klinkhamer 2012 | 10.1142/S0217732312500563 | T |
| 1205.0400 | Blanchet, Marsat 2012 | none listed | T |
| 1205.1308 | Milgrom 2012 | 10.1103/PhysRevLett.109.131101 | T |
| 1205.4880 | Ferreras et al. 2012 | 10.1103/PhysRevD.86.083507 | A |
| 1206.1030 | Sheykhi, Sarab 2012 | 10.1088/1475-7516/2012/10/012 | T |
| 1208.3522 | Cappellari et al. 2013 | 10.1093/mnras/stt562 | A |
| 1302.4411 | Pazy 2013 | 10.1103/PhysRevD.87.084063 | T |
| 1310.7606 | Tortora et al. 2014 | 10.1093/mnrasl/slt155 | A |
| 1402.6950 | Hees et al. 2014 | 10.1103/PhysRevD.89.102002 | A |
| 1507.01019 | Berezhiani, Khoury 2015 | 10.1103/PhysRevD.92.103510 | T |
| 1509.00301 | Exirifard 2015 | 10.1088/1475-7516/2015/11/026 | T |
| 1510.01369 | Hees et al. 2016 | 10.1093/mnras/stv2330 | T |
| 1609.05917 | McGaugh, Lelli, Schombert 2016 | 10.1103/PhysRevLett.117.201101 | T |
| 1611.02269 | Verlinde 2016 | 10.21468/SciPostPhys.2.3.016 | T |
| 1702.00183 | Tian, Ko 2017 | 10.1093/mnras/stx2056 | T |
| 1707.08280 | Chae et al. 2019 | 10.3847/1538-4357/ab18f8 | T |
| 1806.08300 | Collett et al. 2018 | 10.1126/science.aao2469 | A |
| 1904.08209 | Tuveri, Cadoni 2019 | none listed | T |
| 2001.09729 | Milgrom 2020 | none listed | T |
| 2007.00082 | Skordis, Zlosnik 2021 | 10.1103/PhysRevLett.127.161302 | T |
| 2010.10779 | Chae et al. 2020 | 10.3847/2041-8213/abc2d3 | T |
| 2304.07322 | Hernandez 2023 | 10.1093/mnras/stad2306 | T |
| 2305.04613 | Chae 2023 | 10.3847/1538-4357/ace101 | T |
| 2309.10404 | Chae 2024 | none listed | T |
| 2311.03436 | Banik et al. 2024 | 10.1093/mnras/stad3393 | T |
| 2401.04796 | Desmond, Hees, Famaey 2024 | 10.1093/mnras/stae955 | T |
| 2403.09555 | Vokrouhlicky, Nesvorny, Tremaine 2024 | none listed | T |
| 2404.06584 | Blanchet, Skordis 2024 | 10.1088/1475-7516/2024/11/040 | T |
| 2504.07569 | Pittordis, Sutherland, Shepherd 2025 | 10.33232/001c.142887 | A |
| 2506.06014 | Feldmeier-Krause et al. 2025 | 10.1051/0004-6361/202554630 | T |
| 2507.00912 | Blanchet, Skordis 2025 | none listed | T |
| 2601.04290 | Singh 2026 | none listed | T |
| 2601.21728 | Chae et al. 2026 | none listed | A |
| 2602.14515 | Luo 2026 | none listed | T |
| 2602.17884 | Park et al. 2026 | 10.1103/r7n8-kw38 | T |
| 2612.15663 | Lelli, Blanchet et al. 2026 | none listed | A |
