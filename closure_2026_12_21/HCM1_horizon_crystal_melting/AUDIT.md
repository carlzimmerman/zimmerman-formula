**CONFIRMED WITH CORRECTIONS. Theory word: VOID** (section 6 of the criteria: "VOID otherwise"; the audit finds broken steps, below). The algebra, the numbers and the Lean file are right. The physical statement does not hold together.

## First list, from the criteria alone

Written after reading FROZEN_CRITERIA.md only, before any script, Lean file, or result of the lane was opened.

F1. **P1 and K3 collide as soon as there is a pull (most serious).** P1 multiplies the elastic energy, so B + mu becomes (1 + x)(B + mu), x = g/a0. K3 must hold for the pulled sheet too: (1 + x)(B + mu) <= T s. The heat content does not rise to pay for it: from F = N k T ln(1 + x) the entropy changes by -N k ln(1 + x), downward. With K4 at zero pull this gives kappa <= 0.5373/sqrt(1 + x_max). At kappa = 1/2 all premises hold together only for g <= 0.155 a0. The law is used at x = 1 to 100 in discs and near 1e8 at the Earth's orbit. With P3 (sound already at c at zero pull) any pull at all breaks K3. So "at most 0.5373" follows formally, but from premises that cannot all hold where the law is used.
F2. **The sheet is not classical at this temperature.** Step 1 (the logarithm) and K4 both need hbar omega << k T. With T = H/2 pi, sound at c and size R = c/H, a mode of wavenumber l/R has hbar omega/kT = 2 pi l > 6. The shortest modes are near 1e60. Then the free energy is the zero-point one, proportional to sqrt(1 + x) - 1: not form B's function, and far larger. "hbar drops out" is a sign that this was not checked. Weakness 5 names it in five words but not that it breaks step 1. Only possible way out: a sheet held at the much hotter local temperature close to the horizon; the criteria do not say this.
F3. **"Any plane lattice" is not earned.** a_c >= (sqrt 3/2) b^2 is true for the area per CELL. The free energy counts SITES. A lattice with n sites per cell (honeycomb: n = 2, b the lattice constant) has kappa^2 n times larger. The ceiling needs "one site per cell" as a premise, else it is 0.5373 sqrt(n), with no upper end.
F4. **2N is a choice.** Motion energy doubles it (0.760, stated); movement out of the sheet makes 3N; any other inner motion adds more. "At most" holds only for exactly two stiffened motions per site.
F5. **N is held fixed in step 1 and free in K3.** Enthalpy = T s needs no conserved number, so sites must be free to appear and vanish. Then N shifts when the sheet is stiffened, and F is not N k T ln(1 + x) at fixed N. If N is conserved, the enthalpy is T s + mu_N n and K3's right side is unknown.
F6. **The first-order part is removed by hand.** It is N k T x, i.e. a0 g/(4 pi G) per volume, larger than what is kept for small x. Nothing in the premises removes it.
F7. **One sheet, many pulls.** P1 has one g for the sheet; the law needs a local g at every place. P2 must therefore also give each volume element its own sites with their own stiffness. That is a further assumption (locality), not Verlinde's volume rule, which is about entropy.
F8. **K2 on two footings.** T S = rho V is exact for empty de Sitter space. Canonical: it refers to the far future horizon, not today's. Alt: it uses the Hubble sphere of a universe that is not in equilibrium, and T = H/2 pi is then an approximation.
F9. **K4 on a closed surface.** A sphere forces 12 defects and scars, and the melting result is for an endless sheet. With b far below R this is a small correction for a classical sheet; the real trouble is F2.
F10. **K1 does the work of fixing a0.** It is form B's own property put in, so kappa's link to rho is put in by K1 + K2 and only the number of sites per entropy is limited by the sheet.
F11. **16 pi was picked because it fits** (stated in section 4). The arithmetic of the pi's is honest, but the cancelling of the two 4 pi carries no weight.

Right, by my own working: 2N coordinates give N k T ln(1 + x); the match to form B gives a0^2 = 4 pi G N k T/V; T S = c^5/(2 G H) = rho c^2 V; kappa^2 = 4 pi N k/S; longitudinal sound in two dimensions uses B + mu; Y <= B + mu with equality at B = mu; pair energy (Y b^2/4 pi) ln r converges only for Y b^2 > 16 pi k T, and it is the long-wave, fixed-temperature Y; the fixed-heat B is not smaller than the fixed-temperature one, so the inequality runs the right way; kappa^2 <= b^2/(4 a_c).

## Why VOID

The frozen rule asks for C, D3, D4 and D5 to pass and for no broken step. The four tests pass (check_lean.out now ends "exit 0"). Three steps are broken:

1. **P1 against K3 (F1).** The lane found this itself and says so. Both hold together at kappa = 1/2 only for x <= 0.155, and for no pull at all at the ceiling.
2. **Step 1 and K4 against K2 (F2).** They use classical heat at T = H/2 pi. With sound at c even the LONGEST wave has a quantum of about 9 k T, the shortest 1.05e61 k T. The free energy is then zero-point energy, going as sqrt(1 + x), which is not form B. For classical heat in every wave the sound must be so slow that kappa < 2e-31.
3. **"Any plane lattice" (F3).** False as stated: two sites per cell give 0.760.

"CONDITIONAL CEILING" would need premises that can hold together where the law is used. They cannot. The post-criteria version with grains cannot rescue the word: it is a different set of premises, and the frozen word is for the frozen one.

## Corrections, most serious first

1. **Theory word.** Replace @@WORD@@ by VOID, with the three reasons above in one line each. The heading and "In plain words" must not leave the reader with a standing ceiling: say "would keep" only for a sheet nobody pulls on.
2. **One site per cell is a hidden premise.** `full_chain` uses the same N for the sites (2N motions) and for the cells (N x cell area = horizon area). Honeycomb: 0.760; n sites per cell: 0.5373 sqrt(n). Change "any plane lattice" to "any plane lattice with one site per cell, two motions per site" in the RESULT table, and "for every lattice" in the Lean header; add the 0.760 case. The motion-energy case (also 0.760) is in the criteria but missing from RESULT; add it.
3. **The heat fault is understated.** RESULT 3.2 names only the fastest wave. DEPARTURES item 4 says the heat law "fails for all but the longest waves": wrong, it fails for all of them (longest: 2 pi sqrt 2 = 8.9 k T). Say that the law itself, not only the ceiling, is lost at that temperature.
4. **Section 4, "no more classical than the sheet's" is wrong.** The grain misses by a factor of order one, the sheet by 1e61. Also hbar/(m c) is not the test for heat in a uniform pull. The test k T > (hbar^2 m a0^2/2)^(1/3) needs m c^2 < 0.27 hbar H, while slow grains need m c^2 well above 0.16 hbar H. So there is no clean window, by a factor of order one. Write: "borderline: no mass makes the grains both slow and clearly classical". Add that 0.92 is for kappa = 1/2.
5. **Section 5, "takes at least" is true for flat layers only.** The formula assumes that the mass shifts little compared with the size of the system. At dark-energy density the shift needed at g = a0 is 310 Mpc (canonical) or 256 (alt), so it does not apply to a galaxy. Mass falling in from all sides and sticking is a counterexample: for 5e10 Msun at g = a0 it needs 4.0 Gyr (canonical) or 3.3 (alt), not 14.3 or 11.8; for 1e9 Msun 2.9 or 2.4. "Too slow" survives; the table and "14000 to 20000 times denser" are flat-layer figures and must be labelled so. In Lean, the comment "whatever the mechanism" on `too_slow` must go: `move` is a premise, not a result.
6. **Section 5, NWT1.** `too_slow` is not "a simple case of" NWT1. NWT1 is a frequency bound for a passive medium in linear response with its own factor; this is a from-rest estimate in time. Write "in the same spirit as".
7. **Section 9 is wrongly headed.** "Actions without dark matter" does not describe NWT8 or NWT9: both contain cold dark energy. NWT8's "about five times too fast" (4.76 / 5.40) is WITH it; without it baryons alone overshoot 1.7 to 2.3 / 2.1 to 2.7 times. Rename the section ("Other actions tried the same day"), avoid the words "dark matter", and give both NWT8 numbers. Criteria section 8 has the same slip; note it in DEPARTURES.
8. **Section 9, NWT9 and NWT21 need their limits.** NWT9: "this member only"; the forest line was added afterwards, and with a reach of 1 Mpc the listed line fails by itself (11 / 12 per cent against 2). NWT21: the word is for the one published pressure equation on spheres; the wider picture is NOT EVALUABLE. NWT8's favourable part, NWT13, NWT19 and NWT21 are UNREVIEWED; say so.
9. **"No pull touches K3" (section 4) is not earned, and not what Lean shows.** `grain_chain` takes `sound` as a premise that has no x in it. On the lane's own choice (whole inertia = T s, all heat counted) pressing the grains lowers the heat by N k ln(1 + x), N k/S = 0.020. At kappa = 1/2 K3 and K4 then clash above x = 840, and at the ceiling at any pull. The Sun's pull at the Earth is 6e7. Write "K3 is assumed for springs that no pull touches; the grains' own heat is left out".
10. **"Every galaxy pulls harder than that", "broken wherever the law is needed": too strong.** At kappa = 1/2 the outskirts, the lensing range and faint wide dwarfs lie below x = 0.155 (examples: 0.029 at 300 kpc from 5e10 Msun; 0.137 for 1e8 Msun at 3 kpc). Write "the bright parts of galaxies and the whole Solar System pull harder".
11. **"16 pi was checked three ways" is one input checked three times.** The stress field gives the energy that the pair argument uses, and the flow equations contain 2 - K/(8 pi), which already holds 16 pi. Say "one physical input, three calculations". Add that the flow reads 16.0 to 16.2 pi only at a distance of 1e-9 from the transition (up to 19.0 pi at 1e-3).
12. **The case "exactly 1/2" needs a sheet that is not six-fold.** Area b^2 per site excludes the triangular lattice, and 16 pi with one Young's modulus is the result for an isotropic (six-fold) sheet. I checked the square lattice with its three moduli: 1/2 is its ceiling, reached only if it is tuned to be isotropic. Oblique lattices are not shown. Add this to the table and to the P3, P4 row.
13. **Lean does not tie the springs to the moduli.** In `full_chain` the elastic energy U and the numbers B1, B2, mu are unrelated; only N links them. That one sheet has both is a premise. Say so in section 7 and in the header.
14. **The edge is fine-tuned.** Holding 1 % above it gives Newton with G 4.1 times larger (in hcm1_after.out, missing from RESULT). For the law to hold down to x = 0.01 the edge must be met to 5e-5. Add both to "Price". Add also that with no matter near a net pull a0 is still left on the grains, and nothing says why stars do not feel it.
15. **Alt footing.** T S = rho V with T = H/2 pi is textbook for empty de Sitter space, not for today's Hubble sphere. With the Hayward-Kodama temperature the factor is 0.764 and the alt ceiling 0.469. No data word changes on it. Add one sentence to K2. The criteria's "a0 lies between the two footings' values" at 0.5373 is true for canonical (1.006e-10); alt gives 1.216e-10, above both. Put it in DEPARTURES.
16. **Small wording.** Table: "melted or not up to the limit" should be "not melted" (a melted sheet has no ceiling). "Heat then gives exactly our galaxy law" needs "after its first-order part is taken off by hand". Section 8: "half of the average pull inside the horizon 0.543" uses the Newtonian pull H^2 r/2, while "half of the horizon's pull 1.447" uses c H; with one definition the first is 1.085. Name the definitions. "Heat quanta one Planck length from the horizon 0.450" is a Maxwell-Boltzmann count (sqrt 2/pi); quanta of light would give 0.577 per kind. "About half" is 9 of the 21 listed.

## The version with loose grains, judged separately

**The flat-layer mathematics is consistent.** The energy route and the balance route give the same law, and a0 = half the holding pull is exact for n = 1. **The picture is not complete or shown consistent as physics**: corrections 4, 9 and 14, plus the constant part removed by hand in round systems, plus the horizon being far from the galaxy, plus section 5.
It explains why this kind of medium gives form B's shape and why its scale is half of whatever holds it. It does not explain why that is c sqrt(G rho), why there is one grain per site, or why the medium sits at the edge. It replaces one fitted number by one unexplained pull. kappa = 1/2 stays FITTED.

## What Lean certifies

- **Certified, given the premises:** the free-energy law; a0^2 = 4 pi G N k T/V from K1; form B; T S = rho V; Y <= B + mu; the defect's stress, balance, gap and energy; the convergence line at 16 pi; the lattice bound (one site per cell); the ceiling and the cases 1/2, 0.5373, 0.5066; the drop under a pull and x <= 0.155; the grains' law, least holding pull and the half; the time formula, given `move`.
- **Not certified:** that melting happens where the pair integral diverges (K4), that K3's inertia is T s, any classical-heat claim, the quantum ratios, 2n/(1+n)^2 (RESULT says so), the flow equations, the data words, the Gyr table, "no pull touches K3".
- **Not empty:** the refutations of the wrong twins of `full_chain` and `grain_chain` build a case that meets all the premises, so these can be met. `deriv` is used only where the derivative exists, divisions have non-zero denominators, and the logarithms have positive arguments.
- `kappa_half`, `kappa_triangular`, `kappa_springs` sit exactly at 16 pi, where `pair_bound` says the pair is NOT bound. They are limits, and `full_chain`'s own premise excludes them. One sentence in section 2 would do.

## Checked and right (audit_hcm1.py, audit_hcm1.out)

- Ceiling 0.537285, cases 0.5000 and 0.5066, by a direct search. 16 pi from a Fourier integral of the pair energy and from energy against entropy.
- Free energy by quadrature, miss 3e-16; form B's slope at x = 0.1, 1, 10.
- Data distances, all twelve, equal to RESULT section 6; inputs equal to LCK3. Means 0.83 and 2.80 errors under 1/2. Doubled means 0.912 +- 0.106 and 0.754 +- 0.088. D1 and D2 words follow the frozen rules.
- a0 at the ceiling 1.0058e-10 (canonical), 1.2156e-10 (alt).
- Pull limits 0.155, 0.016, 0.388, 1.031; ceilings 0.380 and 0.162; Sun in the Galaxy x = 2.21 canonical (1.83 alt).
- Step 14.18 Planck lengths, ratio 1.05e61, distance 0.977 Planck lengths.
- Edge law, G factor 4.06, the 2n/(1+n)^2 rule, 0.921.
- Flat-layer times 19.3 / 14.3 / 6.1 and 16.0 / 11.8 / 5.1 Gyr; 20492 and 14031 times; 0.0018 Msun/pc^3.
- Hand trials 0.399, 0.450, 0.461, 0.482, 0.543, 1.447 (definitions: correction 16).
- check_lean.py on the finished logs: 35 theorems and 35 refutations with standard axioms, 35 of 35 twins fail, exit 0. I did not compile again.
- The frozen criteria are unchanged since their commit. Words quoted from NWT13 and NWT19 and the BOUND HOLDS of NWT1 match their files.
- PRL 93, 255703 exists and compares colloids with 16 pi (https://arxiv.org/abs/cond-mat/0407105).

## Not checked

- Blanchet's paper (https://arxiv.org/abs/astro-ph/0605637): title and subject fit, but the abstract does not show that its linear term is "chosen by hand".
- Whether hcm1.py was first run after the criteria commit: the file times (22:51, commit 22:50) fit, but they show only the last save.
- The flow equations' coefficients against the original paper; the web search described in section 8; the ceiling for oblique lattices.
