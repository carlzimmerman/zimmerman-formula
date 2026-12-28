# Referee report on `written_theory_2026.tex` (draft 3)

2026-12-22. Line numbers are those of the tex file as of 15:21. Skipped as asked: the edge-on disc test (lines 200 and the red place). Information only.
Count: 6 must fix, 15 should fix, 12 small.

**Overall.** The action does give the static equations as printed, except for the order of the filter in one of them. The proposition is right. The printed numbers match their sources, but several of the words around them do not. The worst case is the "2.0 to 3.3 times" of unequal fall: it belongs to a cold halo about six times lighter than the one this paper derives.

## A. What I checked, and how

| item | how | result |
|---|---|---|
| Law, `g_N = g^2/(a0+g)` from `W(y)` | sympy | right |
| `T`: stationary at the printed `p(K)`; `-p^2/6` at xi = 0 | sympy | right |
| Variation of (S), (H) at first order: Phi = Psi; Newton(all) + eta; the phi equation with +T_ee eta/4 | sympy, planar fields, full `h = exp(-2 Psi)`, then linearised | right, signs and factors included |
| Law term of the eta equation, filter left out | the same | right |
| The same with the filter | by hand, and a small matrix heat flow | order wrong when the length varies (M3) |
| Ordinary matter and light follow Phi, cold follows Phi - eta | by hand, from the two lapses | right at this order |
| Proposition 1 | by hand | right, wording to mend (S1) |
| "Wider form" | by hand | right, conditions to add (S2) |
| Two tensor waves, no other | read only (`ttg1_lattice_count.out`, `..._onshell.out`); by hand only that tensor waves move at c on a uniform background | sources say what the text says |
| Two answers | read only (`ttg1_two.out`, `REVIEW_A.md`) | exists for the listed models; wording too wide (S3, S4) |
| Boxes, CMB, shear, rows | outputs read, nothing run again | numbers agree; see below |

## B. Must fix

**M1. Lines 90 (and 36): the unequal fall is quoted for the wrong halo.**
*Wrong:* "In the outer Milky Way ... stars would fall 2.0 to 3.3 / 2.1 to 3.5 times as fast as the cold component."
*How I know:* the source (`NWT9_baryon_only_action/nwt9.py`, line 182) computes it for a Milky Way of 6e10 Msun with a "cold halo of 5.41 times that, scale 20 kpc", and for an earlier action. This paper says such a galaxy sits in a lump of about 30 times its ordinary mass (line 153). My estimate for 6e10 Msun in an NFW halo of 1.8e12 Msun (concentration 8.5, law at full strength): 1.5 to 1.6 (canonical) and 1.55 to 1.7 (alt) at 20 to 100 kpc. The number tracing cannot see this: the snippet is right, the setting is not.
*Replace:* "In the outer Milky Way, at 20 to 100 kpc, stars would fall about [recomputed for the counted halo; a rough estimate is 1.5 to 1.7] times as fast as the cold component. With a halo of only 5.41 times the ordinary mass it would be 2.0 to 3.3 (canonical) or 2.1 to 3.5 (alt)." Recompute before printing.

**M2. Line 123: the factor 1.175 is on the growth rate SQUARED.**
*Wrong:* "speeds up the growth of matter waves by a factor of up to 1.175".
*How I know:* `FROZEN_CRITERIA.md` H2c: "largest growth rate squared at most 1.05 times"; `ttg1_static.py` line 7 says the same. The rate itself rises by about 8 per cent. "Up to" also holds only for this lane's three draws (1.175, 1.11, 0.985); `REVIEW_A.md` section 4 reports up to 1.23 in its own draws.
*Replace:* "In layers packed with dense sheets the varying filter raises the growth rate squared of matter waves by a factor of 1.175 in the worst of our three draws (1.23 in the reviewer's); 1.05 was allowed."

**M3. Line 79, eq. (3): the filter stands on the wrong side of the divergence.**
*Wrong:* `\nabla\cdot\mathcal K[W\nabla\mathcal K\phi]`.
*How I know:* varying `2 W_Q(|D K phi|)` in phi, with K self-adjoint and `W_Q' = 2 W s`, gives `lap eta = K div[W grad K phi]`. The two agree only if K commutes with the derivative, so only for a constant length. Here the length varies. In a one-dimensional test (length squared varying by 90 per cent around its mean) they differ by 7 per cent; with constant length, by 1e-15. The "term from varying X" is a different term and does not repair this. The lattice check varies the action itself (`ttg1_lattice_static.out`: "- d/dphi of 2 W_Q with the filter and the key varied"), so by that description its result is not affected. `FROZEN_CRITERIA.md` Z1 has the same loose wording.
*Replace:* `\nabla^2\eta=\mathcal K\,\nabla\!\cdot\big[W(|\nabla\mathcal K\phi|/a_0)\nabla\mathcal K\phi\big]+(\text{term from varying }X)`.

**M4. Lines 124, 131, 196, 198: weak points listed on the result page (section 8) are left out.** Four of them matter to a reader.
- *CMB and gas.* The page says that smearing of the gas leaves +4.4 / +6.0, and that a cruder smearing gives +3.5 / +4.7. The last one MEETS the line of 4 on canonical. The draft gives only the "20 per cent smaller" case (+4.3), so every number shown is a miss. The two sets of random numbers alone give 5.5 and 10.4 (canonical), 7.0 and 13.5 (alt); this spread is not printed.
  *Add to line 196:* "The two sets of random numbers taken alone give +5.5 and +10.4 (canonical) and +7.0 and +13.5 (alt). Our boxes have no gas physics. If the ordinary matter is smeared over 1 Mpc, the reviewer finds +4.4 / +6.0, and with a cruder smearing +3.5 / +4.7, which meets the line on canonical. On canonical the miss from the web is therefore not secure."
- *Shear with free amplitude.* +98 / +105, and the alt fit stops at the lower end of its range, sigma8 = 0.40 (`ttg1_shear.out`). This is the main systematic check and it is not in the draft.
  *Add to line 198:* "If the amplitude is left free the excess is still +98 / +105, at an amplitude of 0.42 / 0.40 (the alt value is the lower end of the allowed range), which the microwave background excludes."
- *Clouds.* "Real clouds" (line 124) are clouds whose numbers were written from memory (first line of `ttg1_clumps.out`; result page section 8).
  *Replace:* "Clouds of roughly the observed kind (masses and densities from memory, not from a catalogue) change ..."
- *Boxes and fit differ.* The boxes use a matter share of 0.315, the refit wants 0.30. *Add to line 131:* "They use a matter share of 0.315; the refit of Section 5 prefers 0.30, and this was not repaired. It makes the miss a little smaller."

**M5. Line 135, caption of Table 3: not true of its first row.**
*Wrong:* "medians over boxes of 12.5, 25 and 50 Mpc ... bins of cold mass from 1e11 to 1e14".
*How I know:* `ttg1_box_score.out` has no 0.25 Mpc entry for the 50 Mpc boxes, and none for the bin 1e13 to 1e14. The caption also hides that only lumps found in both runs are used: 26 to 48 per cent of the lumps of the run without the law (for example 37 of 108, 206 of 430), and that some medians rest on 4 to 6 lumps.
*Replace:* "... (range of medians; boxes of 12.5, 25 and 50 Mpc, two sets of random numbers, bins of cold mass from 1e11 to 1e14 Msun; the first row uses only the 12.5 and 25 Mpc boxes and masses below 1e13 Msun). Only lumps whose centres agree within 0.4 Mpc in both runs are compared, a quarter to a half of all; the smallest bins hold 4 to 6 lumps."

**M6. Line 217: the review is described as more independent, and in closer agreement, than it was.**
*Wrong:* "wrote down their own numbers before opening ours" with no exception; "they agree with what the second reviewer's own code had given".
*How I know:* result page section 7: "Not blind in one point each." Reviewer B had been told that the recipe met the line and the web missed it; reviewer A got a message from the lane while its second part was open. On agreement: the reviewer has +10.3 / +14.0 where the paper has +12.35 / +16.77, and +11.1 / +14.4 where the paper has +7.52 / +9.70. That is the same verdict, not the same numbers.
*Replace:* "Each was not blind on one point: the second had been told beforehand which way two of our microwave background numbers fell, and the first received one message from us during its work. ... The corrected numbers were not reviewed a second time. The second reviewer's own code gives the same verdicts, with +10.3 / +14.0 where we have +12.4 / +16.8 and +11.1 / +14.4 where we have +7.5 / +9.7."

## C. Should fix

**S1. Lines 86 to 88: wording of Proposition 1 and its proof.**
(a) "P is constant" can be read as constant in space. What follows is that P does not depend on the matter: it could be a fixed function of position. (b) The proof uses commuting second derivatives. The law's energy has none where the pull is zero (`W''_Q` is infinite there), and densities cannot be negative, so at zero density only one-sided derivatives exist. Neither hurts, because a proof with first derivatives works on the convex set of non-negative densities. (c) The energy must be single-valued. This paper's own theory has two static answers for some matter, so there the statement holds on each branch.
*Replace the proof:* "Densities are non-negative, a convex set, and E is taken as single-valued (if the static equations have several answers, take one branch). Integrate the first assumption along the straight path from (0, rho_c) to (rho_b, rho_c): E = F[rho_b] + V[rho_c] - G Int Int rho_b(x) rho_c(x')/|x - x'|. Differentiating in rho_c gives the first claim. If the potentials are equal, P[rho_b] = U[rho_c] - Phi_N[rho_c]; the left side does not depend on rho_c, the right side not on rho_b, so P is a fixed function that no matter changes: there is no law."

**S2. Line 90: the "wider form", and "It holds for any number of helper fields".**
The wider form is correct. Two non-negative pairs with the same sum are joined by a straight line inside the allowed set, and E does not change along it. It needs the two potentials to be equal including their additive constant; if only the forces are equal, the potential may still depend on the total amount of each kind. "Any number of helper fields" needs the helper fields to be solved for, with no memory or inner state of the cold component left over. A theory in which the cold part has an inner state (a condensate, a polarisation) is outside the statement.
*Replace:* "It holds for any number of helper fields, local or not, as long as they are fixed by the two densities. ... if both kinds feel one potential, then replacing one kind by the other at the same place costs no energy, so the energy, and with it the potential, depends only on the sum of the two densities."
A Lean file for this form appeared beside the draft during this review (`lean/TTG1N.lean`; I did not compile it). If it stands, "it is not part of the Lean check" must be updated.

**S3. Lines 39, 96 and 101: "in every smooth field", "In massive, compact, clumpy young galaxies they have two".**
Smooth fields were tested as linear waves on the expanding universe, as a set of layered waves, and as one round galaxy without clumps; "every" does not follow. On the other side, two answers were found for some round models in narrow windows: this lane's program finds one step of 0.05 in redshift, the reviewer at most 0.45. "One well-behaved answer" today also sits badly beside the lines missed in lines 122 to 125.
*Replace line 39:* "Today, in every case we computed, its equations have one answer. In some round models of massive, compact, clumpy young galaxies (redshift 5 and above) they have two over a narrow range of redshift, and nothing in the theory says which one holds."
*Replace line 96:* "... the quadratic form that decides the stability of linear waves keeps one sign ..." (it is not "the energy").

**S4. Line 101: "such a galaxy must cross it, and there its field jumps" does not follow as written.**
It holds for a galaxy that already exists before the window and keeps its mass, size and clumps. One that forms later, or changes in the meantime, need not cross. "Galaxies with no clumps, or with a tenth of their mass in clumps, have one answer" was run here for one galaxy on one footing (2.7 kpc, canonical, n = 10, z 4.8 to 6.6) and for a few more by the reviewer.
*Replace:* "A galaxy that is in place before the window and does not change must cross it as the reach term falls, and there its field jumps. The models we tried with no clumps, or with a tenth of the mass in clumps, had one answer."

**S5. Line 31: "Then it fails, because the amounts it gives are ordinary full halos" is one cause of several.**
Shear and the microwave background fail through the law acting on the web (lines 196, 198, 211). Without any cold halo the law also misses lensing, X-COP, cluster shear and AGC 114905 (Table 4, line 176).
*Replace:* "Then it fails twice over. The amounts it gives are ordinary full halos, too much together with the extra pull; and the extra pull also acts on the thin web between galaxies, which bends light too much."

**S6. Line 37: the headline picks the flattering radius.**
0.5 Mpc is more than twice the usual outer radius of a halo of 1e12 Msun (about 0.2 Mpc). Inside 0.25 Mpc the kept share goes down to 0.61 / 0.59, and the lane's own line (within 20 per cent) is missed there. That missed line is not mentioned anywhere in the draft.
*Replace:* "... lumps keep 0.94 to 1.02 / 0.91 to 1.02 of the cold mass within 0.5 Mpc, and 0.61 to 0.97 / 0.59 to 0.94 within 0.25 Mpc, where the boxes barely resolve them. (Our line, within 20 per cent of the case without the law, is missed at the smaller radius.)"

**S7. Lines 38, 176: the lensing test also rejects the counted halo without the law, by far.**
The draft prints 506 against a line of 73.68 but does not say what it means. The test fails the law alone (127 / 95), the counted halo alone (506) and both (1024 / 1190). It cannot carry "together they are too much" by itself.
*Add after line 176, "read with care":* "The counted halo without the law misses it too, by more (506). So this row does not separate the theory from the standard picture; it says that adding the law makes a bad fit worse."

**S8. Lines 157 to 176, Table 4: the reader cannot judge the Milky Way column, or tell where the rows come from.**
No line is given for the Milky Way, the verdict rests on 50 kpc, but the table prints 20 kpc. On alt the law alone also fails that test (`ttg1_rows_alt_law.out`: FAILS, all three votes from the one paper); the draft does not say so. "Four thinner ones that span what the boxes allow" does not say what they are. The shear column prints the smaller of two readings (for the law alone 4.76 and 4.26 on canonical, 3.99 and 3.51 on alt).
*Do:* print the speed at 50 kpc with the measured value and error. Add to the caption: "Rows 2 to 5: mean of the best resolved box; lowest medians round the same lump; mean, and lowest bin, at the same ordinary mass. Shear: the smaller of two readings." Add to the text: "On alt the law alone is already too fast at 50 kpc, on the same single paper."

**S9. Lines 45, 56: symbols without a meaning, and a0 in time.**
`rho` in `a0 = kappa c sqrt(G rho)` is never defined, so a reader cannot reproduce either value. The numbers fit the density of dark energy for canonical and the critical density today for alt (ratio squared 1.46 = 1/0.685). `K_0` is not defined (the code has 3 x 67.4 km/s/Mpc). `sigma_b, p_b, sigma_c, p_c, H_i, q(t), X_c` appear without words. The critical density changes in time, but the programs hold a0 constant (`ttg1_lib.py`, `A0`); the text does not say so.
*Add:* "Here rho is the density of dark energy (canonical) or the critical density today (alt); a0 is held constant in time in both. K_0 = 3 H_0 with H_0 = 67.4 km/s/Mpc, a fixed number of the action."

**S10. Table 5 and lines 178 to 196: what is a prediction and what is a stress test.**
Row 2 (+12.35 / +16.77) is a bracket (web pull divided by three), not the theory's prediction; the boxes are. Alt in row 1 reads +4.34 by the refit and +3.95 in a fresh run of the same numbers; only the first is shown. The base fit holds no low-multipole polarisation, which is why the optical depth can fall to 0.028 (`REVIEW_B.md` section 3); a reader will take that for a mistake.
*Add:* "Row 2 is a stress test fixed beforehand; rows 3 and 4 are the theory's own web. Alt in row 1 gives +3.95 in a fresh run; the larger number counts. The large-angle polarisation is not in the first four rows, so the optical depth is free there; row 5 adds its measured value."

**S11. Lines 40, 198: "raw cosmic shear excludes this theory outright".**
"Raw" is undefined, and the forecast comes from boxes with no gas physics. The strength is real (half the extra pull still gives +282 / +321), but the reader needs the fit's freedom and the baseline.
*Replace:* "The measured shear correlations of KiDS-Legacy (357 points; chi2 416.5 with Newton's web) exclude it: +458 / +502, and +282 / +321 with half of the extra pull." In line 40: "and cosmic shear excludes this theory even with half of the extra pull."

**S12. Line 219: the card of 17 tests is not usable by an outsider.**
None of the 17 is named, and three of the eight passes rest on lengths chosen on those same rows or on the disc's mass (result page sections 4 and 8).
*Do:* drop the paragraph, or name the tests in one sentence and add: "Some passes are no evidence, because the filter's lengths were chosen on the same data."

**S13. Lines 37, 40, 45, 97, 122 to 125, 162 to 171: in-house words.**
"Footing" (lines 40, 45), "canonical / alt" as if these were known, "line" for a limit fixed beforehand (first used in line 97, explained in line 217), "errors" for standard deviations, "misfit (dex)" with no definition, "the web", "clumping amplitude" for sigma8, "mean densities" as a unit for a term in the lapse equation (line 125), "Lean" used in line 90 and explained in line 217.
*Add in Section 1:* "We give each number for two values of a0, called canonical and alt. A 'line' is a limit we wrote down before the calculation. 'Errors' are standard deviations." Use "value" for "footing" and "sigma8" for "clumping amplitude". In line 125 say that the term helps stability and that the size-free form of the same limit is met by a factor 1e13.

**S14. Lines 203 to 207: prior work a referee will ask for.**
Sure that these exist and bear on the claims; I give no numbers from memory. (a) Damour, Gibbons and Gundlach 1990 (dark and ordinary matter on different metrics): the standard early reference for unequal fall by coupling. (b) Berezhiani and Khoury 2015, superfluid dark matter, and Famaey, Khoury, Penco, Sharma (arXiv:1712.01316, already in the record's SYN6): the nearest rivals in which a cold component carries a law that ordinary matter feels. (c) Blanchet and Le Tiec 2008 and 2009, dipolar dark matter. (d) Felten 1984: a law of this kind without an action breaks momentum conservation, which is the idea behind Proposition 1. None of them contradicts the combined novelty claim of line 207 as far as I know.
*Replace in line 207:* "The proposition is elementary, is a form of action and reaction, and may well exist." *Uncertain, please check in the sources:* that Angus and others (2014) "expected that an action would need two metrics", and that Angus and others (2013) say cold matter in galaxies "spoils the fits".

**S15. Lines 211, 212: claims without a source.**
"A fit in this programme, not reviewed, wants it mostly missing from galaxies ..." and "rotation curves are missed by more" carry no reference, and neither is in `trace_numbers.py`. *Do:* name the committed page for each, or write "we expect" in line 212.

## D. Small

1. Line 23: "draft 3, unfinished" and line 29 "On this page" is a web phrase; use "Summary".
2. Line 45: reference [Z26] has "derivation" of the one-half in its title while the text says "fitted, not derived". Add: "(the title of [1] claims more than is claimed here)" or similar, true to the current position.
3. Line 82: "at most 0.16 per cent in the smallest one": give the box, 1/80 of the horizon.
4. Line 95: "in 6 uneven backgrounds" are lattices of 3x3 to 7x7 points in two dimensions; say so.
5. Line 96: the lane's program left radiation out up to z = 1100; the reviewer put it in and the sign stays.
6. Line 97: the growth numbers are for k = 0.2 per Mpc today and k = 3 per Mpc at z = 3; say so.
7. Line 118: "nobody has measured" should be "we know of no measurement of".
8. Line 124: the largest rise (4.0 / 3.1) is worth a word beside the largest fall.
9. Line 128: "Wide pairs of stars near the Sun pull the other way" needs two readings. Try: "A heavier disc helps with Saturn, a lighter one with wide pairs of stars."
10. Line 163: "line" is a row label on the header level; set it as a row of its own.
11. Line 176: the law alone (0.054) meets the rotation line, it does not "come close"; only the halo alone (0.069) comes close.
12. Line 217: "two inequalities behind Section 3" are proved from a closed form that Lean does not check (`TTG1.lean` header); one is a condition that fails at early times. Say "given their closed forms".

## E. Twenty-five claims against their sources

| # | line | claim | source | verdict |
|---|---|---|---|---|
| 1 | 35 | linear count: two tensor waves + matter | `ttg1_lattice_count.out`, `_onshell.out` | agrees |
| 2 | 37 | 0.94 to 1.02 / 0.91 to 1.02 in 0.5 Mpc | `ttg1_box_score.out` | agrees; selective (S6) |
| 3 | 39 | one answer in every smooth field | `ttg1_two.out`, `REVIEW_A.md` | source sentence says so, evidence is narrower (S3) |
| 4 | 45 | two values of a0; law | `FROZEN_CRITERIA.md`, own check | agrees; rho missing (S9) |
| 5 | 68 to 71 | Table 1 inputs | `FROZEN_CRITERIA.md` section 1 | agrees |
| 6 | 79 | static equations | own derivation | filter order wrong (M3) |
| 7 | 82 | 0.16 per cent, falling | `ttg1_lattice_static.out` | agrees |
| 8 | 90 | Lean covers Proposition 1 | `NWT9.lean`, two theorems read | agrees (all real densities; not compiled by me) |
| 9 | 90 | 2.0 to 3.3 / 2.1 to 3.5 | `nwt9.py` line 182 | **mismatch of setting (M1)** |
| 10 | 95 | dropping the clock adds one wave | `ttg1_lattice_onshell.out` | agrees |
| 11 | 97 | growth 0.87 / 0.96, gas 0.06 / 0.07 | `ttg1_cmb.out` | agrees |
| 12 | 101 | 0.77 or 1.01 a0, 2 per cent | `ttg1_two.out` | agrees |
| 13 | 110 to 113 | Table 2 | `ttg1_two.out` | agrees |
| 14 | 118 | two programs find them | `REVIEW_A.md`, `ttg1_two.out` | agrees |
| 15 | 120 | three of four lines fixed before | `DEPARTURES.md` D3, D11 | agrees |
| 16 | 123 | 1.175 | `ttg1_static.py`, criteria H2c | **mismatch: rate squared (M2)** |
| 17 | 124 | 7.3 / 5.9 downward | `ttg1_clumps.out` | agrees; "real" is not (M4) |
| 18 | 128 | wide pairs 1 of 5, 0 of 5; Saturn over for a lighter disc | `RESULT.md`, `REVIEW_B.md` | agrees |
| 19 | 135 | boxes and mass bins | `ttg1_box_score.out` | **mismatch for the first row (M5)** |
| 20 | 165 to 171 | Table 4 | `ttg1_rows_*.out`, all twelve read | agrees; shear is the smaller of two (S8) |
| 21 | 176 | every amount too fast at 50 kpc, the smallest on one paper | `ttg1_rows_*.out` | agrees; true of the second smallest profile (0.61, 0.94) on canonical too; alt law alone omitted (S8) |
| 22 | 187 to 191 | Table 5 | `ttg1_cmb.out`, `ttg1_fit.out` | agrees; fresh run and scatter omitted (S10, M4) |
| 23 | 198 | +458 / +502, half +282 / +321, 0.44 / 0.43 | `ttg1_shear.out` | agrees; free amplitude omitted (M4) |
| 24 | 217 | blind reviewers, agreement | `RESULT.md` section 7, `REVIEW_B.md` | **overstated (M6)** |
| 25 | 219 | card 8/6/3, 8/7/2; 7 without sign-off; 9 for the current theory | `ttg1_card.out`, `RESULT.md` | agrees |

**More than one theory tested?** No sentence says so. Line 41 is clear. Line 36, "for any action of this kind", is covered by Proposition 1 once the conditions of S1 and S2 are stated.

## F. Not checked

The mode count, the boxes, the Boltzmann code, the shear fit, the SPARC, KiDS and X-COP rows and the two-answer solver were not run again. No reference was looked up. No Lean file was compiled. The unequal fall in M1 is an estimate by a one-line halo model, not a replacement number.

## G. The new section (6, any other cold component, or a narrower law), read on 23 December against ACW1 and SLQ1

Read by an AI agent that wrote neither the paper nor the two lanes. Every number of the section was compared with the two result pages; none is wrong. Two changes asked for, both made in draft 7:

- **G1.** The kinder search was quoted with +82.2 / +113.6 only. That is both boxes together. With the first box alone the miss is +42.0 / +67.7, and the independent program finds +65 and +30. All are over 9, so the statement stands, but the smaller ones belong beside it, and "agreed with the numbers" was too kind.
- **G2.** With ordinary matter smeared over 1 Mpc the paper gave the noise-free misfit (+6.2 / +16.9, "at or near the line"). On the real data it is +2.2 / +5.8, below the line for both values. So this condition is a real way out, not a near miss.

Not checked: the programs of ACW1 and SLQ1 were not run again, and the other sections were not read again except the summary, which already states both conditions.
