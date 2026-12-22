# OVL1, light in the cosmic web: frozen criteria

2026-12-22. Committed alone, before any script or number of this part. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (a0 9.3603e-11) / alt (1.1312e-10 m/s^2), never pooled. Cold dark energy is a field component, never a particle.

## 1. Why

T4 grades how matter clumps. It does not grade how light bends. In both equations light feels what ordinary matter feels, so wherever the law is open in the web, the web bends light more than Newton's pull of its matter. Neither the first criteria, nor SYN11A's, nor the audit of this lane names that. Cosmic shear surveys measure it.

**Credit.** On 2026-09-25 (STANDING.md, L363) an earlier switch passed every gate until cosmic shear, because the extra pull round each galaxy added lensing power. DE2 then asked the law to be off in the web by z 0.5. This part asks the same of "the stronger pull wins".

**Known before this freeze (not blind).** The lane's own table for the linear web, first equation, pull on ordinary matter and light over Newton's, canonical: k 0.05: 1.111, 1.049, 1.024, 1.009, 1.002 at z 0, 0.3, 0.5, 0.75, 1.1; k 0.2: 2.19, 1.58, 1.31, 1.12, 1.03; k 1: 4.17, 3.18, 2.64, 2.01, 1.38; k 3: 4.40, 3.41, 2.91, 2.30, 1.56.
Alt is a little higher. Second equation: 1 everywhere. So a failure of the first equation is expected. No shear, no real (non-linear) web and no light power has been computed.

**The general reason, by hand** (Lean to follow). For any local field energy with a least-energy state, two places with the same pull c from cold dark energy and ordinary pulls b < b': the total pull on ordinary matter and light is at least as large at b' as at b (along b' - b). Well mixed matter has b' = c / 5.41,
a galaxy's outskirts less. So if the law acts in the outskirts of a galaxy that keeps its full halo, light in the web at the same cold pull is bent at least as hard. No choice of the energy avoids it; only a range, a clock or a new source can.

## 2. The web

Own particle-mesh runs under Newton's gravity (the lane finds total matter within a few per cent of that; leaving the extra clumping out is kind to the equations): 128^3 particles, force mesh 256^3, boxes of 120 and 40 Mpc, the lane's cosmology and linear spectrum, z = 1.1, 0.75, 0.5, 0.3, 0.15, 0.
Ordinary matter is the share f = 1/6.41 of the mass everywhere. The static equation is solved on the 128^3 density mesh by the lane's solver, waves longer than the box entering as a uniform cold pull, as in `ovl1_growth.py`.

    R(k, z) = power of the pull on light / power of Newton's pull of all matter

Box 120 is used below k = 0.6 per Mpc and box 40 above; both are printed where they overlap. Above z 1.1 R falls to the lane's linear value at z 1.6 and 2.2, then 1. Above the last trusted k (3 per Mpc in box 40) R is held.

## 3. Raw cosmic shear

KiDS-Legacy xi+ and xi- as published (357 points inside the survey's own cuts), published covariance, n(z) and redshift priors, own code. Matter power: HMcode-2020 with the feedback strength free in the survey's range (log T 7.3 to 8.3), standard background, one alignment amplitude free. The light power is R times it.
- **d** = best chi^2 with the equation's R minus best chi^2 with R = 1, amplitude tied to the microwave background: sigma8 = 0.811 +- 0.02.
- Robust set: amplitude fully free (0.4 to 1.1); redshift priors doubled; no alignment; large scales only (xi+ from 10, xi- from 60 arcmin); half the extra, R -> 1 + (R - 1)/2; the whole covariance multiplied by the median squared ratio of the two predictions.
- **Word, the record's rule** (CFG592 `klass`): EXCLUDED if d >= 9 and every robust value >= 9; TENSION if d >= 4; CONSISTENT if d < 4 and no robust value reaches 9; else NOT DIAGNOSTIC.
- Beside it, Planck PR4 lensing bandpowers, conservative range: amplitude moved by |r - 1| <= 0.048 passes (CO1's line C4).

## 4. Runs

1. First equation (n 8, xi 1.29e4 / 1.17e4). 2. Second equation (n 2, xi 1000). 3. First equation without range term.
4. **The least any local theory must do.** B(M) = largest law(b)/M over demanded places whose cold pull is M (1 - f), and 1 where nothing is demanded; light in the web then feels B times Newton's pull (its gradient part). Demands, with the counted halos of the rows: L1, only 1e10 Msun, 100 to 300 kpc; L2, 3e9 to 1e11 Msun, from where the
   law first beats the halo to 300 kpc; L3, 3e9 to 1e11 Msun, from half of R200 to 1 Mpc. An estimate, checked against run 3 with all of the first equation's places demanded.
5. **Can the range term save it?** xi times 10, 100 and 1000, n 8: the shear word, and T5's own test (total pull round 1e11 Msun at z 0.2 within 10 per cent of the rule out to 0.5 Mpc). Sensitivity only. A value picked here is not a result.

## 5. Known answers and MUTATE

- K1: with R = 1 and the amplitude free, S8 within 0.03 of the mean of the survey's own xi+- chain, best chi^2 within 25 of its best (412.8). K2: power of the web within 15 per cent of HMcode (no feedback) for k 0.1 to 2 per Mpc at z 0.3. K3: a huge range term returns R = 1 within 1e-3; the solver fed the linear web returns 1.58 (k 0.2, z 0.3, canonical) within 5 per cent.
- K4, teeth: mock data made with the first equation's own best prediction must prefer it to R = 1 by at least 9.
- MUTATE: the extra pull on light switched off (R = 1): the first equation's word must change, exit 1. If a known answer fails the word is NOT EVALUABLE.

## 6. What follows

- First equation EXCLUDED on a footing: the result page says RULED OUT BY LIGHT IN THE WEB for that footing, beside the frozen words, which stay as they are. The sentence that a galaxy can hold both the law and its full halo is then withdrawn for it.
- L1, L2 or L3 EXCLUDED: for that demand, no local theory of this kind (no range term, no clock, no further source) can give a galaxy both. If all three are, the galaxy problem has no answer in this class.
- Any of them CONSISTENT: a narrow door is open and is named, not entered.

Expected, written now: first equation EXCLUDED on both footings 0.90; second CONSISTENT 0.97; L3 EXCLUDED 0.80, L2 0.80, L1 0.50; some xi in run 5 passing both 0.20; Planck lensing fails for the first equation 0.50.

## 7. Repair, written after the first run (2026-12-22). From here on this part is not blind

**The first run does not count.** Two known answers failed, K2 (power of the web 0.35 to 0.65 of HMcode at k 0.2 and from 0.8 up) and K4 (minus 55 / minus 85 instead of plus 9), so by section 5 its words are NOT EVALUABLE. For the record they were: first equation EXCLUDED (d +210 / +267), second CONSISTENT (0 / 0),
no range term EXCLUDED, L1 +134 / +215, L2 +195 / +313, L3 +208 / +339, all EXCLUDED; xi x 10 EXCLUDED, x 100 TENSION (+35 / +62; with the large box alone -0.5 / +0.3), x 1000 CONSISTENT / TENSION. Its files are kept in `light_run1/`.

**Causes.**
- Waves at the grid limit have no gradient on the mesh and were filed under the long wavelength of their other components. That diluted the power reading, and it put false long waves into the linear webs of `ovl1_growth.py` (T4) and K3. The audit's own web has the same line, so it could not see it.
- The 40 Mpc box is too small to hold clusters: with true waves only it has half of HMcode's power at k 0.4 to 1. Multiplying the full power by its ratio overstates the extra. The 120 Mpc box is within 15 per cent from k 0.24 to 1.7.
- The mock of K4 was made at the equation's best fit to the data, where sigma8 had been dragged to 0.57, twelve errors from the tied value. It measured the price of the tie, not the teeth of the data.

**Changes, fixed before anything is run again.**
- Grid-limit planes are set to zero in every source and left out of every shell. `ovl1_growth.py` is run again for both equations; the T4 words are read again from it.
- The 120 Mpc box is used at every k up to 2 per Mpc, R is held above. The 40 Mpc box gives no word. Two webs (seeds 11 and 12), force mesh 384^3; ln R is their mean, and each web alone is printed.
- Static solves on 128^3, except the second equation and the runs without range term (64^3).
- One more range, xi x 30, because x 10 and x 100 fell on different sides. For x 10 to x 1000, `ovl1_range.py` prints T5, T8, T9 and the isolated lenses beside the shear word. Sensitivity only, as before.
- K2: mean power of the two webs, true waves only, within 15 per cent of HMcode for k 0.2 to 2 at z 0.3 (below 0.2 the box has too few waves); and at z 1.1 each run follows its own starting web within 5 per cent below k 0.12. K3: as before, against the new table.
- K4: mock made with the first equation's R at the tied values (sigma8 0.811, log T 7.8, alignment 0.5, redshift shifts at the prior mean). Newton's web must be worse by at least 9, with the amplitude tied and with it free.
- Data, robust set, word rule, MUTATE and section 6 are unchanged. If a known answer fails again, NOT EVALUABLE stands. Words of the second run carry the note "after a repair, not blind".

## 8. A shorter reach: third version (2026-12-22, committed before any shear or Planck number of these runs)

**Why.** The one escape the general argument leaves open without new matter or a clock is a range. With n = 8 a shorter range breaks T8 and T9 from xi x 10 on (`ovl1_range.py`, seen), so x 30 to x 1000 are no way out whatever the shear says. A gentler power does not have that fault. Theory tests alone (seen) give, for the same field energy:

| | n | xi | T5 (0.90 at 0.5 Mpc) | T8 (0.90) | T9 (< 0.667) | T4, total k 0.2 today; gas k 3 z 3 |
|---|---|---|---|---|---|---|
| canonical | 4 | 1.3e6 | 0.901 | 0.987 | 0.145 | meets |
| canonical | 6 | 1.0e6 | 0.902 | 0.913 | 0.463 | meets |
| alt | 4 | 7e5 | 0.904 | 0.992 | 0.117 | meets |
| alt | 6 | 6e5 | 0.902 | 0.941 | 0.478 | meets |

Each xi is the largest on a grid of 1e5 that still meets T5: the shortest reach the first criteria allow, and so the kindest case for the web. n and xi are set by hand. No shear number was used. (Of the n 8 runs the first, uncounted light run is known: x 10 fails, x 100 passes with the large box alone.)

**Test.** Runs r4 and r6, same webs, same data, same robust set and word rule as sections 3 and 7. T3, T4, T5, T8, T9 are printed by `ovl1_reach.py` with their old lines.
- **Door OPEN** on a footing if for n 4 or n 6 all five theory tests are met, the shear word is CONSISTENT and Planck passes. **AJAR** if the best shear word is TENSION. Else **CLOSED**.
- If OPEN or AJAR, three things are printed with the range in, information only: the isolated lenses in the six set-ups of `ovl1_lens.py`, row G11a in its own set-up, and the push from neighbours in the disc test.
- What OPEN allows to be said: the law and a full halo can share a galaxy in a healthy field equation that passes raw cosmic shear, if the law's reach ends near half a megaparsec. Not "solved": rows G11a and groups R2500 stay failed (without the law the same halos fail them too), T6 and T7 stay carried, and two numbers are set by hand.

Expected, written now: OPEN canonical 0.40, alt 0.30; AJAR 0.35 / 0.35.

## 9. How short must the reach be? (2026-12-22, committed before any shear number of r4, r6, s4, t4)

A trial of the repaired tool on the runs finished so far (seen: K1 to K3 pass; L1 to L3 +151 or more; x 100 with n 8 TENSION, +13 / +23; the least any local theory must do with the law only out to 50 kpc 0, 75 kpc +2 / +8, 100 kpc +24 / +47, 150 kpc +109 / +168) makes it likely that r4 and r6 are not CONSISTENT.
T5 asks for the law half a megaparsec from a galaxy of 1e11 Msun. The pulls of that galaxy are locked out to 0.4 Mpc, so T5 protects the use of the bare rule in the lens rows, not the rotation curves. So two more runs with n 4, xi 4e6 (s4) and 1.2e7 (t4), both footings, T5 missed on purpose, T3, T4, T8, T9 as before.
- Asked: at which of r4, s4, t4 is the shear word CONSISTENT, and how far does the law then carry round 1e10 Msun (the radius where the total pull falls to 0.90 of the rule)? The lens rows are printed with the range in.
- The answer is a bound on the reach, information only. It is not a candidate theory and cannot make the door of section 8 OPEN.
- To make room, x 10 and x 1000 are solved on 64^3 instead of 128^3. They fail T8 and T9 in any case.

## 10. Where do the lenses want the law, and how far does shear let it reach? (2026-12-22, committed before any number of it)

One question for any theory in which a galaxy keeps its counted halo: the law acts on light out to a radius R_end and not beyond. Two sides, both information only. Seen before writing: the runs K50 to K200 (section 9), the short-reach lens fits (1 of 6 set-ups pass for r4 and r6).

**A. Lenses (`ovl1_where.py`).** Pull on light max(law(b), b + c) out to R_end = 50, 75, 100, 150, 200, 300, 500, 700, 1000, 1500, 3000 kpc; beyond it (i) back to b + c, (ii) the extra mass inside R_end stays (the extra pull falls as 1/r^2). Isolated lenses in the six set-ups of `ovl1_lens.py` (line 30.58), row G11a in its own set-up (line 73.68). Asked: the smallest R_end from which on all six set-ups pass (what the first equation does), and from which on at least three do.

**B. Shear for any theory at all, local or not (`ovl1_anytheory.py`).** Not the web's solves but a count of haloes: every central galaxy with 3e9 to 1e11 Msun of ordinary matter gets the extra mass r^2 (max(law(b), b + c) - b - c) / G out to R_end, reading (i), and nothing is added anywhere else: no extra between galaxies, none round satellites, none in groups. Tinker 2008 haloes (200 times critical), the lane's halo relation and concentrations, one-halo terms only (extra with its own halo, extra with itself). The extra power over HMcode's gives R; same data, same robust set, same word rule as section 3.
- Kind variation: only one galaxy in four has the law (a theory that knows whether a galaxy is isolated).
- Known answers: H1, halo model power within 35 per cent of HMcode without feedback for k 0.2 to 5 at z 0.3; H2, centrals above 1e10 Msun of ordinary matter within a factor 1.5 of the counted galaxies (Baldry et al. 2012); H3, R_end = 0 gives d = 0 exactly.

**Reading, fixed now.** CONFLICT if the smallest R_end that keeps the lens advantage (all six set-ups; kinder of (i), (ii)) is larger than the largest R_end that shear leaves CONSISTENT; OVERLAP otherwise. Printed for: local theories (K runs), any theory with the law round every such galaxy (B), any theory with the law round one in four (B). OVERLAP would name a window worth building for; it would not be a theory.
Expected: CONFLICT for local theories 0.95, for any theory 0.7, for one galaxy in four 0.4.

## 11. The one local way out: thin gas does not feed the law (fourth version; 2026-12-22, committed before any number of it)

**Why.** The general argument (`light_in_mix`) needs the web to hold at least as large a share of law-feeding ordinary matter as a galaxy's outskirts. It does if all ordinary matter counts: 0.156 against 0.04 to 0.08. But about nine tenths of the ordinary matter is thin gas between galaxies, and no galaxy row counts it.
If only ordinary matter settled in galaxies (stars and cold gas) feeds and feels the law, the web's share is f_s = 0.0035 / 0.315 = 0.011 (Fukugita and Peebles 2004: stars 0.0027, atomic and molecular gas 0.0008).
In well mixed matter of share f the law is closed wherever Newton's pull N is at least f a0 / (1 - f): for 0.156 that is 0.185 a0, never reached in today's web; for 0.011 it is 0.011 a0, near the web's typical pull. Outskirts of share p stay open up to p a0 / (1 - p). Between the two the same equation leaves the web to Newton and gives the outskirts the law. This window is to be proved in Lean.

**The version.** The first field energy, unchanged. The extra field is fed by settled matter alone; thin gas is counted with cold dark energy and feels y; light feels y + u as before. Range term n 2, xi 1000 (the second equation's; any xi above about 36 passes T3). By hand: the rule that thin gas does not count. No mechanism is offered, and thin gas and light then fall differently.
Credit: NWT9 met the same thin gas as its obstacle, in growth at forest scales.

**Tests.** `ovl1_settled.py`: T3, T4 (share f_s; the gas line is read for settled matter and for everything else), T5, T8, T9 with n 2, xi 1000, old lines. `ovl1_light.py`: run g1 (share 0.011), words as in section 3. Sensitivity: share doubled and times four (g2, g4). MUTATE: all ordinary matter counts (0.156); T4 must fail, exit 1.
Rows: galaxies and lenses already count settled matter only. Clusters and groups then read their haloes alone, because their hot gas no longer feeds the law. Word 2 is therefore read from numbers on record: FAILS (G11a, groups R2500).

**Door**, as in section 8: OPEN if T3, T4, T5, T8, T9 are met, the shear word is CONSISTENT and Planck passes; AJAR if TENSION; else CLOSED.
**What OPEN allows to be said:** a galaxy can hold both in a healthy field equation that passes growth, raw shear and Planck, with no number tuned for growth, if thin gas between galaxies does not feed the law. Not "solved": the rule about gas has no mechanism, rows G11a and groups R2500 stay failed, T6 and T7 are carried, discs stay strained.

**The outside pull, information.** The lens rows treat a galaxy as alone in the world. Where the web pulls on it with e, the law closes once law(b) falls below e. The isolated lenses are printed with reading (i) of section 10, the law ending where law(b) = e, for e = 0.004, 0.008 and 0.016 a0. (The web's typical pull is 0.008 a0 from long waves and 0.016 a0 on the meshes.)

Expected: OPEN 0.7 / 0.65. Lens advantage kept (all six set-ups) at e = 0.008: 0.15.

Termination line: OVL1 light; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## 12. The fourth version, hardest test: settled matter where the galaxies are (2026-12-22, committed before any number of it)

**Why.** Run g1 (section 11) spreads the settled matter evenly over the web. Real settled matter sits in galaxies, and there the law is meant to act. So g1 cannot see what the version is built for. And the outside pull of section 11 is only printed by a rule of thumb.
Known when this was written: section 11's theory tests are met on both footings; g1 gives R between 1.00 and 1.025; by the rule of thumb the lens advantage survives e = 0.008 a0 (6 of 6) and is lost at 0.016 a0 (1 of 6). No shear number of g1 and no number of this section is known.

**The test** (`ovl1_placed.py`). Own particle-mesh webs, 40 Mpc (128^3 particles of 1.2e9 Msun, field mesh 192^3) and 120 Mpc (field mesh 128^3), particles kept. Haloes: spheres of 200 times critical round density peaks. Their masses are put in rank order on Tinker et al.'s counts, their settled mass is the lane's counted relation (the one of the lens rows), placed at the centre. Groups get their satellites' stars too: 0.012 M200 (1 - exp(-M200 / 1e13 Msun)). Settled matter of haloes too small for the 120 Mpc web follows the mass there.
Then the first field energy is solved with that settled matter as the only source of the extra field; everything else in the web feels y; light feels y + u. Range term n 2, xi 1000. Waves longer than the box act as a uniform pull.
- **Shear and Planck:** both boxes, two webs, six redshifts, long waves at their rms. R(k) from the 120 Mpc box below k 0.3, from the 40 Mpc box above, held above k 6. Words as in section 3.
- **Lenses:** z 0.3, the 40 Mpc box, four webs, each with two strengths of the long waves, so that the eight strengths are the 1/16, 3/16, ... 15/16 points of their Maxwell distribution. Galaxies of 3e9 to 2e11 Msun of settled matter with no neighbour above half their settled mass within 1 Mpc (Li et al.'s rule). Mean radial extra pull round them, divided by the same galaxy's extra pull if it were alone, as a function of law(b): S. Then the six lens set-ups of section 10 and row G11a with the extra times S. Inside 0.35 Mpc, which the mesh does not resolve, S comes from the formula below.
  The same for all centrals, not only the isolated ones. The word uses whichever is kinder.
- **Formula** (cross-check and inner part): a galaxy with cold pull c_h in a uniform outside pull e feels, averaged over directions, max(law(b) - |e + c_h|, 0) of extra pull; e = Newton's pull averaged over a ball of 0.6 Mpc round the galaxy.

**Known answers.** P1 the kept particles give the cached 120 Mpc web (1e-3). P2 found haloes above 3e11 Msun, 40 Mpc, z 0.3, within a factor 1.5 of Tinker's number. P3 the settled share is 0.0111 within 30 per cent at z 0.3. P4 one galaxy with its halo alone in a small box: the rule within 5 per cent from 0.4 to 1 Mpc; with e = 0.01 a0 the formula within 10 per cent of the rule's extra pull. P5 evenly spread settled matter through this code gives g1's R within 0.002. P6 a coarser mesh (128^3) moves S and R(k below 5) by less than 5 per cent. A failed known answer makes the word NOT EVALUABLE.

**Words**, each footing alone. Shear: as in section 3. Lenses: **KEPT** if all six set-ups pass (at most 30.58), **PARTLY** if three to five, **LOST** if fewer.
**Door of the fourth version, final:** as in section 11, but shear must be CONSISTENT and Planck pass both for g1 and here.
**What may be said.** OPEN and KEPT: the text of section 11, and that the version keeps the lens advantage. OPEN and LOST: a galaxy can hold both without spoiling growth, shear or Planck, but the web's own pull ends the law before it reaches the radii where the lenses want it, so that beside a full halo the law buys nothing there. Not OPEN: the last local way out tried here is shut.
MUTATE: every galaxy alone (S = 1). The lens word must become KEPT, exit 1 if the real word is LOST or PARTLY.

Expected: shear CONSISTENT 0.85 / 0.8. Lenses KEPT 0.07, PARTLY 0.15, LOST 0.78.

## 13. Repair of section 12 (2026-12-22, committed before any number of the repaired solver)

**What was wrong.** Found while the first solves of section 12 were running (34 of 67 done).
- **Long waves.** Waves longer than the box pulled on all matter (e), but the pull of the settled matter in them, about 0.0127 x 1.3 of e, was left out of what feeds the extra field. That errs against the law. It shows: at z 0.3 the law is open in 70 per cent of the 120 Mpc box and in 9 per cent of the 40 Mpc box.
  Runs g1, g2, g4 of section 11 and all webs of the first and third version have the same gap. There it errs toward the theory, because more extra pull in the web only makes shear worse.
- **P4 fails as written.** For one galaxy of 1e11 Msun in an outside pull of 0.01 a0 the formula lies above the solver by 0.1 to 0.4 of the rule's extra pull between 0.5 and 1 Mpc. It is too kind to the law. By the letter of section 12 the lens word would be NOT EVALUABLE.
- **Mesh.** With cells as wide as the webs' the solver shows too little of the law inside 0.6 Mpc.

**Known from the flawed runs:** with 12 of 16 lens solves, no more than 1 of 6 set-ups passes on either footing, by solver or by formula. A rough estimate with the settled matter put into the formula gives 1 of 6 too. Of shear only R is known, for part of the solves: at most 1.08 (120 Mpc box, z 0, canonical). No chi^2.

**The repair.**
- The extra field gets a uniform part. Its source is the settled matter's pull in the long waves: settled share x 1.3 (the bias measured on the placed webs, 1.2 to 1.4) x e. The range term costs it what it costs one wave of wave number k_eff = 0.05 (40 Mpc box) or 0.028 per Mpc (120 Mpc box), chosen so that the share of the response that is left equals the average over the long waves.
- The formula takes two outside pulls, of all matter and of settled matter, each with its direction.
- The 40 Mpc solves use 128^3 cells instead of 192^3, because the law is open in more places and the solver needs more steps. P6 checks that.
- g1 is run again in the 120 Mpc box for z 0.5 and below.

**Known answers now.** P1, P2, P3, P5 as before (P5 with the uniform part off). **P4':** one galaxy with its halo: solver against the rule within 5 per cent from 0.4 to 1 Mpc without outside pull; with 0.005 and 0.01 a0 the formula is nowhere more than 0.05 of the rule's extra pull below the solver, so it is an upper estimate. **P6':** as P6, with the repaired solver.
**P8 (new):** the two boxes agree: S at 1 Mpc round centrals of 1.5e10 to 2e11 Msun, z 0.3, mean of two webs, within 0.05 of each other. The flawed runs miss that (0.01 against 0.09). A failed known answer makes the word NOT EVALUABLE.

**Words, doors and sentences:** those of section 12. The lens word is given by the kindest of four lines (solver or formula, isolated galaxies or all centrals). It carries "after a repair, not blind".
Beside the word: boxes of 10 Mpc with cells of 0.06 Mpc round 24 galaxies per footing, to see how kind the formula is.

Expected: lenses LOST 0.92, PARTLY 0.07, KEPT 0.01. Shear CONSISTENT 0.75 / 0.6, else TENSION.

Termination line: OVL1 light; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## 14. After the failed known answers: the lens word from fine boxes (2026-12-22, committed before its runs and before any lens number from them)

**What happened.** The repaired runs are graded. P6' and P8 FAIL, so by section 13 the lens word of the fourth version is **NOT EVALUABLE** on both footings. That stays the word of sections 12 and 13. This section asks the same question again with a better measurement; its word is printed beside, never instead.

**Known already, so nothing here is blind.** Every line of section 12's lens test gives 1 of 6 on both footings (solver and formula, isolated and all centrals). Two set-ups on alt miss the line by 0.6 and 1.0 with the formula. The 16 fine boxes give 0.21 / 0.28 of the law's extra pull at 0.3 Mpc (formula 0.37 / 0.43), 0.10 / 0.13 at 1 Mpc (0.13 / 0.16) and 0.10 / 0.12 at 2 Mpc (0.05 / 0.07).
Of the failures: 128^3 against 192^3 differ in what is left only inside 0.6 Mpc (up to 0.5 round single mass groups there; at most 0.02 beyond). The 120 Mpc box has cells three times as wide as the 40 Mpc box, so P8 mixed box and cell.

**The measurement.** Boxes of 10 Mpc with cells of 0.06 Mpc (section 13's `zoom`), for a second set of three isolated galaxies in each of the 16 solves, so 48 per footing with the first. q(r) = sum of the extra pull in the fine boxes over the sum of the formula's for the same galaxies, at the radii 0.2 to 2.8 Mpc.
The share left is the formula's for isolated galaxies, as a function of mass and radius, times q(r); held at its end values outside; never above 1.

**Lines.** Best: formula x q. Kindest: formula x max(q, 1). Both put through section 12's six set-ups and row G11a.
**Word** of a line as in section 12 (KEPT 6, PARTLY 3 to 5, LOST below 3). Both lines the same: that word. Otherwise "BETWEEN" the two. No other line enters.

**Known answers.** F1: the box, at the same cell. The 40 Mpc webs on 43^3 cells against the 120 Mpc webs on 128^3, z 0.3, rms long waves, two seeds: S at 1 Mpc round centrals of 1.5e10 to 2e11 Msun within 0.05, both footings.
F2: the cell. Two fine boxes per footing again on 192^3 (cells 0.04 Mpc): the summed extra pull from 0.25 to 2 Mpc within 10 per cent of the formula's extra pull alone in the world, at every radius. F3: q of the first 24 galaxies and of the second 24 give the same word on the best line.
F1 or F2 fails: NOT EVALUABLE again, and no further attempt in this lane. F3 fails: the word carries FRAGILE.

**Beside the word:** the lines with q plus and minus its jackknife error over the 16 solves; the lines with the web's pulls times 0.9.
Expected: canonical LOST 0.75, BETWEEN LOST AND PARTLY 0.15, PARTLY 0.03; alt BETWEEN 0.6, LOST 0.25, PARTLY 0.1.

## 15. The same question for shear, Planck and the door (2026-12-22, committed while the grade was still running)

By section 13 every word of the fourth version's grade is NOT EVALUABLE, shear and door included, and that stays the word of section 13. But P6' failed only in its part about single galaxies, and P8 is about single galaxies. Shear reads R(k), whose mesh part passed (0.009).
**Known at this moment:** the shear line "spread evenly" on canonical (d +0.0, Planck +0.0). Not the line "in galaxies", and nothing on alt. From a masked trial on a mixture of old and new solves the words CONSISTENT, passes, OPEN on canonical.
**Rule.** Section 12's words for shear, Planck and the door are read off the same grade, without any new fit, if four checks hold that bear on R: P1, P2, P3 and P5 as graded; the mesh part of P6' below 0.05; and new, **F4**: R of the 40 Mpc webs on 43^3 cells against the 120 Mpc webs on 128^3, z 0.3, rms long waves, mean of two seeds, k 0.3, 0.5 and 1 per Mpc, within 0.05, both footings.
If one fails: NOT EVALUABLE again, and no further attempt in this lane. The word is printed beside that of section 13 and carries "after two failed checks, not blind".
The door says nothing about the lenses; those have section 14.
Expected: OPEN 0.75 / 0.65, else AJAR.
