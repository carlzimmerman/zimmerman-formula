# NWT7 FROZEN CRITERIA: capped cold dark energy beside a law that reads baryons only

Committed alone, before any script or number of this lane. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41
and L* FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2) are graded separately and never pooled. The lane rules
of `FROZEN_CRITERIA.md` section 4 apply in full.

## 1. The question

NWT4 (unreviewed) found that a cold component which cannot be denser than about 30 rho_crit0 passes G10a and G13a, and fails G11a
because the law reads its pull a second time. DCS1 graded the other reading (the law reads baryons only, the cold component pulls as
Newton says; its "L-bar", arm DB) with ordinary uncapped dust only. The combination, capped and read once, has not been computed on
this record as far as a keyword search shows. The agent must check this first, and stop and report if it was done.

Known before this freeze, from stored outputs, and disclosed: G11a KRR B2_ISO1 chi2, law alone 127.03 / 95.08, uncapped DB
130.68 / 149.11, form B 199.11 / 195.83, row line 73.68. G13a Z at f* 0.034, h0672: law alone +4.759 / +3.987, uncapped DB -8.286 /
-9.076. G10a: uncapped DB (halo P) 0.0644 / 0.0720, law alone 0.0541 / 0.0537, line 0.0660.

## 2. Step 1, the specification (cheap, graded)

Arms: `core<rho_w>` and `ball<rho_w>` exactly as in NWT4, mass amount 5.41 M_b, wall density rho_w in {3, 10, 30, 100, 300, 665, 2000}
rho_crit0 (NWT4's list, not to be changed), law on baryons only, cold mass added as Newton. No other number may be tuned. One finer scan
between two neighbouring grid values is allowed afterwards, reported as FITTED and kept out of the word.

Rows, each footing: G10a (rms <= 0.0660), G11a (KRR B2_ISO1: beats form B's own value; and the row's line 73.68), G13a (|Z| <= 2 in both
h cells at f* 0.034). Also reported, not in the word: raw D7, the other G13a keys, X-COP inside R500, the Bullet row, groups.

Word of step 1, per footing:
- SPEC FOUND: one arm at one rho_w passes G10a, G13a and G11a's line 73.68.
- PARTLY: one arm at one rho_w passes G10a and G13a and beats form B on G11a, but is above 73.68.
- NO SPEC: neither.

A SPEC FOUND or PARTLY is a statement about a mass profile, not a theory. It is FITTED (rho_w was scanned).

## 3. Step 2, what could make the cap (only if step 1 is SPEC FOUND or PARTLY)

Name, before computing, at most three physical causes of a cap, for example a fixed-density liquid, degeneracy or a phase-space limit,
a late velocity kick. Check each against the record first (WM1, HC1, CK1 to CK4, CE2, PJ1, HY1, X57, NWT4) and reuse stored results. Rows:
own transfer at k 10, z 3 (>= 0.95), G14 growth at z 2 (within 2 per cent), the forest, and whether the same cause gives the needed
rho_w in galaxies (log M_b 9.4 to 10.9) and in the G13a clusters at once.

The known obstacle, stated now: the cosmic mean density itself exceeds 30 rho_crit0 above z about 3.8, so a constant cap is not
dust-like early (NWT4). A cap that depends on the halo's own depth does not share that problem, but then differs between galaxies and
clusters.

Word of step 2: CARRIER FOUND / NO CARRIER (naming the row) / NOT EVALUABLE.

## 4. Step 3, the law's side (statement, no grade)

Write down which action lets the law read baryons only while the cold component gravitates normally (form C at coupling zero, or a clock
coupled to the baryon current as in R541A), and list the costs: the premise it adds, whether G2 or G8 is touched, and what NWT1's bound
says about it. If no such action exists on the record, say so.

## 5. Controls

Uncapped DB and law alone must return DCS1's stored numbers above; rho_w = 2000 with `core` must tend to uncapped DB; MUTATE (cold mass
times 0) must return law alone, change the word and exit 1. A Lean file proves what is exact (at least: for the reading used here,
capping lowers the pull inside the wall radius and leaves it unchanged outside it), with a twin that must fail.

## 6. Hand estimate and expected outcome, written before any number

From DCS1's five summary radii: the cap removes the excess at 100 kpc, keeps the gain at 300 kpc, and leaves the misfit at 1 Mpc
(+4.1 / +2.5 sigma), so G11a should land near 80 to 90 canonical and 70 to 80 alt. Expected: step 1 PARTLY 0.6, SPEC FOUND 0.2 (alt more
likely than canonical), NO SPEC 0.2 (the G11a and G13a windows may not overlap). Step 2 CARRIER FOUND 0.05. A complete theory: not expected.
