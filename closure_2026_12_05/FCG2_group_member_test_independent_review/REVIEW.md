# FCG2 REVIEW: an independent, hostile review of FCG1 (the SPARC group-member test of the PROPOSED frame convention)

2026-12-05. **POST HOC, information only: this lane changes no row word and no gate word, adopts nothing, and the frame
convention stays PROPOSED.** kappa = 1/2 and 5.41 FITTED. Footings never pooled (canonical a0 = 9.3603e-11, alt
1.1312e-10 m/s^2). Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field component, never a particle.

Criteria `FROZEN_CRITERIA.md` (da76d3228f, committed alone first). Script, known answers, twins and outputs `fcg2.py` ->
`fcg2.out` / `fcg2.json` (d473068308), written and run before I opened any FCG1 script or output. Departure D1
(fe29d5cc2c, alone, before use): `fcg2_tab.py` -> `fcg2_tab.out` (2975ba2aea), an information-only tabulation of
`fcg2.json`. Under review: `closure_2026_12_05/FCG1_frame_convention_sparc_group_members/` (criteria 0516837f30, runs
0e0a5617f6, RESULT f3e987a278).

## Known answers and twins

| check | result |
|---|---|
| KA-A: PD1's own `pd1.py` (exec'd from `closure_2026_11_09/PD1_phantom_is_dust/`) | G10a rms 0.05627 / 0.05583, lines 0.06605 / 0.06583, massive 0.03803 / 0.03265 against 0.04751 / 0.04260, PASS / PASS: **PASS** |
| KA-0: my per-galaxy grader against PD1's `sparc()` | max difference 0 on both footings: **PASS** |
| KA-R: R_3 | MW 99.49 / 99.45 kpc, host at 200 km/s 123.9 / 116.2 kpc: **PASS** |
| KA-H: two of HSG2's dwarf class statistics (own code) | canonical MW ultra-faint, test A: 14/31 move, +1.138; test B: 18/31, +1.709: **PASS** |
| TW-P: L-ACT primary-cell removal planted on the members | D -0.140 [-0.209, -0.069] / -0.161 [-0.236, -0.083]: **BITES** |
| TW-S: 200 label shuffles | mean D +0.0016 / +0.0013 (line 0.0046 / 0.0047); 9 / 7 of 200 intervals exclude 0: **PASS** |
| TW-W: 45 random non-members relabelled, each given a real member's host geometry | 14 move, none a real member, NGC5985 not moved; G10a rms 0.104 / 0.106 (real run 0.074 / 0.074); data-test D +0.013 / +0.013, no difference: **PASS**. Information: over 200 wrong lists the L-ACT primary cell FAILS G10a in **100 %**; a Vflat >= 250 galaxy moves in 54 % |

## Words per claim

| claim | word | why (both footings) |
|---|---|---|
| **A** exact grader reproduced | **STANDS** | KA-A from PD1's own folder, to the fifth decimal. |
| **B** members follow the law as matched non-members do; NO DIFFERENCE FOUND | **STANDS WITH LIMITS** | My own matching and bootstrap give D +0.0034 +- 0.0182 / +0.0039 +- 0.0186 (39 against 104), FCG1's numbers exactly. Every one of 16 variants contains 0 (table below), including Upsilon fixed at 0.40, 0.50 and 0.60 for everyone (+0.002 +- 0.033): the per-galaxy refit is not hiding a deficit. **Limit:** the minimum detectable uniform member offset is **0.10 dex** (80 % of draws); a -0.05 dex offset is detected in 29-31 % of draws. A point-level bootstrap would claim sd 0.005, 3.6 times too small. |
| **C** predictions of L-A, L-B, L-ACT sit 5-9 sd below the measurement | **STANDS WITH LIMITS** | At the primary cell reproduced exactly: -0.095 / -0.133, -0.140 / -0.161, -0.140 / -0.161 (5.4-8.9 sd). Over all 180 cells the prediction is separated at 2 sd in only 99 / 102 / 102 (canonical) and 118 / 120 / 120 (alt) cells, at 3 sd in 64-73. Not separated: most 50 km/s cells (4-12 of 36 separated), central-light host baryons (18-30 of 60), 4/pi deprojection (16-20 of 60). In 33-34 (canonical) and 22-24 (alt) of the 126 cells where the reading FAILS G10a, the data test cannot see it. |
| **D** G10a FRAGILE 126/180; every FAIL has NGC5985 moved; rms line alone 35 / 48 | **STANDS WITH LIMITS** | Counts reproduced exactly (126 / 126 / 126; L-PB 16 / 32; rms line alone 35 / 48; no failing cell without NGC5985 moved). NGC5985 HOLDS UP on the frozen test (inside under the 3-D lower bound for every host-baryon choice; \|Delta V_los\| 356 km/s = 1.8 sigma_V). **But "one galaxy carries every FAIL" overstates it:** with NGC5985 held unmoved, L-A still fails in 16 / 30 cells and L-B, L-ACT in 46 / 46 (all-points rms line): still FRAGILE. Only L-PB's FRAGILE rests on NGC5985 alone. And moving any 14 random SPARC galaxies fails G10a in 200 of 200 draws, so the FAIL is generic to moving ~15 galaxies, not specific to the group members. |
| **E** L-ACT is what the action gives; clause (4) holds a satellite's clock against the action | **STANDS WITH LIMITS** | The record establishes it for a moving point mass at linear order (KFR1 `RESULT.md:37-39`, "For a point mass"; KFR2 `REVIEW.md:14` STANDS), for dwarfs and UDGs with their own phantom present at the start (XF1 `RESULT.md:28`, gpar <= 0.009), and for a group-member proxy started with no phantom (XF1 B3, UNIFORM only, gpar 0.20-0.60, kernel extrapolated, `RESULT.md:83`, `:135-140`). It does not establish it for the movers: only **29 %** of their moved points lie at r >= 10 R_A (criterion (i) fails), and no run starts a body of their gpar (median 0.25, up to 1.85) with its own standing clock (criterion (ii) fails). KFR2's own text lists satellite galaxies as NOT GRADED (`REVIEW.md:189-196`); AC15 lists "galaxies moving through their own khronon" as not graded (`README.md:99`). |
| **F** six clauses, labels and rows | **STANDS WITH LIMITS** | Clause by clause below. Labels (2) and (5) stand; (1), (3), (4), (6) stand only for a narrower case than worded. Every row number I recomputed (G10a under (4), rows 35 and 37 under (4)) reproduces. |

### Claim B variants (D, bootstrap sd; every 95 % interval contains 0)

| variant | canonical | alt |
|---|---|---|
| primary: acceleration match, k 10, my exact grader | +0.0034 +- 0.0182 | +0.0039 +- 0.0186 |
| match log SBdisk / gas fraction / log distance / inclination | -0.001 / -0.006 / -0.015 / -0.007 (sd 0.017-0.023) | -0.000 / -0.005 / -0.013 / -0.005 |
| match Q exactly, then acceleration; joint standardised (x, SB, gas, Q) | +0.003; +0.004 | +0.003; +0.006 |
| k 5; k 20 | -0.007; +0.008 | -0.006; +0.008 |
| the law alone (no exact-field term, no truncation) | -0.002 +- 0.020 | +0.000 +- 0.021 |
| Upsilon fixed 0.40 / 0.50 / 0.60 for every galaxy, no refit | +0.004 / +0.002 / +0.000 (sd 0.033) | +0.004 / +0.002 / -0.000 (sd 0.033) |
| non-members in groups of one only (57) | -0.006 +- 0.020 | -0.005 +- 0.020 |
| Q <= 2 only (38 / 99) | -0.004 +- 0.018 | -0.004 +- 0.018 |
| regression on (member, x, SB, gas, Q), member coefficient | +0.008 +- 0.018 | +0.010 +- 0.019 |
| point-level bootstrap (for comparison only) | sd 0.005 | sd 0.005 |

The one difference from FCG1 that I located after my numbers were committed: its SB-matched D (+0.0004 / +0.0012)
drops galaxies with SBdisk = 0 (`fcg1.py:248`, NaN key), mine sets their log SB to -3; 0.001 dex, no word moves.

## Predicted D against measured D, all cells

Measured D +0.0034 +- 0.0182 (canonical), +0.0039 +- 0.0186 (alt). "sep" = |predicted - measured| > 2 sd. Full
per-cell table in `fcg2.json` (`cells`); per-axis table in `fcg2.out`.

| reading | footing | primary pred D (movers) | range over 180 | sep 2 sd / 3 sd | sep in D2 (60) / W2 (36) / Ma (60) / D3 (60) | G10a fails / of them not sep | Upsilon fixed 0.50: primary, sep 2 sd |
|---|---|---|---|---|---|---|---|
| L-A | canonical | -0.095 (12) | -0.141 to +0.003 | 99 / 64 | 40 / 4 / 18 / 16 | 126 / 33 | -0.137, 64 |
| L-B | canonical | -0.140 (16) | -0.180 to +0.003 | 102 / 72 | 41 / 8 / 18 / 16 | 126 / 34 | -0.199, 72 |
| L-ACT | canonical | -0.140 (16) | -0.180 to +0.003 | 102 / 72 | 41 / 8 / 18 / 16 | 126 / 34 | -0.199, 72 |
| L-PB | canonical | -0.018 (5) | -0.028 to +0.003 | 0 / 0 | 0 / 0 / 0 / 0 | 16 / 16 | -0.025, 0 |
| L-A | alt | -0.133 (13) | -0.164 to +0.004 | 118 / 64 | 51 / 8 / 30 / 16 | 126 / 22 | -0.167, 64 |
| L-B | alt | -0.161 (16) | -0.207 to +0.004 | 120 / 73 | 49 / 12 / 30 / 20 | 126 / 24 | -0.213, 73 |
| L-ACT | alt | -0.161 (16) | -0.207 to +0.004 | 120 / 73 | 49 / 12 / 30 / 20 | 126 / 24 | -0.213, 73 |
| L-PB | alt | -0.019 (5) | -0.035 to +0.004 | 16 / 0 | 8 / 0 / 0 / 0 | 32 / 16 | -0.028, 0 |
| L-PA, L-RGD | both | +0.003 / +0.004 (0) | to -0.011 / -0.013 (L-PA) | 0 | 0 | 0 | 0 |

- **Smallest |predicted D|, physically reasonable cells (speeds W1, W4, W5):** about 0 (one mover, NGC5985, whose moved
  points barely enter the low-acceleration window): not separated. Among reasonable cells that also FAIL G10a: -0.011 /
  -0.012 (HP2, D3, Ma, W5, T2; NGC4085, NGC4088, NGC5985 move): not separated (D1 tabulation).
- **3-D lower bound (D2):** it removes UGC06923 alone (host baryons b, c); inside counts 3 / 16 / 5 (Ma / Mb / Mc) by
  projection, 3 / 15 / 4 under D2. Catalogue distance errors (0.2-7 Mpc) dwarf every host R_3 (15-520 kpc), so no member
  can be placed inside in 3-D; no member has \|Delta V_los\| > 3 sigma_V.
- **50 km/s:** G10a never fails (0 / 36), and the data separate the prediction in 4-12 of 36 cells.
- **Movers only (information, approximate sd, not frozen):** at the primary cell the 16 L-ACT movers sit at +0.024 /
  +0.026 against a predicted -0.325 / -0.376 (sd about 0.03); with this error the movers-only prediction is separated in
  162 of the 164 cells that move a galaxy. This is the sharpest form of FCG1's direction, and its error is the weakest.

## Claim E: what the record says about a GALAXY moving inside a host

- **Point mass, linear order (KFR1 `RESULT.md:27-30`, `:37-39`).** At omega != 0 the unique decaying solution has no
  charge; for a point mass the clock streams past at w (1 +- R_A/2r cot). Valid at r >> R_A (`:15`), linear in the
  source mass, no background charge (`:132-136`: "a subsonic body would carry its hedgehog"). KFR2 checks it for a point
  mass (`REVIEW.md:14`). Nothing in either lane treats an extended self-gravitating disc with its own cold component.
- **XF1's nonlinear runs.** HEDGEHOG starts (the body's own phantom present at t = 0): Coma UDGs (gpar 4e-5 to 3e-4,
  g_N/g_ext 0.007-0.02, readout 1700-13000 R_A) and MW dSphs (gpar 8e-5 to 0.009, readout 57-6500 R_A): 99.86-100.01 %
  swept (`RESULT.md:28`). Group-member proxy B3 (3.8e10 Msun, Plummer 3 kpc, 300 / 520 km/s, gpar 0.20-0.60, readout
  2.8-8.3 R_A): UNIFORM start only, "HEDGEHOG NOT RUN" (`:83`, `:140`), force kernel "extrapolated" (g_N/g_ext 2.1-2.6,
  `:135-139`). XF1 itself flags that a galaxy's own charge could decelerate the inflowing frame, "marginal at MW mass"
  (`:162-165`).
- **The SPARC movers (primary cell, L-ACT, `fcg2.out`):** M_b 1.2e8-1.9e11 Msun at w 92-431 km/s; R_A 0.04-13 kpc against
  R_last 0.8-46 kpc; gpar 0.02-1.85 (median 0.25); g_N/g_ext at R_last 0.07-1.3 (median 0.23); 29 % of moved points at
  r >= 10 R_A (NGC5033: R_A 13.1 kpc, moved points at 1-3.4 R_A; NGC5985: R_A 8.9 kpc, R_last 34.7 kpc).
- **So:** "forced at linear order" is the point-mass statement; for a disc that arrives with its own standing clock,
  in the movers' regime, the record has no calculation. **What would make it:** XF1's Stage B with a HEDGEHOG start for
  SPARC-member bodies (exponential disc + gas, M_b 1e8-2e11 Msun, w 90-430 km/s, gpar 0.02-1.9), with the nonlinear
  kernel rather than the linear response about the host state, B3's runaway hedgehog hold fixed, read at 1-30 R_A.

## Claim F, clause by clause

| clause | FCG1 label | the cited words (path:line) | word | rows |
|---|---|---|---|---|
| (1) | forced, exact | KFR1 `RESULT.md:55-58` (E1, KA4, residual 0); KFR2 `REVIEW.md:16`: STANDS WITH LIMITS, needs a single-valued time function and a stationary axisymmetric host; turns at the frame-dragging rate | **STANDS WITH LIMITS** | G9 PASSES / PASSES (cited) |
| (2) | a rule (rule 6) | KFR1 `RESULT.md:18` "NOT DETERMINED BY THE ACTION"; KFR2 `REVIEW.md:17`, S5: at P9 "d1 is held by rule 6 against the action's own dynamics" | **STANDS** | none newly |
| (3) | forced at linear order; XF1 sweeps 99.9 % | KFR1 `:37` "For a point mass"; XF1 `:28` (UDGs, dSphs) | **STANDS WITH LIMITS**: for point-like bodies and XF1's bodies; not shown for discs in the movers' regime (claim E) | G1, G3, G6 PASSES, G2 FAILS (KFR2 `REVIEW.md:198-209`, cited, not re-derived) |
| (4) | a choice; holds a satellite's clock against the action | a rule: yes (nothing in the record obtains it from the action); "against the action": claim E | **STANDS WITH LIMITS** | **recomputed:** G10a 0/180 cells fail, PASSES / PASSES; row 37 MW classical 0/8 move, +0.281 / +0.241, B CONSISTENT; row 35 ultra-faint 1/31, +0.669 / +0.630, B FAILS HIGH; bright M31 0/25, +0.273 / +0.231, B FAILS HIGH (at MW R_3 99.5 and 123.9 / 116.2, w 50 and 300). Row 36 cited, not recomputed |
| (5) | follows from (3) and (4) | logic of the text | **STANDS** | as (4) |
| (6) | a choice between H1 and H2 | KFR1 `RESULT.md:20` (F1: a falling clock's frame is the local bulk flow); KFR2 `REVIEW.md:18` STANDS WITH LIMITS and N5 (`:135-137`): after shell crossing "nothing in F1 ties the two" | **STANDS WITH LIMITS**: inside Coma (shell-crossed) the bulk-flow frame is a choice, not F1's result | row 37 Coma: not recomputed (0/9 cited from FCG1) |

## What the owner should know before deciding on the frame convention

1. FCG1's numbers are right: from my own code I reproduced the grader, the member offset, every cell count and the dwarf rows.
2. The SPARC group members show no offset from matched non-members under every matching, both graders, and with Upsilon fixed for everyone, so the per-galaxy refit is not hiding a loss.
3. The sample is small: it detects a uniform member offset of about 0.10 dex, and would miss a 0.05 dex loss about two times in three.
4. The "5-9 sd" holds at the one primary cell; over all 180 cells the action-only reading is separated from the data at 2 sd in 57-67 % of cells, and in about a fifth to a quarter of the cells where it fails G10a the data test cannot see it.
5. Compared galaxy for galaxy, the members a reading moves sit about 0.35 dex above that reading's prediction at the primary cell, which is the strongest evidence, but its error is approximate.
6. G10a's FRAGILE word does not rest on NGC5985 alone: held fixed, the action-only reading still fails in 46 of 180 cells, and moving any 14 random SPARC galaxies fails G10a every time.
7. Which members are "inside" a host is set by the assumed host baryons (3, 16 or 5 of 45) and by projection; catalogue distances cannot place any member in 3-D.
8. The record shows the action removes the boost from a moving point mass at linear order and from dwarfs and UDGs, but it has never run a disc galaxy that arrives with its own standing clock, and 71 % of the moved points lie within 10 accretion radii.
9. So "keeping the members' boost needs a rule held against the action" is a plausible reading, not a computed one; the missing calculation is XF1's moving-body run with a hedgehog start for a SPARC-mass disc.
10. Nothing here changes a row or gate word; the convention stays PROPOSED, and adopting any clause is the owner's dated decision.

## Corrected text for what does not stand as worded

- **FCG1 `RESULT.md:62-64` (claim D).** Replace "One galaxy carries every FAIL." with: "Every failing cell has NGC5985
  moved and trips the massive-tail line. With NGC5985 held unmoved, L-A still fails in 16 (canonical) / 30 (alt) cells and
  L-B, L-ACT in 46 / 46, through the all-points rms line, so the FRAGILE word does not rest on NGC5985 alone; L-PB's does.
  Moving any 14 randomly chosen SPARC galaxies beyond R_A at the primary cell fails G10a in 200 of 200 draws (FCG2)."
- **FCG1 `RESULT.md:110` (claim C).** Replace with: "At the primary cell the predictions of L-A, L-B and L-ACT sit 5-9
  bootstrap sd below the measured D. Over all 180 cells they are separated at 2 sd in 99-102 (canonical) and 118-120 (alt);
  not in most 50 km/s, central-light host-baryon or 4/pi cells, and not in 22-34 of the 126 cells where the reading fails
  G10a. The test detects a uniform member offset of 0.10 dex at 80 %."
- **FCG1 `RESULT.md:149-150` and `:154-157` (claim E, clauses 3 and 4).** Replace "forced at linear order" by "forced at
  linear order for a point mass" and the clause-4 sentence by: "At linear order the action streams the clock past a moving
  point mass beyond R_A (KFR1 L2, L4); XF1 found the phantom swept for UDGs and dwarf spheroidals and none built from a
  uniform start for a group-member proxy. Whether a disc galaxy that enters its host with its own standing clock keeps it
  is not computed in the record (XF1's hedgehog starts reach gpar 0.009; the SPARC movers have 0.02-1.9, and 71 % of their
  moved points lie within 10 R_A). Clause (4) is a rule; whether it holds against the action or agrees with it for such
  galaxies is open." And in the plain reading: "Without that rule, and if the action strips a moving disc as it strips a
  point mass, ..."

## What I could not check

- The true 3-D distances and orbital speeds of the members; the hosts' baryons (three labelled brackets); KT2017's group
  definitions themselves (it splits Ursa Major into 12 groups, CFG393 `README.md`), which set who is a "member".
- The nonlinear moving-disc calculation of claim E (not in the record; not run here).
- Coma under clause (6), row 36 under L-PA, row 34 (LMC), G1 / G3 / G6 numbers (cited from KFR2), G10c / G10d.
- R_3 below RGK1's grid (log M_b < 7, extrapolated by my fit) for the smallest members and dwarfs.
- A frozen error for the movers-only comparison (the sd above is approximate, D1).
- Spot check of ten members (`fcg2.out`): all ten SOUND on position (0.2-25.8 arcsec), PGC1 and group row; KT names are
  aliases consistent by position (DDO170 = UGC08333, UGC07323 = NGC4242, UGC08286 = NGC5023, UGC06973 = IC0750, the last
  judged on position alone). One distance disagreement: NGC4389, KT 9.33 Mpc against SPARC's Ursa Major 18.0 (3.1
  sigma); it has no low-acceleration point and is never inside, so no number moves.

## Compute and files

One process, `caffeinate -i nice -n 17`, memory 94 % free. `fcg2.py` 57 s; `fcg2_tab.py` under 1 s. Files:
`FROZEN_CRITERIA.md`, `DEPARTURES.md`, `fcg2.py` -> `fcg2.out` / `fcg2.json`, `fcg2_tab.py` -> `fcg2_tab.out`,
`REVIEW.md`. FCG1's files were read only after d473068308, to locate the SB-match difference (`fcg1.py:226-262`).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
