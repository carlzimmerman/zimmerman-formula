# KMP3 frozen criteria: does the crowding slope show in discs nobody has read?

2026-12-23. Committed alone, before any speed of these discs is set beside crowding. Carl's request (2026-12-23): run the test on the unused galaxies. TEST lane. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt, never pooled. Cold dark energy is a field component, never a particle.

## 1. The question
KMP1 and KMP1B: at the same ordinary mass, discs with many big galaxies round them read a lower kappa: slope -0.133 +- 0.026 (dex of kappa per unit of y = log10(1 + n), n = 2MRS galaxies above M_K = -24 within 8 Mpc over their mean). It was found by looking, and its repeats used the same discs. KMP2 counted discs never used. **Do they show it?**

## 2. Known before (not blind)
All of KMP1, KMP1B and OPC1, among it: -0.031 +- 0.070 in 1,587 weak FASHI discs (KMP1B's fresh row); half of the old slope goes with line shape and disc size; lone old discs carry all of it; about half of it is a tail of discs that turn far too slow; DESI optical discs lean the same way. **Not looked at:** any speed of the discs below beside crowding, or their mean against the law by place.

## 3. Discs
KMP2's lists, cuts and order, unchanged (`kmp2.py`, `kmp2_check.py`): 20 to 120 Mpc, width error below 10 per cent, signal to noise 10 up, E(B-V) below 0.15, log ordinary mass 9 to 11.5, no like neighbour within 3 arcmin, atlas galaxy not used by KMP1B and not a calibrating galaxy.

| table | discs | width rule |
|---|---|---|
| **T1**, tilt 45 to 80: FASHI sources ALFALFA lists too (2,621), ALFALFA's others (66) | 2,687 | KMP1B's for each telescope |
| **T2**, tilt 80 to 90: FASHI (2,014), ALFALFA (62) | 2,076 | the same |
| **T3**, Cosmicflows-4: tilt 45 to 80 (442), 80 to 90 (187) | 629 | its own corrected width over 2 sin(tilt) |

ALFALFA's discs have a level of their own in T1 and T2, the edge-on ones in T3. HIPASS, WALLABY and HI-MaNGA (37 together) are left out: too few for a level. KMP2's 5,326 are these without ALFALFA's 66.

## 4. The number
Law, forecast, terms taken out, crowding number, fit and errors as in KMP1B's program (`b_lib.py`, unchanged), each table with its own terms, spreads and levels. The disc's own 2MRS entry is left out. **Q = the slopes of T1, T2, T3 joined by 1/error^2,** redrawn with the same cubes. Error: the larger of cubes and shuffles. Expected: about 0.032.

**Second program:** KMP1's own (`kmp1.Map`, `kmp1.link`), written apart from KMP1B's, on its own match of FASHI to the atlas (GSH1's table), with the used galaxies out. It has FASHI's discs only and is compared with the first program's FASHI discs. Both programs are older than this test; neither is tuned to it.

## 5. Words, per footing
| word | rule | if the old slope is true / if there is none |
|---|---|---|
| **IT HOLDS** | Q at least 3 errors below 0, and not SMALLER | 0.87 / 0.001 |
| **SMALLER** | at least 3 errors below 0 and at least 3 errors above -0.133 | |
| **GONE** | at least 3 errors above -0.133, and less than 3 below 0 | 0.001 / 0.87 |
| **CANNOT TELL** | anything else, or a control fails | 0.13 / 0.13 |

GONE kills -0.133 and nearly -0.10. **It cannot kill -0.063;** that would be said beside it.

**FRAGILE** beside IT HOLDS or SMALLER if in a voting row Q is less than 2 errors below 0 or shrinks by more than half; beside GONE if in a voting row Q is 2 errors or more below 0. Voting rows:
v1 edge-on discs out; v2 signal to noise 15 up; v3 discs whose SDSS tilt differs by more than 8 degrees out; v4 beyond 60 Mpc; v5 most crowded tenth out; v6 misses beyond 3 spreads dropped, not pulled in; v7 tilt 60 up; v8 declination and its square taken out too; v9 own 2MRS entry out to 1,000 km/s; v10 the second program.
The programs agree if they lie within 0.04 on the same FASHI tables. If not, the cause is found before the word stands.

**Controls, run and saved first, on shuffled or made-up misses only:** (K1) 200 shuffles: mean slope within 3 errors of 0, |z| of 3 or more in at most 3; (K2) slopes of -0.133 and +0.133 planted before the clean-up come back at 0.85 to 1.15; (K3) motions of 250 sqrt(1 + n) km/s, capped at 800, with the law exact: made-up slope below a third of 0.133. **With the run:** (K4) crowding read 25 Mpc nearer and farther than each disc: |z| below 3, and below half of Q if Q is 3 errors from 0.

## 6. Side questions, fixed now. None can rescue or change the word
- **S1. Line shape and disc size** (W20/W50; atlas size) taken out too; T3 has size only. Old: -0.063 +- 0.020.
- **S2. Place or company.** Lone: no big 2MRS galaxy heavier than the disc within 1 Mpc across and 1,000 km/s. Companion: one within 0.5 Mpc and 500 km/s. Slope of lone discs, and step of companions less lone discs with y in the same fit. The place: lone slope full, step 0. Company: lone slope 0, step below 0. The lone slope takes the words of section 5 against -0.135.
- **S3. All alike, or a slow tail?** Asked only if Q or the lone slope is 2 errors or more below 0. The slope with misses left as they are, pulled in at 3, dropped at 3 and at 2 spreads, each over what a planted shift of all discs gives back. TAIL if pulled in at 3 lies below dropped at 2 by 2 errors of their difference; ALIKE if the slope dropped at 2 is itself 3 errors below 0; else CANNOT TELL.
- **S4.** Each table alone; signal to noise above 30 against the rest (old: -0.21 against -0.04).
- **S5.** All radio discs, old and new: KMP1B's -0.133 +- 0.026, its fresh row and Q by 1/error^2.

## 7. What each ending means
- **IT HOLDS:** the lead was not chance in the old discs. It is still not dark energy seen to vary: same telescope and pictures for most, same crowds (96 per cent of T1's discs have a used one within 8 Mpc), and discs in crowds may differ in ways taken for speed. Then S1 to S3 say what kind of thing it is.
- **SMALLER:** the lead stays, with the new size.
- **GONE:** the lead is withdrawn at its old size; KMP1's and OPC1's radio parts go with it. OPC1's optical lean stands by itself.
- **CANNOT TELL:** the joined number of S5 is the record, and radio discs of public surveys are used up.
Nothing of this is to be said outside.

## 8. Odds, written first
IT HOLDS 0.35 (of that FRAGILE 0.6), SMALLER 0.03, GONE 0.17, CANNOT TELL 0.45.

Termination line: KMP3; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
