# OPR5 result: no constant stiffness is left; for one switch in time the record cannot tell (canonical and alt)

2026-12-22. Criteria: `FROZEN_CRITERIA.md` (9832274ad8), committed alone before any intersection was computed. Every single limit was known by then. Departures: `DEPARTURES.md`. **A join of results on the record: no new data, fit or simulation. Information only; adopts nothing; moves no gate word.** kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. Cold dark energy, never a particle. mu_K is in physical units per Mpc.

> **Later the same day, `ADDENDUM_A1.md`.** WGH1 weighed the lone pairs, and the softest clocks are now ruled out on both footings. The hard limits leave 2.28 to 3.52 (canonical) and 2.58 to 3.35 (alt) today, not 0 to 3.52 and 0.63 to 3.35 as below. For a galaxy of 1e11 Msun, like those in the pairs, nothing is left at the 10 per cent ceiling. The words below stand by the frozen rules.

| | Canonical | Alt |
|---|---|---|
| **Word: one constant, or one history with a single switch in time** | **CANNOT TELL** | **CANNOT TELL [FRAGILE]** |
| One constant | EMPTY | EMPTY |
| One switch in time, today's value, ruled-out limits only | 0 to 3.52 LEFT | 0.63 to 3.35 LEFT |
| The same, strained limits added | EMPTY | EMPTY |
| **Word: one switch in place** (stiff where the clock falls, soft where it is held) | **NO CONSTANT, ONE SWITCH LEFT [BY RULE ONLY]** | the same |

## In plain words

**Canonical: CANNOT TELL.** No single stiffness works. The early universe needs a clock at least 8.9 million per Mpc stiff, and the action makes a galaxy's halo by itself only up to 3.5. A clock that was stiff early and went soft later is not ruled out: any value today from 0 to 3.5 passes the hard limits. But no value is comfortable. Lone galaxy pairs want at least about 4.1, lensing round lone galaxies wants at most about 2.0, and the halo itself at most 3.5. Each of these is a strain of 3 to 5 errors, not an exclusion.

**Alt: CANNOT TELL, and FRAGILE.** The same picture, with one difference: the pairs rule out the softest clocks, up to a point between 0.5 and 0.76, by a narrow margin. So today's value would have to lie between about 0.6 and 3.35. With the strained limits added nothing is left. If the pairs' two fragile cells are set aside, a small window opens (1.5 to 2.0) and the word would become ONE SWITCH LEFT.

**A switch in place** passes every voting limit on both footings, but trivially: it is what the adopted form B does by rule (stiffness 1e9 outside, halos put in by rules 4 and 6). No written action does it. The one term tried for it (CLF3) holds up rotation curves only with an outside stiffness of about 6 to 10, a million times below what the early universe needs. It would need a switch in time as well.

## The limits

Files are in this repository; "CLF4:72" means line 72 of that lane's RESULT.md. R = ruled out (5 errors or a broken budget), S = strained (3 or more), T = theory line, G = gate without an error count or with a line under 3 errors (no vote).

**Voting rows**

| Source | What it limits | Canonical | Alt | Strength | Marks |
|---|---|---|---|---|---|
| BBN: CP02 growth audit:52-54, KD1:45 | early, falling background | at least 8.890e6 | at least 8.889e6 | R, a budget (stiff energy at most 0.067 of radiation) | declared line, not a fresh likelihood; quadratic term, unchanged expansion history |
| Forest: FRS1 VERDICT_STAGE2:42 | redshift 2.2 and up, falling | above 45.4 | same | R (77.9 in chi-square) | inferred here (D2) |
| CMB lensing, action's growth law: CTS1 NUM_RESULT_A1:54 | redshift 3400 on, falling | above 17.02 | same | R (438 in chi-square) | linear response; one value tested |
| Planets: MK1:56 (Saturn); HCK1 RESULT:19 (Mars, 1.417e5) | today, the Sun's held clock | at most 6.2e3 | same | R, a budget | static reading; HCK1's completion P18H removes it |
| Halo ceiling: CLF2:40 | today, held | at most 3.52 (2.47 / 5.00 at 5 / 20 per cent) | at most 3.35 (2.35 / 4.77) | T | stands after CLF4's correction; one mass votes, 1e10 Msun |
| Lone pairs: MGP1:46-54, 107-112 | soft since redshift 0.5, between galaxies | R none; S below 4.1 (graded: 3.5 strained, 6.3 allowed) | R below 0.63 (0.5 ruled out, 0.76 strained); S below 4.3 | 4.95 (canonical), 5.2 (alt) at 0; 3.3 / 3.4 at 3.5 | corrected twice today; FRAGILE at 2 and 3.5; without the widest ring nothing is ruled out |
| Companions of lone galaxies: CLF4:72-76 | today, in and round a host's halo | S below 1.8 | S below 1.5 | 4.4 / 4.2 at 0 on the weakest sample (main 8.8 / 8.6) | corrected after MSS1; labels not repaired (MSS2 running); one program |
| the same, push outside the host's halo only: CLF4:80 and `corrected/clf4_fall.out` | today, falling | none | none | 1.9 at 0 | used in the place join only |
| Local Group, always soft: LGF1:32-37 | a constant | S below 0.74 | same | 4.98 at 0 | not firm: 4.2 / 4.3 with halos that can be held (LGF1:55) |
| Local Group, soft late: LGF1:32-37 | today, falling | none | none | 2.3 at 0 | |
| Lensing round lone galaxies, capped halo: MK1 `mk1_kids.out`:8-32 | redshift 0.1 to 0.5, held | S above 1.95 (1.44 allowed, 2.08 strained); R above 9.8 | S above 2.02 (1.0 allowed, 3 strained); R above 9.7 | 3.2 at 2.08; 4.1 at 3 | one host model; share and stiffness trade off (MK1:72-75) |

**Gates, no vote**

| Source | Canonical | Alt |
|---|---|---|
| Cold by redshift 3400: MK1:50 | at least 198 | same |
| Lensing, MK1's own line (2 errors): MK1:55 | at most 1.00 | at most 0.765 |
| Groups: MK1:53 | 0.912 to 1.514 | 0.759 to 1.380 |
| Rotation curves: MK1:54; KR2:30, 124 | at most 7.08; 6.31 | at most 5.62; 6.31 |
| KR2: groups, lensing, cluster hosts: KR2:32-35 | 1.53 to 4.76; at most 5.73; at most 0.84 | 1.33 to 4.65; 4.55; 0.76 |
| Lensing, halo without a cap: CTS1 TRACE:32, 47 (SV5) | at most 0.3149 | same |
| KiDS hosts: STF1:56, RPS1:25 | at most 0.063 | same |
| CLF3's term, outside stiffness: CLF3:26-30 | 6.3 passes, 10 just fails; by the strictest count nowhere | same |
| Clusters (X-COP): MK1:52, KR2:31 | no value passes, so it cannot choose one | same |

**Listed, never used.** WITHDRAWN: CLF1 "the clock falls" (CLF1:4), CLF2 "0 to 6.3 ruled out by discs" (CLF2:4). SUPERSEDED: MGP1's two earlier runs, CLF4's first numbers for companions. UNVALIDATED for this action: the CMB-lensing lines 2.51e4 and 631 (MK1:3-13, GL1:28) and the forest line 17.02 (CTS1 TRACE:92), all with a growth law that is not the action's.
**No limit on mu_K stated:** HFL1 to HFL5, LVM1, SYN16; SYN15 tests the static field only. MBF treats mu_K = 0 alone: there a star cluster falling in a host loses its law. That is a cost of the softest clock, not a measurement of mu_K, and nothing above 0 was run (MBF SYNTHESIS_2026-12-22:138).

## The joins (`opr5_join.py`, `opr5_join.out`)

| | Canonical, hard limits only | Strained added | Alt, hard only | Strained added |
|---|---|---|---|---|
| (a) One constant | EMPTY | EMPTY | EMPTY | EMPTY |
| (b) Early value | 8.89e6 and up | same | same | same |
| (b) Value today | **0 to 3.52** | **EMPTY** | **0.63 to 3.35** | **EMPTY** |
| (c) Falling | 8.89e6 and up | same | same | same |
| (c) Held | 0 to 3.52 | 0 to 1.95 | 0 to 3.35 | 0 to 2.02 |

**What decides, and what if it is dropped**
- **(a)** The early universe against the halo ceiling. No single row matters: without BBN the forest and lensing still shut it. Without all early rows a constant of 0 to 3.52 (canonical) or 0.63 to 3.35 (alt) passes the hard limits.
- **(b), hard limits:** the ceiling sets the top on both. On alt MGP1 sets the bottom; without it the window starts at 0. Without the ceiling the top is 9.8 / 9.7, from lensing.
- **(b), strained added:** MGP1 decides, from below. Without it 1.80 to 1.95 is left on canonical, too narrow to count, and 1.53 to 2.02 on alt. From above two limits close it, each enough alone: the ceiling and lensing. Dropping one of them changes nothing; dropping both leaves 4.1 / 4.3 and up.
- **MGP1's fragile cells dropped:** canonical 1.80 to 1.95, word unchanged; alt 1.53 to 2.02, word changes. This is why alt carries FRAGILE.

**With the gates (no vote).** They contradict one another.
- MK1's set leaves CTS1's window, 0.912 to 1.00 and 0.759 to 0.765, under the hard limits only: thinner than my smallest width, and strained by MGP1 (4.6 to 4.9) and CLF4 (about 3.7).
- KR2's set leaves nothing on either footing, because its groups and its cluster hosts exclude each other.
- The uncapped lensing gates leave 0 to 0.063 on canonical and nothing on alt.
**So if gates were counted as exclusions, the time word could become NOTHING LEFT.**

## Which limits share data

- **MGP1 and CLF4** use the same DESI group catalogue, the same mass repair and the same slow-fall formula. An error there moves both. They are not two votes.
- **CLF4's lensing side, MK1's and SV5's lensing** all come from KiDS shapes; the samples differ.
- **MGP1's halo weights** come from one simulation, not from measurement.
- **MK1's rows** share one halo model; MK1 and KR2 use the same rotation curves, groups and clusters.
- **The forest line is where exclusion ends, not where a pass begins** (added 2026-12-22). 45.4 at redshift 2.2 is FRS1's excluded comoving 14.2 per Mpc. FRS1 asks for about 15 to 30 comoving with the gas temperature free and 75 to 100 with it known, which is about 48 to 96 and 240 to 320 physical at redshift 2.2. A history that only just clears 45.4 has not passed the forest. No word here uses it as a pass.
- **BBN, CMB lensing and the forest** are independent data, but share the quadratic stiffness term.
- LGF1 is independent data with the same slow-fall formula.
No errors were combined.

## Weak points

- **The top of the window is a theory line**, a tolerance of 10 per cent at one galaxy mass. Neither word changes at 5 or 20 per cent.
- **For heavier galaxies the top is lower** (added in the lead's check, after the result). CLF2 votes with a galaxy of 1e10 Msun. At 1e11, nearer the galaxies in MGP1's pairs, the same 10 per cent ceiling is 1.98 / 1.89 (CLF2:41). One stiffness has to serve both, so the hard-limit window for today is better read as 0 to 1.98 canonical and 0.63 to 1.89 alt. The join was run again with those numbers: no word changes, and alt stays FRAGILE.
- Crossings such as 4.1 or 1.95 are straight lines between graded values, good to the bracket shown.
- **Lensing's 3-error point rests on one model** in which a larger share looks like a softer clock. With early types alone it would be lower and the strained window smaller still.
- **History** (first sentence corrected 2026-12-22; it said that nothing on record evolves a galaxy through the switch): SHL1 did, with one smooth stream starting from rest (`closure_2026_12_10/SHL1_shell_switch_relaxation/VERDICT.md`, addendum A1 words). With a slow fall of the stiffness from redshift 2 to 0.5, galaxies of 6e10 and 2e11 Msun follow the law's layout at 5 to 30 kpc and lag by 0.15 / 0.30 and 0.02 / 0.16 dex at 200 / 300 kpc (canonical); one of 1e9 Msun folds, and after a sudden step every mass folds. No word here changes. Crossing streams are not on record. Growth was tested at linear order only (CTS1 VERDICT:48-54). A clock that went soft after redshift 0.25 is NOT ON RECORD; at 0.25 the pairs are no kinder (MGP1:58).
- **Place:** how companions fall inside a soft halo with a stiff outside is NOT ON RECORD (D1).
- One author, one program, no blind reader (D7).

## What would decide it

1. **Weighing MGP1's pairs by lensing: WGH1, already running, not used here.** It replaces the assumed 25 per cent in halo weight. By its own criteria, halos 1.5 times heavier or more would keep a soft clock under the line; a weight as simulated would make the floor firm.
2. **To shut a switch in time, the floor must reach the ceiling:** MGP1's count at 3.5 per Mpc must rise from 3.3 / 3.4 to 5. If all errors shrank with the number of pairs, that is about 2.2 to 2.3 times as many; the halo weight does not shrink that way, so both are needed.
3. **By calculation:** the lensing row again with the halo's share measured on its own. That would show whether the limit near 2 is real.

## Checks

Planted pairs: a contradiction gives EMPTY, an agreement gives 1 to 10, a sliver gives EDGE, a known crossing comes back. Sabotage (early rows removed): the constant changes from EMPTY to a window on both footings, exit 1 (`opr5_join_SABOTAGE.out`).

Expected before: (a) empty 0.97 (came out); CANNOT TELL 0.75 (came out on both); place BY RULE ONLY 0.9 (came out).

**Form B is neither saved nor killed by this.** As adopted it does not use a soft clock in motion.

Termination line: OPR5; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
