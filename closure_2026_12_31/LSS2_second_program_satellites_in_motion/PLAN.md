# LSS2 plan: what the program does that the rules and the two pages do not say

Kept up to date as it is decided. Nothing here is a result; no satellite has been run in the host for a grade (one test orbit while building, departure 3). Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.

## Where the build stands (31 December, evening)

| stage | what | state |
|---|---|---|
| a | bodies, host, round pull and push about the middle of all bits | done |
| b | held, at rest, let go, the eight meeting rules, set P's limit | done; checks C2 and C3 pass |
| d | pull and push that are not round, to l = 4 | done; check C1 passes |
| c | set J's shapes | done; check C4 passes |
| e | compiled inner loops (lss2_kernel.c), queue (lss2_queue.py) | done; the kernel equals the reference lines to 1e-13 |
| | grader (lss2_grade.py), driver for the lists after the step test (lss2_drive.py) | done |
| | step test of the frozen page | done: the test names 0.4 million years; the runs are made at 0.2 (below, "Step") |
| | known answer 1 (a lone body stays put) | graded: holds by addendum 1 for all nine; the page's own line is broken by lone Segue 1 in set J (`grade_lone.out`) |
| | known answer 2 (meetings off, a single point's orbit) | graded: holds for all three (`grade_orbit.out`) |
| | check C6 (half the step, twice the bits) | graded: holds in set P, does NOT hold in set J (Fornax, twice the bits; `grade_c6.out`, `ADDENDUM_2.md`, departure 11) |
| | SSF1's known answers, then the votes | running from the night of 31 December, set P's votes before set J's |

Files: `lss2.py` the program; `lss2_kernel.c` its sums over the bits, compiled; `lss2_checks.py` checks C1 to C5 with their output `lss2_checks.out`; `lss2_queue.py` runs a list of jobs side by side, each list from a copy of the program text taken when the list starts; `lss2_grade.py` sets the outputs against the lines; `lss2_drive.py` runs the lists after the step test in the page's order with nobody watching, grades each known answer into `_external_data/lss2/grade_*.out`, and stops where the page says to stop; `lss2_try.py` short lone-body trials used while building; `lss2_step.out` the step test; `ADDENDUM_1.md` how known answer 1 is read (departure 10); `ADDENDUM_2.md` check C6 read set by set, and set J not a result (departure 11); `EIGHT.txt` the eight named satellites of the rows; `grade_lone.out`, `grade_orbit.out`, `grade_c6.out` the graded known answers.

## Departures from the frozen page, 1 to 10 made before any run in the host for a grade, 11 after check C6 was graded and before SSF1's known answers and the votes

1. **Fixed spheres for rings.** The page describes harmonics "on rings of equal bit count". Built that way, the force was not the slope of any energy: a lone Draco heated (99.6 to 95.9 per cent of its bits at rest in 100 million years, meetings off), and with wider rings blew up. The lumps are now laid on spheres at fixed distances from the middle and the force is the exact slope of the energy on them (below). Known answer 1 could not hold without this.
2. **Cold bits are laid with evenly spread directions,** not drawn at random (below, with the measured reason).
3. **One test orbit was run before the step test,** while the program was being built: Draco in the host, meetings off, 0.2 million years a step, 1.3 billion years. It is not known answer 2, which is run again at the step the test finds. It showed: near point 53.00 kpc for the body and for a single point (asked 53); largest distance between them 0.006 kpc; half-light radius 0.231 to 0.239, spread 4.85 to 5.28.
4. **Set J's stiffness W is not taken by the letter of RULES section 6.** The rule: shape energy = volume x W x S^2 with W = a0^2/(4 pi G) U(D1), D1 the round field at the bit, and the slopes of W left out of the force. Run so, lone bodies do not hold in this program (trials below). Why: a small satellite's cold part sits where U = (D1 - D0)^2 / (2 eps) and D1 - D0 is 0.3 per cent of D0. A breath of 0.1 per cent in size changes W by its own size; the shapes' own forces move D1; and with the slope of W left out nothing pays for the change. Wherever shapes are strained the stiffness feeds itself. **As run: W = a0^2/(4 pi G) U(D), D the field the bit has AT REST under the round pull it feels now** (E = pull/a0, D = max(D0, E/(1+E)) + eps E, section 3). For a body at rest this is the rule's own W. It follows the body as it loses mass, and it does not answer to the shapes' forces. The letter is kept in the program (`wfield = True`) so the trials can be repeated. **Set J's word in this lane is the word of this reading, not of the letter.**
5. **The shapes' neighbour lists are kept fresh bit by bit,** not remade every million years as first built (below). The rule speaks of the neighbours that carry a shape, which means the neighbours now; lists a million years old were a saving of time that fails in the smallest bodies, whose innermost bits cross their neighbours' distance in half a million years.
6. **Trials on lone bodies were run before the step test,** to find 4 and 5: lone Segue 1, Willman 1, Tucana 4, Draco and Fornax, sets J and P, 60 to 800 million years, steps 0.025 to 0.4 million years. They are not known answer 1, which is run at the step the test finds. The share of the bits in G at rest, set J, lone, at 0.1 million years a step unless said:

| reading | Segue 1 | Willman 1 | others |
|---|---|---|---|
| the letter, lists every million years | 0.22 at 40, 0.00 at 60 (at a step of 0.025: 0.16 at 50, 0.01 at 75) | not run | Draco 0.95 at 700 (steps 0.1 and 0.2), 0.93 at 330 (step 0.33) |
| the letter, D1 smoothed over 2,000 bits in the order of distance | 0.87 at 40, 0.00 at 80 | 0.92 at 40, 0.03 at 80 | Draco 0.99 at 120 |
| the same, and D1 averaged over 20 (80) million years of the bit's path | 0.01 at 100 (0.74 at 100, 0.01 at 200) | 0.01 at 100 | Tucana 4 0.99 and Draco 0.98 at 300 |
| the letter, each shape keeping the W of the moment it was set | 0.00 at 100 | 0.03 at 100, 0.00 at 200 | Tucana 4 0.99 and Draco 0.97 at 300 |
| the letter, lists fresh | 0.86, 0.75, 0.69, 0.62 at 100, 200, 300, 400 | 0.75 at 300 | Draco 0.94 at 660 (step 0.33) |
| W frozen as laid at the start | 0.99 at 300 | | |
| **as run (4 and 5)** | **0.97 at 100 to 400, flat; 0.96 flat at a step of 0.2; 0.89 falling to 0.84 at 0.4** | **0.96, flat** | Draco 0.93 at 660 (step 0.33) |
| set P, for comparison | 0.97 falling to 0.95 at 400; 0.95 to 0.90 at a step of 0.4 | | |

   With W frozen as laid a lone body holds, but a body that loses mass in the host would keep a stiffness it no longer has; that reading was not taken. All these trials were run with the round push taken at the middle of a bit's step, before it was made exact ("Push, round part" below); the step test is run with the program as it now stands and is the check on the row "as run".
7. **The first step test was stopped** when lone Segue 1 in set J flew apart (its middle 26 R_h away after 1 billion years). Its outputs are kept in `_external_data/lss2/step_first_try_spoiled/` and are used for nothing.
8. **Tried and dropped: the round push with every bit spread over the finest length (0.1 R_h).** It takes away the steps of the round field (below, "Push, round part"), but the pull is not spread, so below that length the cold bits fall together: lone Segue 1 in set P stood at 0.90 at rest after 300 million years against 0.96, and its innermost bits were no quieter. The round push stays bit by bit.
9. **The runs are made at half the step the step test names** (below, "Step").
10. **Known answer 1 is read as `ADDENDUM_1.md` says, a change made after the step test was seen and before any known answer was run.** In set J the smallest lone bodies throw a few of their 40,000 cold bits out for good (Segue 1: 8 in 1 billion years at a step of 0.2, Willman 1: 19), and the rest recoils as one at about 2 metres a second; the page's line (the middle within 0.1 R_h of its start for 5 billion years) is 0.5 m/s for Segue 1. Read instead: the middle against the centre of mass of the bits within 10 R_h of it, and the centre of mass of all bits against its start, 0.1 R_h each. The page's own line is printed beside it and named in the result page where it is broken. The program's looks carry both (`bnd`, `com`, and `gone`, the cold bits beyond 10 R_h); this reading changes no force, and the step test was run on the text before it was added.
11. **Check C6 is read set by set, and set J is not a result: `ADDENDUM_2.md`, a change made after C6 was graded and before any run of SSF1's known answers or of the votes.** C6 holds in set P for all three bodies (largest move of the inner mass 0.0025 dex). In set J it fails for Fornax with twice the bits (0.0122 against 0.01), and the failure has a cause: the guard of set J's shapes acts 2.5 to 3.4 times as often with twice the bits in all three bodies, so how hard the shapes act depends on the count of bits. Set P goes on as the page says. For set J this lane gives no word (NOT EVALUABLE); its runs are still made and printed "as run, not a result", its rows make nothing FRAGILE, and one row is added for it as information: the eight named satellites with twice the bits. The grader reads C6 for each set from the C6 runs themselves and prints a set accordingly; the driver goes on past C6 if it holds in set P, and grades set P's votes as soon as they are in (`grade_main_p.out`), both sets at the end (`grade_main.out`). No force and no line of `lss2.py` or of the kernel is changed: the program text of the runs stays 172485b74b36.
12. **K3 is read a second time as `ADDENDUM_3.md` says, a change made after K3 was graded and before any vote was run.** By the page's line K3 does not hold (7 left out against 6). The second reading, against the same body alone under the rules, counts by the word of 1 January 2027 (`DECISION_2027-01-01.md`). The result page says first that K3 fails by the letter.
13. **Four lines of set P's runs in the host were seen before K3's second reading was made,** against the order addendum 3 gives (its point 6). On 1 January 2027, 14:28 EST, 40 minutes into the runs of the votes, the last printed look of four runs in the host was read to see how fast the runs go: Aquarius 2, Bootes 1, Canes Venatici 1 and Carina, at 1.4 to 1.5 of 5 billion years, each before its first near pass. Nothing was changed after it. The second reading is made by the grader's part `k3p`, written and committed before any vote was run, and leaves no choice to make.

## Decided

**The middle.** Mass-weighted mean place of all bits within 10/3 R_h of the last middle, repeated until it moves by less than 1e-5 R_h; its velocity is the mean of the same bits.

**Pull.** Exact sums in the order of distance from the middle. Round part: the mass strictly inside each bit's own distance. Lumps: harmonics l = 1 to 4, each bit against every other, the inner one's r^l over the outer one's r^(l+1). No rings and no grid. Softening as the page says: inside 0.1 R_h the distance is taken as 0.1 R_h. The net pull of the body on itself is taken out, so it cannot pull itself along.

**Push, round part.** Each bit in G raises the round field at its own distance by one step, from D- (the bits in G strictly inside) to D+ (itself added). The push on it is a0 times [f(D+) - f(D-)] / (D+ - D-), f = U - b S: the exact slope of the round energy as the bit moves. As first built it was a0 [E - b S'] at the middle of the step, which is the same thing only where E is straight; E bends sharply at D0 and where its two branches meet (near R_h in Draco), and there the push missed the slope by up to 1.6 per cent (found by check C1 when its test bits were chosen anew). The round field still steps by one part in (bits inside) whenever two bits change order, and the push answers 333 times over: the innermost few hundred cold bits jostle each other (lone Segue 1, set P: the cold bits inside 0.3 R_h move at about 0.6 km/s where the rest move at 0.1). This is the grain of this program; sets P and J and the lone twin all carry it alike.

**Push, lumps.** The energy F of RULES section 2 is laid on fixed spheres about the middle (one for every 128 cold bits where they start, then spaced 5 per cent wider each out to 2.3 times the edge) and 200 directions on each (10 by 20, Gauss). The field of the bits in G on a sphere comes from their sums inside and outside it, each bit spread over one spacing of the spheres with a smooth ramp. **The force on a bit is the exact slope of that energy with respect to the bit,** worked out backwards from the spheres to the bits. Sums over the bits are taken sphere by sphere first and then inward or outward over the spheres, so that no small sum is the difference of two large ones. So motion, pull and push together keep one energy, and a lone body is not heated by the way the push is worked out.

**No body pushes itself.** The mean push over the bits in G is taken out. What is put back is the one real net force: the slope of the host's loose field across the body.

**The host's loose field.** Its size never reaches D0 (largest 0.007 at about 250 kpc), so a0 E(D_0) on bits in G is nil everywhere and is asserted so. It enters only through T = D_0 + D_g on the spheres. Inside the host's edge it is nil.

**Bits in C.** The host's own part, a0 [E(D_0 + D_c) - b S'(D_c)] outward from the host's middle, bit by bit. What the body's own bits in C add: the same slope on the same spheres, with the field of the host's settled charge there.

**Cold bits at the start.** Radii where the cold mass inside equals (i + 1/2) shares of the whole. **Directions spread evenly at every depth** (a low-discrepancy sequence, turned at random for each draw), not drawn at random. Reason, measured: the push answers a lump in the field 333 times as strongly as the pull does (1/eps), so random directions start a body with net forces of 1 to 5 times its own pull, and after 60 million years 11 per cent of its bits move and its inner mass is up 35 per cent. Laid evenly: 0.6 per cent and 0.2 per cent. Stars: directions at random.

**Stars.** The whole stellar mass of SDR1's list inside the cut at 60 a. Speeds Gaussian with the Jeans spread in the pull of stars and cold charge, none above 0.95 of escape.

**Host.** Tables of its mass inside R, of settled and of loose charge; pull at each bit's own place. Density of its cold charge from the slope of the table. Random speed from Jeans with the cold charge as the tracer. Heights Hc and yl by summing outward.

**Heights, held, at rest.** On spheres about the middle, from the exact sums in the order of distance, carried beyond the last bit while the field is above D0/2. Held: as RULES section 3, repeated until no bit is taken away.

**Meetings.** Every 4 million years. Density of the body's cold bits from the 16 nearest (16 bit masses in the sphere to the 16th); where that sphere is smaller than 0.1 R_h, the count inside 0.1 R_h. The partner is one of the 16 nearest at random. Pairs are taken in a drawn order; pairs that share no bit with an earlier one are done together. Heights, held and at rest are taken once, before the meetings of that time. Let go first, then the body's own meetings, then those with the host's charge. In the densest bodies the odds are at their ceiling: in lone Segue 1 every cold bit meets at every round of 4 million years (Draco 0.70 of them, Fornax 0.39).

**With the host's charge.** Settled inside the edge, loose outside. A settled partner moves with odds 0.5 (set P) or 0.25 (set J), as SSF1's page fixes.

**Set J's shapes (RULES section 6), as read here.**
- A bit carries a shape if it is in G and its speed about the middle is 30 km/s or less. Stars carry none.
- dv/dx at a bit: the weighted least-squares fit to its neighbours' velocities (exact for any flow that is linear in place; a rigid turn gives an exact turn). Neighbours: the 16 nearest carriers, of which the ones that carry a shape now are used. The lists are made afresh for all bits every 20 million years, and between, at every step, for each bit that has moved against the middle by more than a fifth of the reach of its list, that has such a bit in its list, that has a bit in its list which carries no more, or that has begun to carry. A bit with fewer than 6 keeps its shape and takes no part until it has more.
- Through one step h becomes A^T h A with A = (1 - L dt/2)(1 + L dt/2)^-1.
- Volume of the bit: the sphere to its farthest neighbour, shared among the neighbours. W: departure 4 above.
- **The force is the partner of the flow and nothing more:** the work the forces do on any small motion of the bits equals the loss of shape energy when the shapes are carried through that motion with places held. The slopes of the volume and of W are left out, as the rules say. The turning of the direction n with the bit's place is left out too; the rules do not name it, and it is not part of the flow.
- A meeting above 30 km/s that changes a speed or a kind sets the shapes of its bits afresh. The guard at S^2 = 100 counts its acts and adds up the shape energy thrown away; both are in every run's output.

**Known answer K3, "the host's push shared by the satellite, as on the old record".** Set S: the field of the host (settled and loose) and the body's own round field are added as vectors at each bit in G, and the push is a0 E of the sum along it; no wall, no meetings.

**Sabotage.** "A push that pulls": the push on the bits in G with its sign turned, a lone body. "A closest approach of 1.5 kpc": ordinary bodies sent to a near point of 1.5 kpc.

**What is read.** Half-light radius: the median of the stars' distance from the middle on the sky (seen along z). Spread: of the stars' speed along z inside R_h on the sky. Masses inside 4/3, 10/3, 10, 100/3 and 100 R_h. Printed beside: shares in G, C and broken, the share of G at rest and held, the counts of meetings and of the guard.

**Step.** Kick, drift, kick. The search for the middle starts each step from where the last middle has drifted to.

The half-step test of the frozen page (lone Draco, Segue 1 and Fornax, sets P and J, 1 billion years, steps 0.8, 0.4, 0.2 and 0.1 million years; output `lss2_step.out`): the largest move of the inner mass against half the step is 5.6 dex at 0.8 (lone Segue 1 in set J comes apart), 0.0061 at 0.4 and 0.0046 at 0.2 (line 0.01). **The test names 0.4 million years.**

**Departure 9, made before any run in the host for a grade: the runs are made at 0.2 million years, half of what the test names.** The inner mass does not see it, but at 0.4 the smallest body is not yet steady: the middle of lone Segue 1 in set J moves 0.27 R_h in 1 billion years (0.038 at 0.2, 0.009 at 0.1); lone Segue 1 keeps 0.79 (set J) and 0.90 (set P) of its bits in G at rest after 1 billion years, against 0.96 and 0.94 at 0.2 and 0.97 and 0.95 at 0.1; set J's guard acts 260,000 times at 0.4 against 67,000 at 0.2. A step shorter than the test names can spoil no run; it costs time. Check C6 then sets 0.2 against 0.1 in the host.

STEP = 0.2 Myr

(The line above is the one the queue reads.)

**The compiled kernel.** `lss2_kernel.c`, plain C, one thread, compiled when the program is first loaded. It does the sums over the bits and the algebra of the shapes; the lines it replaces stay in `lss2.py` as the reference and run if no compiler is at hand. Check C5 holds the two against each other.

## The rows on the eight named satellites

The eight names reached this lane from the other author on the evening of 31 December, while the lone runs of known answer 1 were going and before any run in the host for a grade had started: Bootes 1, Carina 1, Draco 1, Reticulum 2, Segue 1, Sextans 1, Tucana 2, Ursa Minor 1 (`EIGHT.txt`). They were fixed in SSF1's queue before any graded run there. No outcome came with them. So the rows are run, and the word can be FRAGILE.

- Rows, as SSF1's page and its addendum name them: nearly all of the host's settled charge moves (0.95), body R, another draw (sets P and J); half the step, and l up to 8 (set P). Each in the host and alone: 128 runs. By addendum 2 set J has one more, twice the bits (80,000 cold, 8,000 stars), 16 runs: 144 in all. Set P's rows run first, then set J's twice the bits, then set J's other three.
- SSF1's line: FRAGILE "if a row on eight named satellites gives another word". Read here, before any row is run: a row's word over the eight, counted by the same lines against the same row's lone bodies, is set against the word of the same eight in the votes. The word of all 26 is printed beside it. A row that gives no word (runs missing, or more than 6 of the eight left out) is named and makes nothing FRAGILE by itself. Since addendum 2 only set P's rows can make the word FRAGILE; set J's are printed as run.
- They run after the votes are graded (`lss2_drive.py LANES rows`), because they cost half as much again as everything before them. The votes' grade is not held back for them; the result page says whether the rows are in.
- A body torn apart: if no bit is left within 10/3 R_h of the middle, the middle moves on as it last moved, and the readings go on (the stars' half-light radius is then that of what is left about that point, and the spread is 0 with fewer than six stars inside R_h). Added after the lone runs of known answer 1 had started, so those nine run the text before it; it changes nothing in a run where the middle has a bit near it.

## Checks (lss2_checks.py, output in lss2_checks.out)

- **C1 forces: PASS.** Single bits moved by a fifth of the gap to the nearest bit in distance, five bodies (as laid, squashed by 3 per cent, random directions, and two of them in the host at 200 kpc): the pull misses the slope of its energy by at most 0.0006 of its size, the push by at most 0.0073 (line 0.01). The test bits are drawn from those with more room than the median to their nearest bit in distance, so that the shift is not lost in rounding. A first run of this check failed by up to 40 per cent. The forces were right; the energy was rounded: the sums of the bits outside a sphere were taken as the difference of two sums 10^7 times larger.
- **C2 held: PASS.** 100,000 light bits 3 per cent under and over escape: all told right. A clump at 1,000 km/s: none held.
- **C3 meetings: PASS.** 20,000 own pairs and 20,000 meetings with the host, sets P and J: every outcome equals the rules typed out a second time, one meeting at a time (45 and 12 kinds of outcome met). Momentum kept to 1e-19; motion, warmth and height balance to 1e-16. Rates within 1.5 per cent of the density laid down, and within 0.2 per cent for the host's.
- **C4 set J: PASS.** Shapes strained to S^2 = 0.8 in the mean: the loss of shape energy equals the work of the forces to 5e-6 or better (line 1e-3), on three bodies, kernel and reference; the net force is 1e-17 of the sum of sizes; a turn of the whole body through 2 radians changes the shape energy by 3e-10 of itself.
- **C5 kernel against reference: PASS.** Forces to 1e-13 of the largest, energies to 1e-12, shapes to 1e-13, on seven bodies, among them two in the host with bits in C and broken ones, l = 0, and set J with strained shapes. With l = 8: 1e-14.
- **Lone Draco, 60 million years, meetings off (lss2_try.py, before the kernel):** middle moves 0.0015 R_h; 99.4 per cent of the bits in G at rest; half the step, spheres four times wider or narrower, l up to 2, 80,000 bits: the same within 0.7 per cent.

C6 (half the step, twice the bits) and the known answers of the frozen page are run by the queue in the page's order, after the step test. **C6: holds in set P, does not hold in set J** (`grade_c6.out`; addendum 2).

## Where the blind ends (2 January 2027, 04:39 EST)

- Set P's votes were graded by this lane's own grader at 04:37 EST, by the hand-over script and with nobody at the desk, and committed as 7217d4e4da. Until that commit nothing of SSF2, of LTC1 or of the other author's notes had been opened here.
- From this line on the author of this lane reads SSF2, to set the two programs side by side.
- Still to come, and so not blind in that sense: set J's runs as run (no word in this lane, addendum 2) and the 144 rows on the eight satellites (set P's can make the word FRAGILE). They run with the program as last committed (f80c14439a) and are graded by the grader as last committed (1981c87f03). If a line of either has to change after this point, the result page says so in its first lines.
- Also run after this point: SVW1 (the 26 seen from where we stand) and WSM1 (the two wide satellites). Their pages, programs and graders were committed before it.

