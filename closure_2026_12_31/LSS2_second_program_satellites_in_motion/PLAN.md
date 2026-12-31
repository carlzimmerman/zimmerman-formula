# LSS2 plan: what the program does that the rules and the two pages do not say

Kept up to date as it is decided. Nothing here is a result; no satellite has been run in the host for a grade. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.

## Where the build stands (31 December, evening)

| stage | what | state |
|---|---|---|
| a | bodies, host, round pull and push about the middle of all bits | done |
| b | held, at rest, let go, the eight meeting rules, set P's limit | done; checks C2 and C3 pass |
| d | pull and push that are not round, to l = 4 | done; check C1 passes |
| c | set J's shapes | done; check C4 passes |
| e | compiled inner loops (lss2_kernel.c), queue (lss2_queue.py) | done; the kernel equals the reference lines to 1e-13 |
| | step test of the frozen page | running |
| | grader for the known answers and the votes | being written |

Files: `lss2.py` the program; `lss2_kernel.c` its sums over the bits, compiled; `lss2_checks.py` checks C1 to C5 with their output `lss2_checks.out`; `lss2_queue.py` runs a list of jobs side by side, each list from a copy of the program text taken when the list starts; `lss2_grade.py` sets the outputs against the lines; `lss2_try.py` short lone-body trials used while building.

## Departures from the frozen page, all made before any run in the host for a grade

1. **Fixed spheres for rings.** The page describes harmonics "on rings of equal bit count". Built that way, the force was not the slope of any energy: a lone Draco heated (99.6 to 95.9 per cent of its bits at rest in 100 million years, meetings off), and with wider rings blew up. The lumps are now laid on spheres at fixed distances from the middle and the force is the exact slope of the energy on them (below). Known answer 1 could not hold without this.
2. **Cold bits are laid with evenly spread directions,** not drawn at random (below, with the measured reason).
3. **One test orbit was run before the step test,** while the program was being built: Draco in the host, meetings off, 0.2 million years a step, 1.3 billion years. It is not known answer 2, which is run again at the step the test finds. It showed: near point 53.00 kpc for the body and for a single point (asked 53); largest distance between them 0.006 kpc; half-light radius 0.231 to 0.239, spread 4.85 to 5.28.

## Decided

**The middle.** Mass-weighted mean place of all bits within 10/3 R_h of the last middle, repeated until it moves by less than 1e-5 R_h; its velocity is the mean of the same bits.

**Pull.** Exact sums in the order of distance from the middle. Round part: the mass strictly inside each bit's own distance. Lumps: harmonics l = 1 to 4, each bit against every other, the inner one's r^l over the outer one's r^(l+1). No rings and no grid. Softening as the page says: inside 0.1 R_h the distance is taken as 0.1 R_h. The net pull of the body on itself is taken out, so it cannot pull itself along.

**Push, round part.** a0 [E(D1) - b S'(D1)] outward on each bit in G, D1 from the bits in G inside its own distance, half of the bit itself counted. This is the exact step of the round energy across the bit's own shell.

**Push, lumps.** The energy F of RULES section 2 is laid on fixed spheres about the middle (one for every 128 cold bits where they start, then spaced 5 per cent wider each out to 2.3 times the edge) and 200 directions on each (10 by 20, Gauss). The field of the bits in G on a sphere comes from their sums inside and outside it, each bit spread over one spacing of the spheres with a smooth ramp. **The force on a bit is the exact slope of that energy with respect to the bit,** worked out backwards from the spheres to the bits. Sums over the bits are taken sphere by sphere first and then inward or outward over the spheres, so that no small sum is the difference of two large ones. So motion, pull and push together keep one energy, and a lone body is not heated by the way the push is worked out.

**No body pushes itself.** The mean push over the bits in G is taken out. What is put back is the one real net force: the slope of the host's loose field across the body.

**The host's loose field.** Its size never reaches D0 (largest 0.007 at about 250 kpc), so a0 E(D_0) on bits in G is nil everywhere and is asserted so. It enters only through T = D_0 + D_g on the spheres. Inside the host's edge it is nil.

**Bits in C.** The host's own part, a0 [E(D_0 + D_c) - b S'(D_c)] outward from the host's middle, bit by bit. What the body's own bits in C add: the same slope on the same spheres, with the field of the host's settled charge there.

**Cold bits at the start.** Radii where the cold mass inside equals (i + 1/2) shares of the whole. **Directions spread evenly at every depth** (a low-discrepancy sequence, turned at random for each draw), not drawn at random. Reason, measured: the push answers a lump in the field 333 times as strongly as the pull does (1/eps), so random directions start a body with net forces of 1 to 5 times its own pull, and after 60 million years 11 per cent of its bits move and its inner mass is up 35 per cent. Laid evenly: 0.6 per cent and 0.2 per cent. Stars: directions at random.

**Stars.** The whole stellar mass of SDR1's list inside the cut at 60 a. Speeds Gaussian with the Jeans spread in the pull of stars and cold charge, none above 0.95 of escape.

**Host.** Tables of its mass inside R, of settled and of loose charge; pull at each bit's own place. Density of its cold charge from the slope of the table. Random speed from Jeans with the cold charge as the tracer. Heights Hc and yl by summing outward.

**Heights, held, at rest.** On spheres about the middle, from the exact sums in the order of distance, carried beyond the last bit while the field is above D0/2. Held: as RULES section 3, repeated until no bit is taken away.

**Meetings.** Every 4 million years. Density of the body's cold bits from the 16 nearest (16 bit masses in the sphere to the 16th); where that sphere is smaller than 0.1 R_h, the count inside 0.1 R_h. The partner is one of the 16 nearest at random. Pairs are taken in a drawn order; pairs that share no bit with an earlier one are done together. Heights, held and at rest are taken once, before the meetings of that time. Let go first, then the body's own meetings, then those with the host's charge.

**With the host's charge.** Settled inside the edge, loose outside. A settled partner moves with odds 0.5 (set P) or 0.25 (set J), as SSF1's page fixes.

**Set J's shapes (RULES section 6), as read here.**
- A bit carries a shape if it is in G and its speed about the middle is 30 km/s or less. Stars carry none.
- dv/dx at a bit: the weighted least-squares fit to its neighbours' velocities (exact for any flow that is linear in place; a rigid turn gives an exact turn). Neighbours: the 16 nearest that carried a shape when the lists were last made, which is every million years; of those, the ones that carry one now. A bit with fewer than 6 keeps its shape and takes no part until it has more. A bit that begins to carry between two lists waits for the next list.
- Through one step h becomes A^T h A with A = (1 - L dt/2)(1 + L dt/2)^-1.
- Volume of the bit: the sphere to its farthest neighbour, shared among the neighbours. W from D1 at the bit, as section 2 gives it for the round part.
- **The force is the partner of the flow and nothing more:** the work the forces do on any small motion of the bits equals the loss of shape energy when the shapes are carried through that motion with places held. The slopes of the volume and of W are left out, as the rules say. The turning of the direction n with the bit's place is left out too; the rules do not name it, and it is not part of the flow.
- A meeting above 30 km/s that changes a speed or a kind sets the shapes of its bits afresh. The guard at S^2 = 100 counts its acts and adds up the shape energy thrown away; both are in every run's output.

**Known answer K3, "the host's push shared by the satellite, as on the old record".** Set S: the field of the host (settled and loose) and the body's own round field are added as vectors at each bit in G, and the push is a0 E of the sum along it; no wall, no meetings.

**Sabotage.** "A push that pulls": the push on the bits in G with its sign turned, a lone body. "A closest approach of 1.5 kpc": ordinary bodies sent to a near point of 1.5 kpc.

**What is read.** Half-light radius: the median of the stars' distance from the middle on the sky (seen along z). Spread: of the stars' speed along z inside R_h on the sky. Masses inside 4/3, 10/3, 10, 100/3 and 100 R_h. Printed beside: shares in G, C and broken, the share of G at rest and held, the counts of meetings and of the guard.

**Step.** Kick, drift, kick. Fixed by the half-step test of the frozen page; the line that names it is added below when the test has run.

**The compiled kernel.** `lss2_kernel.c`, plain C, one thread, compiled when the program is first loaded. It does the sums over the bits and the algebra of the shapes; the lines it replaces stay in `lss2.py` as the reference and run if no compiler is at hand. Check C5 holds the two against each other.

## Checks (lss2_checks.py, output in lss2_checks.out)

- **C1 forces: PASS.** Single bits moved by a fifth of the gap to the nearest bit in distance, five bodies (as laid, squashed by 3 per cent, random directions, and two of them in the host at 200 kpc): the pull misses the slope of its energy by at most 0.0008 of its size, the push by at most 0.0053 (line 0.01). A first run of this check failed by up to 40 per cent. The forces were right; the energy was rounded: the sums of the bits outside a sphere were taken as the difference of two sums 10^7 times larger.
- **C2 held: PASS.** 100,000 light bits 3 per cent under and over escape: all told right. A clump at 1,000 km/s: none held.
- **C3 meetings: PASS.** 20,000 own pairs and 20,000 meetings with the host, sets P and J: every outcome equals the rules typed out a second time, one meeting at a time (45 and 12 kinds of outcome met). Momentum kept to 1e-19; motion, warmth and height balance to 1e-16. Rates within 1.5 per cent of the density laid down, and within 0.2 per cent for the host's.
- **C4 set J: PASS.** Shapes strained to S^2 = 0.8 in the mean: the loss of shape energy equals the work of the forces to 5e-6 or better (line 1e-3), on three bodies, kernel and reference; the net force is 1e-17 of the sum of sizes; a turn of the whole body through 2 radians changes the shape energy by 3e-10 of itself.
- **C5 kernel against reference: PASS.** Forces to 1e-13 of the largest, energies to 1e-12, shapes to 1e-13, on seven bodies, among them two in the host with bits in C and broken ones, l = 0, and set J with strained shapes. With l = 8: 1e-14.
- **Lone Draco, 60 million years, meetings off (lss2_try.py, before the kernel):** middle moves 0.0015 R_h; 99.4 per cent of the bits in G at rest; half the step, spheres four times wider or narrower, l up to 2, 80,000 bits: the same within 0.7 per cent.

C6 (half the step, twice the bits) and the known answers of the frozen page are run by the queue in the page's order, after the step test.
