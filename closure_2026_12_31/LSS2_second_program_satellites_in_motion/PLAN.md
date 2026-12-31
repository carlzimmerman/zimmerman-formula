# LSS2 plan: what the program does that the rules and the two pages do not say

Kept up to date as it is decided. Nothing here is a result; no satellite has been run in the host for a grade. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.

## Where the build stands (31 December, evening)

| stage | what | state |
|---|---|---|
| a | bodies, host, round pull and push about the middle of all bits | done |
| b | held, at rest, let go, the eight meeting rules, set P's limit | written; checks C2 and C3 pass |
| d | pull and push that are not round, to l = 4 | written; check C1 passes |
| c | set J's shapes | not written |
| e | compiled inner loops, queue, grader | not written |

## Decided

**The middle.** Mass-weighted mean place of all bits within 10/3 R_h of the last middle, repeated until it moves by less than 1e-5 R_h; its velocity is the mean of the same bits.

**Pull.** Exact sums in the order of distance from the middle. Round part: the mass strictly inside each bit's own distance. Lumps: harmonics l = 1 to 4, each bit against every other, the inner one's r^l over the outer one's r^(l+1). No rings and no grid. Inside 0.03 R_h the distance is taken as 0.03 R_h. The net pull of the body on itself is taken out, so it cannot pull itself along.

**Push, round part.** a0 [E(D1) - b S'(D1)] outward on each bit in G, D1 from the bits in G inside its own distance, half of the bit itself counted. This is the exact step of the round energy across the bit's own shell.

**Push, lumps.** The energy F of RULES section 2 is laid on fixed spheres about the middle (one for every 128 cold bits where they start, then spaced 5 per cent wider each out to 2.3 times the edge) and 200 directions on each (10 by 20, Gauss). The field of the bits in G on a sphere comes from their sums inside and outside it, each bit spread over one spacing of the spheres with a smooth ramp. **The force on a bit is the exact slope of that energy with respect to the bit,** worked out backwards from the spheres to the bits. Sums over the bits are taken sphere by sphere first and then inward or outward over the spheres, so that no small sum is the difference of two large ones. So motion, pull and push together keep one energy, and a lone body is not heated by the way the push is worked out. The first version (lumps on rings of equal bit count, read back between the rings) was not the slope of any energy: it heated a lone Draco, and with rings of 512 bits blew it up. It is gone.

**No body pushes itself.** The mean push over the bits in G is taken out. What is put back is the one real net force: the slope of the host's loose field across the body.

**The host's loose field.** Its size never reaches D0 (largest 0.007 at about 250 kpc), so a0 E(D_0) on bits in G is nil everywhere and is asserted so. It enters only through T = D_0 + D_g on the spheres. Inside the host's edge it is nil.

**Bits in C.** The host's own part, a0 [E(D_0 + D_c) - b S'(D_c)] outward from the host's middle, bit by bit. What the body's own bits in C add: the same slope on the same spheres, with the field of the host's settled charge there.

**Cold bits at the start.** Radii where the cold mass inside equals (i + 1/2) shares of the whole. **Directions spread evenly at every depth** (a low-discrepancy sequence, turned at random for each draw), not drawn at random. Reason, measured: the push answers a lump in the field 333 times as strongly as the pull does (1/eps), so random directions start a body with net forces of 1 to 5 times its own pull, and after 60 million years 11 per cent of its bits move and its inner mass is up 35 per cent. Laid evenly: 0.5 per cent and 0.2 per cent. Stars: directions at random.

**Stars.** The whole stellar mass of SDR1's list inside the cut at 60 a. Speeds Gaussian with the Jeans spread in the pull of stars and cold charge, none above 0.95 of escape.

**Host.** Tables of its mass inside R, of settled and of loose charge; pull at each bit's own place. Density of its cold charge from the slope of the table. Random speed from Jeans with the cold charge as the tracer. Heights Hc and yl by summing outward.

**Heights, held, at rest.** On spheres about the middle, from the exact sums in the order of distance, carried beyond the last bit while the field is above D0/2. Held: as RULES section 3, repeated until no bit is taken away.

**Meetings.** Every 4 million years. Density of the body's cold bits from the 16 nearest (16 bit masses in the sphere to the 16th); where that sphere is smaller than 0.1 R_h, the count inside 0.1 R_h. The partner is one of the 16 nearest at random. Pairs are taken in a drawn order; pairs that share no bit with an earlier one are done together. Heights, held and at rest are taken once, before the meetings of that time. Let go first, then the body's own meetings, then those with the host's charge.

**With the host's charge.** Settled inside the edge, loose outside. A settled partner moves with odds 0.5 (set P) or 0.25 (set J), as SSF1's page fixes.

**What is read.** Half-light radius: the median of the stars' distance from the middle on the sky (seen along z). Spread: of the stars' speed along z inside R_h on the sky. Masses inside 4/3, 10/3, 10, 100/3 and 100 R_h.

**Step.** Kick, drift, kick. 0.2 Myr tried on Draco; half of it changes nothing that was looked at. To be fixed by the half-step test of the frozen page.

## Checks so far (lss2_checks.py)

- **C2 held: PASS.** 100,000 light bits 3 per cent under and over escape: all told right. A clump at 1,000 km/s: none held.
- **C3 meetings: PASS.** 20,000 own pairs and 20,000 meetings with the host, sets P and J: every outcome equals the rules typed out a second time, one meeting at a time (45 and 12 kinds of outcome met). Momentum kept to 1e-19; motion, warmth and height balance to 1e-16. Rates within 1.5 per cent of the density laid down (Draco, Fornax, Segue 1), and within 0.2 per cent for the host's.
- **C1 forces: PASS.** Single bits moved by a fifth of the gap to the nearest bit in distance, five bodies (as laid, squashed by 3 per cent, random directions, and two of them in the host at 200 kpc): the pull misses the slope of its energy by at most 0.0008 of its size, the push by at most 0.0053 (line 0.01). A first run of this check failed by up to 40 per cent. The forces were right; the energy was rounded: the sums of the bits outside a sphere were taken as the difference of two sums 10^7 times larger. They are now summed sphere by sphere and then inward or outward.
- **Lone Draco, 60 million years, meetings off (lss2_try.py):** middle moves 0.0015 R_h; 99.4 per cent of the bits in G at rest; half the step, rings of 32 or 512, l up to 2, 80,000 bits: the same within 0.7 per cent.

## Still to write

(c) set J's shapes; (e) compiled inner loops (one force call takes 0.25 s now, too slow for 242 runs), the queue and the grader. Then the known answers of the frozen page in its order, and only then any run for a grade.
