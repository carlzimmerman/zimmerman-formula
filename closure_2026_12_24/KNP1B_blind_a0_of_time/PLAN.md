# KNP1B: blind second program for KNP1 addendum A. Plan, written before any run

2026-12-24. Information only. Read: ADDENDUM_A and FROZEN_CRITERIA of KNP1, the folder GWP14B, and GWP14's frozen page. Nothing else of KNP1 was opened.

**Not blind to:** what those pages print. The addendum says how galaxies came out when a0 and the rate of meetings both follow H (one of four on the law, the others 0.12 to 0.21 dex above it at R), and what its author expects. GWP14B's stored runs were also seen, so the control's numbers are known.

**Program.** `gal.c` and `meet.h` are GWP14B's. `meet.h` is not changed. `gal.c` gets, with e = H(t)/H0:
- `p`: the push is worked out with the scale a0 e^p and the threshold share x0 = (threshold as before)/e^p, so the threshold flux stays what it was at every time. The depth of the push and its field energy use the same scale.
- `rate=1`: the strength of the meetings is K/e. Today's is unchanged.
- `sab=1`: the sabotage, the threshold not divided by e^p.
- The yardstick, R and the read radii keep today's a0. Early on the threshold can be a share above 1; then the push is (x - x0)/eps, as in GWP14B.

**Runs.** 3e11 Msun, histories 3, 6, 9, 10, both footings, 16,000 shells, seed 1, K 500, q 0.15, w_b 900: control; p = 1; rate as 1/e; p = 1/2. Then p = 1/4 where p = 1/2 fails, p = 3/4 where it holds.

**A trouble known now.** On canonical GWP14B's own vote has only 2 of 4 of these histories on the law (-0.112 and -0.106 dex at R/2, against 0.10), so **the control row fails there before a0 is moved at all**. The cause is a choice GWP14B itself later called the wrong one: two shells that both still spread never meet. With them allowed to meet (`both0=1`, the literal law) its stored runs give 4 of 4 on both footings. So, fixed now:
1. Set A, GWP14B's vote settings, all rows. This is the set asked for, and its words are given by the letter.
2. Set B, `both0=1`, all the same rows. Its words are given beside.
3. Where the control row of a set fails, a failing row of that set does not show that a0 must stand still, and the page will say so next to the word. Then set B is the one that can be read, if its control holds.

**Seed scatter.** Seed 2 at history 9, the four set-ups, both footings, set A.

**Known answers.** (a) switches off, GWP14B's stored run for canonical and alt, history 3, digit for digit; (b) the push out of the program's own force routine at 4,000 random places and epochs (z 0 to 40) for each of p = 0, 1/2, 1, against a root found apart in Python, 1e-9; the strength of meetings against K/e, 1e-12; (c) the sabotage must be refused by (b).

KNP1B; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
