# LSS2, addendum 1 to the frozen page: how known answer 1 is read

Written 31 December 2026, after the step test and before any run of the known answers. No satellite has been run in the host for a grade. The frozen page stands as it is. This page adds to line 1 of its known answers and says why. **It is a change made after something was seen**, and the result page will say so in its first lines.

## What was seen

The frozen page orders a step test before any run in the host: lone Draco, Segue 1 and Fornax for 1 billion years (output `lss2_step.out`). In set J, at a step of 0.2 million years, the middle of lone Segue 1 ended 0.038 R_h from its start, and it had been moving at a steady speed since 0.5 billion years.

Lone Segue 1 and Willman 1 were then followed again in set J for 1 billion years, with the momentum counted:

| | step, million years | cold bits that left for good, of 40,000 | the bits within 10 R_h, moving as one | the bits beyond, the other way | middle from its start |
|---|---|---|---|---|---|
| Segue 1 | 0.2 | 8 | 1.8 m/s | 1.8 m/s | 0.038 R_h |
| Willman 1 | 0.2 | 19 | 2.4 m/s | 2.4 m/s | 0.078 R_h |
| Segue 1 | 0.1 | 1 | 0.5 m/s | 0.5 m/s | 0.009 R_h |

(The speeds are momentum over the whole mass. Their sum is zero to 0.01 m/s in every row.) The body that stays together moves as one; nothing moves its core against the rest. It recoils from a few bits it has thrown out.

The bits are thrown out of the innermost third of R_h by the forces of set J's shapes. There the largest kick a bit gets in one step is 3 to 30 km/s in set J (lone Segue 1, 0.3 billion years, step 0.2), against 1 to 3 km/s in set P, where no bit left any of the three bodies.

## Why the page's line is not kept for this

The page's line is 0.1 R_h in 5 billion years. For Segue 1 that is a mean speed of 0.5 metres a second, and one cold bit thrown out at 20 km/s gives the rest of the body that speed. The line was written to catch a body that pushes itself: the page calls it "the answer the faulty grid failed", and lone bodies on that grid wandered 20 kpc. A body that recoils from bits it has thrown out does not push itself. The recoil changes none of the page's readings: all of them are taken against the middle, and the body's path in the host is not read against it at this size (2 m/s for 5 billion years is 0.01 kpc).

## The added reading

Known answer 1 holds for a body and a set if, at every look in 5 billion years,

1. the middle stays within 0.1 R_h of the centre of mass of the bits that are within 10 R_h of it, and
2. the centre of mass of all bits, wherever they have gone, stays within 0.1 R_h of its start.

The page's "if 1 fails, the program is at fault and nothing else is run" follows this reading. A core that moves against the rest of its body breaks line 1; a body that moves as a whole with nothing thrown out breaks line 2, or line 1 if bits trail behind it.

The page's own line (the middle against its start) is still worked out for all nine runs and printed beside the added one. Where it is broken, the result page says so in its first lines, with the number of bits that left.

## What this does not settle

Whether the kicks are set J's rule or the grain of this program in the innermost part of a small body. They come where shapes are strained up to the guard (S^2 = 100), and that is in the innermost few hundred bits, which the grain of the round push keeps hot (PLAN.md, "Push, round part"). Set J's word in this lane stays the word of the reading in PLAN.md, departure 4, with this beside it. The stars feel none of the shapes' forces.
