# CLS1 departures

Written as they happened, 2026-12-25. Information only; adopts nothing; moves no gate word.

- **D1, before any run that votes: a line of known answer B1 was too tight.** The page asks that LCL1's pulls *and pushes* come back to 1e-5 when all charge is in one halo. The pulls do (1.3e-7). The pushes are off by 2.1e-5 (canonical) and 5.8e-6 (alt). Near its edge the push grows 333 times as fast as the pull that makes it (eps = 0.003), so the chip's rounding shows there. Line for the pushes now 1e-4.
- **D2, before any run that votes: known answer B7 failed at first by the scene's fault.** The small halo was laid out to 100 kpc, just where its own push ends, so 5 of its 60 charges stood outside the push and belonged to no one, as the rule wants. It is laid out to 70 kpc now. The failed output is kept ([cls1_b_check_FIRST.out](cls1_b_check_FIRST.out)).
- **D3, before any run: what the page left open in test B, fixed now.**
  - A halo pulls loose charge like a body whose mass grows evenly out to its edge, the place where its pull falls to D0 a0. Loose charge outside every edge has no push. The law on record would give it a push from the sum of all charge.
  - The own pull carries no even background, since each halo is a finite body.
  - A small halo inside a great one is known by its settled charge alone, and only while it holds 8 points or more (8e10 Msun). Below that its charge is loose.
  - Escape is reckoned from all matter inside the charge's distance for a halo that stands alone, and from its settled charge with its share of ordinary matter for one inside another.
  - Halo, name and rest are looked up at every common step, 0.05 billion years at most.
- **D4, before any run that votes: test C uses 8,000 bits of stars and 20,000 of charge, softening 0.3 kpc, steps of 2 million years.** The page gave no numbers. Its first known answer (the lone galaxy stays) covers them.
- **D5, before any run that votes ended: a faster sum on the graphics chip.** The same sum over all points, but 128 targets read the sources together in blocks of 512. It is 1.6 times faster under the load of the day. Against double precision it is off by 5e-7 to 1.3e-6 of the largest pull, the plain sum by up to 1.2e-5. The first check held the two chip sums against each other and failed by the plain one's rounding ([kept](cls1_b_check_SECOND.out)); known answer B2 now holds the faster one against double precision, and B1 uses the plain one on both sides. Two runs begun eight minutes earlier with the plain sum were stopped and begun again; nothing had been read from them.
