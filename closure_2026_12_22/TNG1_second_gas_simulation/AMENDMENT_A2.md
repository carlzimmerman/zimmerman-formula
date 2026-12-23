# TNG1 amendment A2: satellites are read at each output, not between two

2026-12-23, about 07:17 EST. Committed alone, before any mended speed of class P was computed. The checks of amendment A1 ran first (`tng1_mend_checks_first.out`).

**What the checks said.** (g) passes: the way of a satellite's core and its listed velocity agree (median ratio 1.002). Fewer than 0.1 per cent of the centres are not found again. **(h) fails:** with the old velocity of the centre put back, the nearest bin gives s = 0.614, not 0.666 (0.052 off, 0.05 allowed). At the first output alone the program returns the first reading exactly.

**Why.** Steps 2 and 3 of A1 average a satellite's place and velocity over 0.19 billion years. A satellite 60 kpc from its centre turns a good part of its orbit in that time, and the average cuts the corner. That is a fault of my step, not of the data.

**The step now.** Each satellite is read twice: at the first output with its place and listed velocity there, at the second with those there. Each reading falls into its own bin and counts one half. The centre's velocity stays the way of its core between the two outputs. M200, M500, r200c, star masses and the class come from the first output. The errors come from the 27 rooms, so counting a satellite twice does not make them smaller. Row 13 uses the satellite's own core's way instead of its two listed velocities. (h) is repeated with the same line.

**Printed besides, no vote.** The centre's way is itself an average over 0.19 billion years, so it may lose a little of the centre's motion. Output 86 of TNG300 (z = 0.169) is added, and the centre's motion against its halo is printed for the intervals 85-86, 84-85 and 84-86; if it falls with the length of the interval, the lost part is named. The main reading is also printed from 85-86.

**Check (e)** rests on the first reading, where both boxes had the same kind of velocity: I do not fetch TNG100's neighbouring output.

Termination line: TNG1 amendment A2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
