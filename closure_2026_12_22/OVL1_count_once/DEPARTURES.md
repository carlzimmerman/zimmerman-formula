# OVL1 DEPARTURES

- **D1, after T1 had run once.** With SYN11A's lattice backgrounds and a0 = 1 all on-shell points were locked, so the law zone was not tested on shell. a0 was made a free number of the lattice (0.001 to 1) and backgrounds with up to 90 per cent of the
  points in the law zone were added. The word did not change.
- **D2, while the growth solver was being tested, before any growth number.** The first stopping rule asked the two split variables to agree to 1e-5 and wasted steps; it now stops when the responses at the graded wave numbers are steady to 3e-5 three checks
  running. The test layers had to be changed too: the first set had no locked plane, so it did not test the lock.
- **D3, a new attack, D5, added after the criteria and after the rows (part C), T1 and T4 were known; written here and committed before it is computed.** SYN14 (origin 648f6ce8fb) found that 3,968 real edge-on discs do not bend toward their neighbours, which
  rules out laws that pull ordinary matter toward its neighbours and leave the cold halo out. In OVL1 the two also fall differently wherever the lock is open, so the same data must be faced.
  Hand argument, not a result: across a locked shell eta is constant, so an outside extra pull cannot get in; a disc inside such a shell should feel no push against its halo.
  1. Solver: the median disc of SYN14's list and its counted halo in a uniform outside field with extra pull 5e-13 and 1.8e-12 m/s^2 along the disc's axis. Printed ring by ring: the push on ordinary matter less that on the cold part, over the outside extra pull.
  2. The same with the lock removed (the law read by the baryons alone) must give a push of order 1: control.
  3. All 3,968 discs: is there a locked shell outside the disc (counted halo; the paper's own halo beside it)? Discs without one get the factor the solver gives for their largest c / p(b).
  4. SYN14's own fit with each disc's forecast multiplied by that factor. **Word, per footing: SURVIVES THE DISCS** if the least the theory allows (0.55, SYN14's number) is within 2 errors of the bend found, or if no more than 5 per cent of the discs carry any
     forecast and the mean factor over all is at most 0.11; **RULED OUT BY THE DISCS** if 0.55 is more than 4 errors away; else STRAINED. The word is information beside words 1 to 3 and is printed with them.
- **D4, two solver faults found by their own controls and mended.** (a) Static solver: the corner of the energy was rounded at 1e-3 a0, too coarse where the law's pull itself is 0.02 a0 (round control off by 9.5 per cent at 200 kpc). It is now rounded down to 1e-4 a0; the
  control reads 1.1 per cent. The frozen control line said nothing about a number; the script's own lines went from 1 to 2 per cent. D1 to D3 did not change their words. (b) Range test for round systems: a well deeper than the lock can have its flux change sign while the two pulls stay locked; the shooting rule took that for a
  failure and found no solution. T8 is read as in SYN11A, on the law without cold matter; with the counted halo the pull there does not change at all.
- **D5, after the first word of attack D5 was known (canonical SURVIVES, 1.4 errors in the kindest case and an error so large that the test has little power there; alt STRAINED, 2.6): a harder version, post hoc, written and committed before it is computed.** Step 4 as frozen takes SYN14's bend per unit push, that is
  the grip of a Newtonian halo. In OVL1 the halo grips a disc about half as hard (D3), so a push should bend it more, and the push here is stronger on the inner rings than on the outer ones, which also bends it. So the first word is kind to the theory.
  The harder version solves the bend in OVL1's own field: rings of the median disc free to move, stiffness from the second derivative of the field energy at the solution with the outside pull on, halo rigid or live (its density follows its own potential, as in SYN14), inner slope 0.5 or 1; the ring basis and the image filter are SYN14's.
  Control: the same finite elements with SYN14's own theory must return SYN14's bend for that disc within 20 per cent. Each disc's forecast is SYN14's table times (bend here / bend in SYN14's model, both for the median disc, at the disc's own c / p). **Words as in D3 of this list. The harder word is the one reported; the
  first one stays on record beside it.**
