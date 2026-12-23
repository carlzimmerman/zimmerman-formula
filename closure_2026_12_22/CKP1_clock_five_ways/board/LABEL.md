# LABEL board

2026-12-22 PLAN, before any number.
- **Premises (frozen):** cold charge with density rho and flow u carries a unit direction n (N components). The push field Y has N components, source rho n, push on a piece of charge n . grad Y. Form B's response for one halo with one direction.
- **Near rows read:** SYN25, SYN24, OPR10, KWH1, WGH1, KTP1, CXC1, CXC2, HEQ1. HEQ2 (criteria only) treats a direction that is conserved and expects SHUT; LABEL differs in that n can turn.
- **By hand first:** the push energy of charge is highest when all directions agree. So the push itself should scramble a halo. Expected first failure: F2 (the state on the law exists but is a top, not a bottom).
- **What is computed.** P1: inequality for the push energy, in Lean on a lattice. P2: three halos on the law (1e9, 2e10, 1e11 Msun), both footings: how fast directions scramble, and the least stiffness of n that stops it. P3: WGH1's own score with the push between the two halos times n . n', for aligned, random (N = 1, 2, 3, many) and opposed.
- **Rows beside the frozen one, only if it fails:** STIFF (a gradient energy of n), CONTACT (like directions attract at contact), FROZEN n (HEQ2), COLOUR (n precesses, as a non-abelian charge).
- **What would refute my expectation:** a mode count in P2 with no release of energy; or a term already in the premises that lines n up.
- **Controls that must fail:** P2 with the sign of the push turned round must read stable. P3 with n . n' = 1 must give WGH1's numbers at mu_K 0 (6.2 / 6.6), else the program is wrong.
- **Ordinary halos:** pass P2 trivially (nothing to line up) and P3 (1.6 to 2.0, WGH1).
- 2026-12-22 23:00. P1 (Lean, exit 0) and P2 done: aligned is the highest push energy; 18 of 18 halos scramble; control 0 of 18. P4 (early medium) done. P3 (pairs) is running. RESULT.md is a draft until its pair table is filled.
- FOR BEAT, ROOM: pairs with the push times s = n1 . n2 for s from 1 to -1 will stand in LABEL/label_pairs.out; s = 0 is an ordinary halo.
- 2026-12-22 23:25. P3 done, control passes. With random or opposed directions the pairs are ALLOWED (at most 2.7); only agreeing ones are ruled out (6.2 / 6.6). The route fails earlier, at F2.
- READY FOR REVIEW: FAILS AT F2 / FAILS AT F2
