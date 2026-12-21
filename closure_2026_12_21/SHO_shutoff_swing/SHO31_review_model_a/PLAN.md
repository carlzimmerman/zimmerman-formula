# SHO31 PLAN: independent rerun of SHO25's model A

Written first, before any script or number of this lane, and before `sho25.py` was opened. Information only; moves no gate word.
kappa = 1/2 FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2) never pooled.

**Not blind.** Read so far: SHO25 RESULT, DEPARTURES, CANDIDATES (its numbers are therefore known), SFA1, RGT2-A1 and P4R1 results.
Not opened: `sho25.py`, `sfa1.py`, `sfa1_a1.py`, `rgt2_a1.py`, `cw1.py`.

## Own solver (from the Lagrangian alone)

Varying the action: lap phi = 4 pi G rho; lap Phi = lap phi + div K[(nu - 1) grad K phi]. Call P = (nu(|y|) - 1) y, y = grad K phi / a0, with y = smoothed
point mass + uniform outside Newtonian field. P is explicit, so no equation has to be solved. All numbers are integrals of P:
- tidal tensor at the Sun = integral of the third derivative of the Gaussian-smoothed Green function times (P - P_far), on an (r, cos theta) grid;
  its trace-free part is Q2, its trace / 3 is the pull per distance on a planet;
- pull on a pair (angular mean) = integral of the flux of P times minus the derivative of the filtered shell mass.
SFA1 used a multipole solver; this one uses no multipoles, so an agreement is a real second calculation.
Controls: linear limit (strong outside field) against closed forms; grid doubling; no-filter limit.

## Steps

1. Q2, Earth, Mars, Saturn at 1.778e-10 and 2.32e-10 m/s^2, each read (i) as the actual field (converted to the Newtonian one through the law) and (ii) as the Newtonian field.
   The gate names one number, not which reading; all are printed.
2. Fine map in the near length and the field, both footings, with a0 moved by +-1 sigma (16 per cent on kappa, SHO15). Two readings for a0: length kept, and length refitted.
3. G2 with the committed estimator, unedited; model A's boost; 4 and 16 populations; record's seeds, then two new seeds at least.
4. Pal 4: own filtered Jeans prediction, P4R1's likelihood, 14 justified cells.
5. SPARC: own change per point, record's grader.
6. Unused prediction: chosen before looking = (a) outer clusters on record other than Pal 4, (b) the smallest dwarfs near the Milky Way (size about the 30 pc length, weak field:
   model A must switch the law off there too, partly), against data on disk.
7. Then `sho25.py` is opened and compared.

## Word

- REFUTED: a gate line named by the gate text fails on some footing at SHO25's own numbers, or a number is wrong enough to change a word.
- CONFIRMED-WITH-LIMITS: every line holds at the gate's text, but a stated claim depends on a choice (field, seed, a0, draw).
- CONFIRMED: every line holds, also at the other field value, with new seeds, and under a0 moved by one sigma with the numbers kept.
Failure of an unused prediction is reported beside the word and does not by itself change it, unless it breaks one of the four gates.
Mutation: K applied once only (the response side dropped) must break the planet lines; environment key removed must bring back Pal 4's rejection.
