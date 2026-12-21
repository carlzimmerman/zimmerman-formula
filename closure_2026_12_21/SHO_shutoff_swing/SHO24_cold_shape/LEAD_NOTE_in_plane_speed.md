# Lead note (2026-12-21): the Milky Way in-plane rows are not exactly the law

SHO24 section 6 is confirmed by a separate calculation (`lead_rmv_check.py`: exponential disc 4.6e10 Msun, 2.6 kpc, point bulge 1e10 Msun, canonical a0).

| R (kpc) | 5 | 8.1 | 12 | 20 | 27 | 40 |
|---|---|---|---|---|---|---|
| RM-v speed over the law's speed | 1.065 | 1.069 | 1.049 | 1.016 | 1.006 | 1.002 |

**Cause.** RM-v adds a round cloud with M_cold(<r) = r v_law^2/G - M_b(<r) to the baryons' Newtonian field. M_b(<r) is the baryon mass inside a sphere; a disc
pulls harder in its plane than that mass would. The difference is counted twice, so the total exceeds the law's speed.

**What is affected.**
- The decision of 2026-11-24b, section 2, says RM-v's speed "is the algebraic a0 law applied to the in-plane Newtonian field". It is not, inside about 20 kpc.
  The sealed numbers of CFG553 follow CFG553's own definition and are unchanged; the sentence that calls them form B's is what does not hold.
- Results that use RM-v in the plane as form B: rows P2 and P5, KAP1 (kappa from the Milky Way curve), and others that cite them. A model that is too fast at fixed a0
  returns an a0, and so a kappa, that is too low. Size not computed here.
- P5 (30 to 60 kpc) is hardly touched (below 1 per cent).

**Not done.** No sealed number, decision or word is changed. Whether form B's in-plane rows should be read with the law itself is Carl's decision, and it would be
made after the data have been seen, so it must be labelled post hoc.
