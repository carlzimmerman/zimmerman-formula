# FLH1 AMENDMENTS

## A1 (POST HOC, reported only; written 2026-11-29 after `flh1_numbers.out` existed)

The frozen M0 bracket B2 (test-field infall in the free law field) counts only shells whose turnaround radius is inside
R_k. It came out at 0.052-0.260 of the demand (passes the SPARC-shape line in 12 / 12 canonical, 11 / 12 alt), while the
same shells turned around 75-409 M_b in total. That lower bound is too weak to grade anything: it ignores every shell that
turned around outside R_k and falls back through it.

A1 adds `flh1_posthoc_A1.py`: each turned shell then follows a radial orbit in the fixed law potential with apocentre r_ta
(background terms dropped after turnaround), and two readings are reported: the snapshot at the cell's epoch and the
phase-mixed fraction of the period spent inside R_k. Reported only. No frozen word changes: M0's governing number stays
the reference layout s_k (frozen), and the lane word does not depend on A1.

A2 (wording, no number): the frozen M0 word in the script reads "FAILS AT SPARC SHAPE" from s_k alone; RESULT.md states that
s_k is a lower bound only under the claim that the free phantom's extra pull cannot reduce the gathering, which is argued,
not computed.
