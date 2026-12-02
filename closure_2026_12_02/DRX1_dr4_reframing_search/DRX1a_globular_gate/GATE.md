# DRX1a gate: the globular-cluster ratio does NOT reach 3 sigma. Not frozen, not run.

2026-12-02. Gate set by the coordinating session: freeze DRX1a only if the combined forecast reaches 3 sigma on
either footing under the governing reading, with the cluster mass profile pinned at the precision published HST /
JWST mass-function work gives. No Gaia row, no dispersion profile and no outside kinematic row was read.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.

## Result

| d(rh_m / rh_l) | canonical | alt |
|---|---|---|
| 0 (mass profile known exactly: the ceiling) | 2.25 sigma | 2.68 sigma |
| 0.05 (optimistic) | 2.15 | 2.57 |
| 0.10 | 1.92 | 2.29 |

Nine clusters (NGC 104, 3201, 4372, 4833, 5139, 6121, 6397, 6656, 6752), REST reading, the smaller form-B excess of
the two L* window ends. The cap is set by the terms DR4 cannot remove: residual anisotropy (2.5 %) and profile shape
(1.5 %), half correlated across clusters, against a mean form-B excess of 5.0 % (canonical) / 6.0 % (alt). Pinning
the mass profile better cannot lift the combined forecast past 2.7 sigma. `drx1a_gate.py` / `drx1a_gate.out`.

## Which reading governs

The record names none. CQ2's sealed prediction carries both, "either footing and in either reading (REST or MOVE)"
(`cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/SEALED_PREDICTION.md:42`). VNT1 calls REST "the worst case; v3s MOVE is Newton
exactly" (`closure_2026_11_20/VNT1_oort_comets_form_b/FROZEN_CRITERIA.md:17`). D10 and CFG820 used REST for globular
clusters. Under MOVE the separation is 0 by definition; the numbers above are REST only.

## Published mass-profile precision

Baumgardt's catalogue gives rh_m without an error, and its rh_m comes from Newtonian N-body fits that use the
clusters' kinematics. For a test of the gravity law that is circular, so the independent precision is worse than the
0.05 row. The gate fails even at 0, so this does not change the outcome.

## Stop

Per the gate rule: forecast written, nothing frozen, no fetch. Option 2 (a form-B N-body for the Pal 5 tails) left
unstarted, as asked.
