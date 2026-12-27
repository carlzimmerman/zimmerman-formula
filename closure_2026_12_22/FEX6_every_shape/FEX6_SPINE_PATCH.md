# Note for DRV1's spine, row S2b (for DRV1 to apply; not applied here). Adds to the note of FEX5_field_smooth

> **Applied on 27 December 2026** in the spine's addendum A25: row S2b is PROVED. Matter with edges and the fall-off are taken from here. The tie to the action, which these lanes do not mention, was proved there (`drv1_a25_join.lean`). The row's text in `SPINE.md` is the one that counts.

2026-12-22. Information only: adopts nothing, changes no count, no row word and no gate word. kappa = 1/2, 5.41 and L* are FITTED.

- Existence, uniqueness and C^1 now hold for every bounded measurable density of compact support, jumps and sharp edges included: `FEX6.edges_all`, `FEX6.oneFieldEveryBody_all`, for every K, no hypothesis.
- **Fall-off, which FEX5's note says is missing:** `FEX6.fluxFar_all` (|x|^2 V tends to M x/(4 pi |x|), so V is Newton's flux at leading order) and `FEX6.flatFarAway_all` (|x| g tends to sqrt(G M a0) x/|x|).
- These are limits without a rate. SOB1's class `InClass` asks for K/|x|^3 on the flux difference and K/|x| on the potential, orders chosen by heuristic (SOB1 D26). **That class is not reached here.** Uniqueness is proved in the finite-energy class, which needs no such rate.
- Not in any row, proved on the way: no self-force, no self-torque, the virial relation (`noSelfForce_all`, `noSelfTorque_all`, `virial_all`).

Left to DRV1's judgement: whether "decay at infinity" in the row's words is met by these limits, and whether S2b's word changes. S12d, S14b and S18 are untouched.
