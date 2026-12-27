# Note for DRV1's spine, row S2b (for DRV1 to apply; not applied here). Replaces the note in FEX1_field_everywhere for item 8

> **Applied on 27 December 2026** in the spine's addendum A25: row S2b is PROVED. The C^1 potential is taken from here. The tie to the action, which these lanes do not mention, was proved there (`drv1_a25_join.lean`). The row's text in `SPINE.md` is the one that counts.

2026-12-22. Information only: adopts nothing, changes no count, no row word and no gate word. kappa = 1/2, 5.41 and L* are FITTED.

Checklist of A22 for S2b, "existence of the AQUAL field on R^3, and C^1":

- Items 1 to 6 (existence): reached by another road, `FEX1.fieldEverywhere`, `FEX1.tied`.
- Item 7 (uniqueness): `FEX2.oneField`, in the class of finite energy against a round lump of the same mass, not in the guessed class `InClass`. No point-by-point fall-off is proved. (Later the same day: the leading fall-off, without a rate, is proved in `../FEX6_every_shape`, see its FEX6_SPINE_PATCH.md.)
- Item 8 (C^1): **done, without Lieberman's theorem.** `FEX5.interiorC1 : FEX4.InteriorC1 K` for every K, no hypothesis. With it `FEX5.oneSmoothField : FEX4.OneSmoothField K`: exactly one continuous field, at every point the gradient of a C^1 potential.
  Scope: weak solutions on all of R^3 with continuous matter of compact support. SOB1's Prop `LiebermanC1` for box minimisers is a different statement and is not proved here, although the same argument is local.
- C^2 is not to be had in general: `FEX5.Sh.no_C2_potential`. Rows that assume a C^2 potential (ELV1's stationarity statements) keep that assumption where they need it.

Left to DRV1's judgement: whether the class of uniqueness (finite energy instead of fall-off) meets the row's own words, and whether S2b's word changes. S12d, S14b and S18 are untouched.
