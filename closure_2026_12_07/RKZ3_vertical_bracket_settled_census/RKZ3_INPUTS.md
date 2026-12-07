# RKZ3 inputs: the measurements (committed alone, before any model number of the lane exists)

Written 2026-12-07 at about 23:10 UTC, after the criteria were committed and while the field tables are being built by
a separate agent that is told not to compute the graded quantity. No model number of this lane has been seen.

| id | K_z(R0, 1.1 kpc)/(2 pi G), Msun/pc^2 | where it comes from |
|---|---|---|
| P | 66.4 +- 2.2 | as the frozen table's row RKZ carries it: `closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md:87` |
| Pa | 67.55 +- 2.04 | the record's refit of the same 43 rows: `rebuild_2026_10_22/DA1_definition_audit/README.md:34` "Refit of the 43 rows: 67.55 +- 2.04" |
| P2 | **NOT GRADED** | see below |
| (information) | 72.00 +- 14.10 | lane KZD1's Gaia DR4 value, as read in RKZ2 |

## P2: what the paper's abstract states (read on the public arXiv abstract page of arXiv:1309.0809v3, 2026-12-07)

The abstract of Bovy & Rix (2013, ApJ 779, 115) does not state the vertical force. It states the surface density:
"total local surface density of \Sigma_{R_0}(Z=1.1 kpc) = 68+/-4 Msun/pc^2", of which 38 +- 4 is stars and stellar
remnants, and says the total surface density within 1.1 kpc is measured to 5 % over 4.5 to 9 kpc.

By the frozen rule (criteria section 2: "If the abstract states none, P2 is not graded") **P2 is not graded.**

Printed as **information only, with no word of its own in the lane's first line**: the same rules run on 68 +- 4, with
the surface density standing in for the force. The two differ by the radial term (zero for a flat rotation curve), so
this line shows how the words move with the error adopted, and nothing more. It is labelled I68 in the outputs.

Noted for the red-team section of the result: the paper's own stellar column, 38 +- 4, comes from a fit that includes a
dark halo (lane MWH1 classed it HALO-DEPENDENT and did not use it); MWH1's settled halo-free column is 33.06 +- 2.10.

kappa = 1/2 FITTED. Adopts nothing.
