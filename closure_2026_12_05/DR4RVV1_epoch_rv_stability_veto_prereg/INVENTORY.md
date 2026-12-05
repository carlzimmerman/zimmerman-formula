# DR4RVV1 inventory: who in the registered sample can have DR4 epoch radial velocities (on-disk columns only)

POST HOC framing applies to the pair velocities (known); the RV selection is prospective. The registered Gaia DR4
wide-binary label stays UNDECIDED on both footings whatever this lane reads. kappa = 1/2 and 5.41 FITTED. Footings never
pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. **No epoch-RV value exists on disk; none was looked for.**

Source: the registered CSV (7,416 pairs, 14,832 stars) joined to `dr4_extract/stage_A.npz` (read only). Columns used:
phot_g_mean_mag, bp_rp, radial_velocity (presence only), radial_velocity_error, ruwe. G_RVS is NOT on disk; it is
estimated as G - clip(0.6 bp_rp + 0.1, 0, 1.6) (PROVISIONAL colour term). Epoch RVs are taken to exist only where the
combined DR4 RV exists and G_RVS_est < 14 (the decision file's quoted known issue: about 40 M sources, G_RVS < 14).

| quantity | count |
|---|---|
| stars with a combined DR4 radial_velocity | 11,917 of 14,832 |
| stars with G_RVS_est < 14 | 10,090 |
| stars eligible (both) | 9,949 |
| pairs with both stars eligible | 3,361 |
| pairs with one star eligible | 3,227 |
| pairs with neither | 828 |
| fainter-star G, quartiles: all pairs / both-eligible pairs | 14.24, 15.59, 16.39 / 12.78, 14.06, 14.91 |
| median M1 + M2 (catalogue): all / both-eligible | 1.254 / 1.532 Msun |
| combined radial_velocity_error of eligible stars, 10/50/90 % | 0.18 / 0.58 / 2.77 km/s |
| sample stars in nss_multiplicity (diagnostic table) / of them eligible | 225 / 146 |

So at most about 3,361 pairs (45 %) can be RV-tested on both stars, and they are brighter and heavier than the sample
(the record's excess sits in the light mass half, DR4TIA1). Nothing else about epoch RVs (transit counts, epoch errors,
validity flags, the product's table names) is on disk; those are UNVERIFIED claims from pasted text.
