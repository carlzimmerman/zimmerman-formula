# MBF15 departures from FROZEN_CRITERIA_LAYER_CLAIM_ADDENDUM.md

1. **No separate CANDIDATES.md.** The addendum's section L3 served as the plan; it was committed alone (0e94fa6864)
   before any script or number.
2. **Step 2 extended (extra, not a change of word).** The claim's reason for "any shape" (radial grad Xi inside) holds
   only for a sphere. The lane added a check that the conclusion holds for any shape, with a continuous tangential
   field: the normal flux and the normal acceleration both increase strictly in E_n. Two extra checks.
3. **Jump size reported at five points, not as a maximum.** The first run printed the largest |[a_n]| over the
   sourceable surface. For the wide binary it is unbounded, because the jump diverges toward the edge of the
   sourceable band (printed 3,500 to 8,600 g_ext on the grid). The table therefore gives the jump at
   cos theta = -1, -0.5, 0, +0.5, +1. No line depended on it.
4. **Two script fixes before the first complete run:**
   - numpy here has no `trapezoid`, so `trapz` is used;
   - the reporting change in item 3.
   The Lean file needed three fixes before it compiled:
   - `le_or_lt` was renamed to `le_or_gt`;
   - a `ring` after `field_simp` closed nothing and was removed;
   - the mixed-sign case of `F_strictMono` needed explicit products for nlinarith.
   No theorem statement changed.
5. **The script mutation also leaves steps 4 and 6 passing.** They do not test the acceleration law; only step 1
   does, and all four of its branches fail under the mutation.
