# ICD1 amendments (written as they were made; FROZEN_CRITERIA.md is unchanged, see FROZEN_CRITERIA.sha256)

All three were made after running the known-answer checks and BEFORE any model was computed against any kinematic data.

**A1 (gas representation; KA1-gas failed).** The frozen Gaussian expansion of the gas fails KA1: IC 1613's HI surface
density has a central hole (zero at R = 0, peak at 0.7 kpc), which a sum of non-negative centred Gaussians cannot build;
the enclosed-mass curve misses by 181 % (limit 3 %). Gas is instead a set of 300 mass-conserving rings (masses from the
map's cumulative mass curve) with a Gaussian vertical spread h = q_gas x R_half,gas (7-node Gauss-Hermite), fields from
the exact ring elliptic-integral formulas (softening a quarter ring spacing), checked against direct point summation
(1e-6) and, razor-thin, against Freeman's exponential disc (1.5 %; limit 3 %). q_gas keeps its frozen role (thickness
0.15 primary, 0.45 bracket). NGC 6822's exponential gas uses the same rings.

**A2 (KA6 failed by 0.07 %).** The frozen KA6 (cold disc q = 0.05, Newton, i 60: major-axis V_rms within 5 % of
V_c sin i) gives 5.07 %. At q = 0.05 the disc is not cold enough for that limit: its own midplane pressure (asymmetric
drift, V_rms^2 = sin^2 i (V_c^2 - 3 sigma_R^2) + cos^2 i sigma_z^2 for an exponential layer) is a ~5 % effect. Replaced by
two checks: (a) the JAM projection against the thin-disc expectation built from the same model's own midplane
<v_phi^2> and sigma_z^2 (1.1 %; limit 3 %); (b) the same disc at q = 0.02 against V_c sin i (2.0 %; limit 5 %).
Under the frozen rule (KA6 and KA1-gas failing) every word is NO VERDICT; RESULT.md reads the words under A1 + A2 and
says so.

**A3 (MGE size).** The frozen "18-24 components" fails KA1 for NGC 6822's Sersic n 0.73 (12.7 % at 4 r_h with 24
components); 36 components (0.003-6 r_h) pass all four profiles to < 1e-5. Used for every object.

Implementation notes (not amendments): Model B ignores the satellites' tidal cut (all data lie well inside r_J of 9-16
kpc); the JAM grid is 170 x 170 on asinh-spaced R and z, line-of-sight integrals on 1601 asinh-spaced points.
