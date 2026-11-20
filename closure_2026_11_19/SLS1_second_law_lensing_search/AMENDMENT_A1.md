# SLS1 AMENDMENT A1 (2026-11-19, after sls1_nb.py, before any lensing amplitude or neighbour cell value)

Seen: `sls1_nb.out` and a table of excess pairs by separation and neighbour mass (printed to the terminal, not kept).
Around host-free lenses the catalogue shows a DEFICIT of baryons relative to the background, not an excess:
per lens -2.5e11 / -2.0e11 Msun (late / early, W 230), growing with separation (mostly 0.6 to 3 Mpc, every neighbour
mass class); early types have a small positive excess inside 0.6 Mpc (+0.2 pairs). KA4 (background-only) is near zero.
Not anticipated by the criteria, which wrote of "excess" mass. Forced changes, no threshold or label changed:
1. Bracket (b): the mean Newtonian field g_N = G (M_b,lens + M_nb,3D(<r)) / r^2 can be negative (a net under-density);
   the law is applied sign-symmetrically, g = sign(g_N) law(|g_N|) (the law acts on the field along its own direction).
   No clipping. The cylinder variant (c = 1) is still reported as an edge.
2. "Excess" in the criteria means signed excess (real minus background); f_c may be negative. A negative f_c means the
   catalogued baryons, under the law, move the model away from the data; the label rule is unchanged (f_c < 0.2 ->
   DOES NOT CARRY IT, subject to the NO POWER rule).
3. The flux-limit correction factors multiply the signed term as frozen.
Interpretation noted, not graded: the host-free veto (no galaxy >= 0.3 dex heavier within R_h and |dchi| < 230 Mpc)
selects sight-lines poor in massive galaxies along a 460 Mpc cylinder, so most of the deficit is line-of-sight
selection, which still changes the lensing mass in front of the sources.
