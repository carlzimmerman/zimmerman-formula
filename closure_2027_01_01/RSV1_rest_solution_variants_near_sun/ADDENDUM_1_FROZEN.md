# RSV1 addendum 1 (frozen, committed alone before its program is run): a search for a star-and-gas layout, inside published ranges, that brings Phi400 to the measurement while the rotation speed at the Sun is kept

2027-01-01. Written while the frozen pass was running and before any of its variant numbers was seen (only the two base
values known from MPD2). Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* FITTED; footings
never pooled. Cold dark energy, never a particle.

## Why

The page's section 0 declared the estimate that near the plane the law multiplies the vertical pull by about 1/mu(|g|/a0),
with |g| mostly the radial pull, which the rotation speed fixes. The action fixes mu (page section 2). So if anything inside
the action's own reading brings Phi400 down while the rotation speed stays, it is a layout of the ordinary matter that has
less mass within a few hundred pc of the plane at the Sun but the same pull inward there: longer layers in height, shorter
discs in radius (mass moved inward, not lost), within published ranges. This addendum searches that, with the action as on
record (AQUAL, mu = x/(1+x) - 0.003, ODF1's solver, f = 1, 4000 kpc).

## The search (frozen)

McMillan 2017's row with: thin-disc scale length Rd1 in {2.5, 2.3, 2.15, 2.0} kpc and thick-disc Rd2 in {3.02, 2.5, 2.0} kpc,
each disc's total mass held (Sigma0 scaled by (Rd_old/Rd)^2); layers either McMillan's (0.30, 0.90, HI 0.085, H2 0.045) or
the page's B2 (0.35, 1.08, 0.15, 0.08); both stellar discs' masses times s in {0.85, 1.0, 1.15}; bulge and gas surface
densities unchanged. 4 x 3 x 2 x 3 = 72 layouts per footing.

Published ranges used: thin Rd 2.6 +- 0.5 (Bland-Hawthorn and Gerhard 2016) and 2.15 +- 0.14 (Bovy and Rix 2013); thick Rd
2.0 +- 0.2 (BHG 2016); heights as on the page; stellar disc mass within about 15 % of McMillan's.

For each: Phi400; the rotation speed from the solved field, v_c(R) = sqrt(-R g_R(R, 0)) at R0 (and at 5, 12, 16 kpc printed);
the baryon surface density within |z| < 1.1 kpc at R0.

## Words (per footing)

- **WORKING LAYOUT FOUND** if a layout gives Phi400 <= 313.8 (W-A + 2 sigma) AND v_c(R0) in 222 to 240 km/s (Eilers et
  al. 2019's 229 and McMillan's 233, with 3 % systematics) AND the baryon surface density within 1.1 kpc in 40.3 to 53.9
  Msun/pc^2 (McKee et al. 2015, 47.1 +- 3.4, 2 sigma). It is named with its numbers and its cost (which parameter sits
  where in its range).
- **ONLY W-B** if the same holds with W-B's line (335.3) but not W-A's.
- **NONE INSIDE THE RANGES** otherwise; then the layout with the lowest Phi400 among those keeping v_c(R0) is printed with
  how far Phi400 still is from 313.8.

Printed as information: the same layouts' Newton Phi400 (footing-free), and v_c at 5, 12, 16 kpc against Eilers et al.
2019 (about 226, 221, 212 km/s; a layout that keeps R0 but spoils the rest is named so).

## Known answer and sabotage

- K-A1: the layout harness at (2.5, 3.02, McMillan layers, s = 1) reproduces the base Phi400 460.0 / 482.9 within 0.2 % and
  v_c(R0) of the base solve to 1e-9 (same code path).
- S-A1: mass held wrongly (Sigma0 not rescaled with Rd) in the harness must make K-A1 fail at (2.0, 2.0); printed.

Program: `rsv1_addendum1.py`, output `rsv1_addendum1.out`, `rsv1_addendum1.json`.
