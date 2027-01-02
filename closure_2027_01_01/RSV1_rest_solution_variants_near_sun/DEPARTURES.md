# RSV1 departures

**D1 (pre-result, written with the program, before any run).** The action's exact form mu(x) = x/(1+x) - eps with no taper
turns negative flux for x below about eps = 0.003, which on ODF1's box (to 4000 kpc) happens far out, beyond the threshold
edge where the action itself lets the push go. So variant A2 is run in N4's box (outer sphere at 150 kpc, where x is still
about 0.06, well above 0.003). Inside 150 kpc the field stays above 0.08 a0 over most of the volume, where ODF1's taper is 1
and the two forms are the same; A2 against N4 shows what the taper does there.

**D2 (after the first run was started, before any variant number other than the two base values already known from
MPD2 was seen).** On the shared machine (load about 45 on 16 cores) one solve on the grid twice as fine did not finish in
14 minutes at ODF1's tolerance 1e-7 (MPD2's own f = 2 solve stopped at its cap of 400 iterations, change 3.9e-7, and
moved Phi400 by 0.15 %). The run was stopped (own pid) and restarted with tolerance 1e-5 and at most 150 iterations for
f = 2 solves only (N1, C2). f = 1 solves are unchanged. No line of the page changes.

**D3 (addendum 1, before its program was run).** The addendum's sabotage S-A1 (mass not held when a scale length changes)
cannot bite on K-A1, which sits at McMillan's own scale lengths where the rescaling factor is 1. So a second known answer is
added, K-A2: the two stellar discs' mass at (2.0, 2.0), integrated numerically, equals McMillan's within 1e-3; S-A1 must
make K-A2 fail. Written before any addendum number was seen.

**D4 (addendum 3, after its run; POST_HOC, no word turns).** Its sabotage S-C1 (the interpolation with Phi400 and v_c
swapped) printed "None" in every row, because no Phi400 equals 229; it shows that the swapped call differs from the real one,
but it is a void control, not one that bites. The word of addendum 3 does not rest on the interpolation anyway: with
n = 2 and n = 5 no scanned disc mass, up to 1.3 times McMillan's, reaches v_c(R0) = 229 (the highest is 213.0 / 212.2 /
200.2 / 199.3 canonical, see the output), so "229 not inside the scan" stands on the raw rows.

**D5 (addendum 2, after its run; information).** One layout of addendum 2 meets Phi400 and v_c(R0) on canonical and
misses only the surface-density window: b = 2, Rd1 = Rd2 = 2.0, B2 layers, s = 0.85 gives Phi400 301.8, v_c(R0) 223.8,
Sigma1.1 35.9 (window 40.3 to 53.9). By the frozen rule it does not count. It is named in RESULT.md with its cost.
