# STF1B departures from the frozen page (acd6bfc77d)

**D1 (before any number of the lane was computed; found by hand while writing the program).** Section 1b states the
deep-law identity for candidate L as exact ("l = eps_M r_M at every radius"). It holds to leading order only. For the law
mu = x/(1 + x), with u = r_M/r: g = a0 u (u + sqrt(u^2 + 4))/2 = a0 u (1 + u/2 + ...), g_c = g - a0 u^2 =
a0 u (1 - u/2 + ...), so r^2 g_c = a0 r_M (r - r_M/2) + ..., 4 pi G rho_c = a0 r_M / r^2 (exact to this order), and
l = eps_M g^2/(4 pi G a0 rho_c) = eps_M r_M (1 + u + ...). eps = 0.003 adds about 0.3 %. So K6 as frozen (1 % at 20 and
50 r_M, where u = 5 % and 2 %) would fail by the identity itself, not by the program. K6 is read instead as:
|l/(eps_M r_M) - 1| <= 1.5 r_M/r + 0.01 at r = 20, 50 and 200 r_M. The wording of 1b becomes "to leading order in r_M/r".
No line, word or other known answer is changed.

**D2 (operational, no line or numerics changed).** The first full run took about 5 minutes per count under the shared
machine's load, mostly in candidate L (up to 400 iterations). After nine canonical counts it was stopped (own pid) and the
two footings were run as two processes of the same program with a footing selector (`STF1B_FEET`), writing
`stf1b_canonical.out` / `stf1b_results_canonical.json` and `stf1b_alt.out` / `stf1b_results_alt.json`. The nine counts seen
in the stopped run were reproduced in the canonical process (the program is deterministic). Seen in the stopped run before
the split: candidate L did not converge in 400 iterations on the R_Lian_F_Lia rows and stayed on a THIN layer there (in-plane
l near 0.1 kpc), while on McMillan's rows it went to a thick layer (in-plane l 1.1 to 1.6 kpc). Nothing was changed for it.
