# NEON04 amendments (all after CRITERIA.md, sha256 c8a28773...; each marked)

## A0 (implementation, written before any number of the numbers script was computed)

KA7 (ii) as frozen asks the frame's spin-0 root to be recovered by setting the dust density to 1e-12 of rho_lo. That
cannot decouple the dust: with the Jeans wavenumber equal to mu_eff at any density, the dust's inertia
rho / c_s^2 = mu_eff^2 / (4 pi G) does not depend on rho, and its gravitational response to a potential does not
either. The check is run as intended instead: key off, the dust's field dropped (frame and gravity only), and the
spin-0 root at k along V compared with AEK1's c_S at C_par(k) to 1e-6. The frozen literal version is also run and
reported, labelled as such. No line or word is changed.

## A1 (POST HOC: written after the frozen part-B scan had been read)

Worry: a growth rate of order 0.3 at large omega could be the splitting of a near-double real root by rounding (about
sqrt(1e-16) |omega|), which would make the frozen NO VERDICT an artefact. `neon04_A1_precision.py` rebuilds the
dispersion matrices in mpmath at 50 digits with an exactly Hermitian structure and recomputes the roots for every row of
the graded sign (alpha > 0) with a frozen-scan N_tr between 0.05 and 1e3 (36 rows: all rho_hi rows at c1 c^2 = s^2 and
the rho_hi rows at c1 = 2 above 0.05), at the scan's maximum and at 17 + 11 neighbouring points in k and angle. Result
(`neon04_A1.out`): the 50-digit values equal the double-precision ones to the printed four digits in all 36 rows, and no
neighbouring point is higher. The growth rates are roots of the model, not rounding. No line or word changes.

## A2 (POST HOC: comparison with SLP1, asked for by the coordinating session after the frozen run)

A parallel lane, `closure_2026_11_29/SLP1_slip_keyed_dust_stiffness/` (criteria committed f62d6f0a6e; read only here),
keys the same quantity, f(gamma_rel), on AEK1's two frames, with a 1+1 (one dimension along the flow, gravity and
expansion dropped) Hessian of (delta tau, w) at AEK1's background cold density. A 1+1 reduction sees only k along the
stream. `neon04_A2_parallel.py` reruns this lane's part-B scan with the angle restricted to 0 and 180 degrees (same
cells, both frozen densities, alpha > 0 at the governing m, key on and off). Result (`neon04_A2.out`): N_tr between
7e-12 and 6e-11 in every row (numerical zero), key on or off, at both densities. So the two lanes agree along the
stream, and every growth rate above 1e-6 in this lane's frozen scan lies at oblique k (maxima between 60 and 130
degrees: 63-114 for the keyed rows at rho_hi). Reported only;
no word changes.

## A3 (implementation disclosure, noticed after the numbers)

The reported forest-strength rows (`alpha>0_forest_m`, m_F = 2.36 / 2.85) were scanned at c1 c^2 = s^2 only, not at
both c1 values. Their HEALTH FAILS (two-stream) is therefore at the unfavourable c1 and is not comparable with the graded
reading, which takes the smaller of the two c1 values. They enter no word. Also, KA7's frozen literal version (dust kept
at 1e-12 of rho_lo) recovered the frame's root to 8.9e-15 at the test point: the dust does not decouple in principle (A0),
but its gravitational shift of that root is negligible there.
