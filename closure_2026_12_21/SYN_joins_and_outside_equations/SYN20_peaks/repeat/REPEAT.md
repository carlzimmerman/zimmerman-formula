# Blind repeat of the peak law

Own programs, written from the definition only. The other program, its criteria and its results were not opened. kappa = 1/2 stays fitted; the two values of a0 are never pooled.

Method. E(u) by a Mellin inversion. For an axisymmetric body the extra potential is one integral over s of three moments of the density (central weight, mean R^2, mean z^2). For two balls the peaks are followed in s, the shift of the peak is included, and the integral is folded at the size where the body's peak disappears.

## Numbers
A. One mass, g_N/a0 from 1e-4 to 1e4: largest relative error 1.2e-5 (k=1), 5.0e-6 (k=0), from the end of the s range; 1.2e-9 at the one worst point (k=1) when the range is extended. E(u) at 1e-3, 1, 1e3: k=1 611.2692, 3.328020, 3.141726e-3; k=0 634.4949, 6.676915, 6.286550e-3.

B. Change of the body's own mean extra pull at r = 1 (k=1), per cent: y=1 H=1: D=10 -24.286, D=30 -4.146, D=100 -0.490; y=0.01 H=10: D=10 -23.518, D=100 -0.380.

C. log10(V/V_round) at R = 0.25, 0.5, 1, 2, 3, 5: `rp_AC.out`. D. `rp_D.out`. E. `rp_grade.out`, galaxies in `rp_E_galaxies.out`. F. `rp_Fjudge.out`.

## Checks
- Phi against a difference of U: rings on the disc (k = 1 and 0), a speck off the axis beside two balls (body's peak below 0.9 of the fold, host's peak at s < 1e5), and the body's mass with the fold moving: all agree to 7 digits or more. B unchanged at 11 digits with finer quadrature (one case).
- F: the settling rule run through the same judge() returns the record's numbers (+63.6 and +110.8 over the round relation).
- Not checked: a finer step in s for D, E and F; a second Newton field for D (the stored tables are used).

## Doubts about the definition
1. A ring of maxima has D = 0, but a speck beside it breaks the ring into one peak whose D grows in proportion to the speck's mass. So dU is of first order and does not add up over specks: strictly U has no ordinary variation there. By reasoning, not computed. Rings are left out here, as the definition says.
2. k = 0: where the centre stops being a maximum, U jumps, and the moving end of the range would add a term. It is left out (C is not touched: the disc's centre is a maximum at every s used; E's k = 0 row is). At k = 1 the term is zero.
3. UGC02953: rings refitted with 0 to 100 Msun/pc^2 and a second-difference penalty (0.03, scale 20 Msun/pc^2); gas mass 1.26 x 1.33 M_HI. UGC11914 (9.8 x) and UGC06787 (3.9 x) also carry too much gas, with rings of 5,900 and 7,300 Msun/pc^2 in the file's own fit; left as the file gives them. With the stored table for UGC02953 and UGC06787 the k = 1 rms is 0.0531 / 0.0510.
4. F: 60 table entries in 4 galaxies have no value (Newton's pull not inward); the action's table is used there, as the settling rule does.
