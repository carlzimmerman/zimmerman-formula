# Blind second program: bend of a thin disc in an outside pull (AQUAL, mu = x/(1+x))

Units R_d, a0. Code: fem.py (solver), t1.py (first trials), table.py / table_L4.py (tables), checks.py, full.py, sound.py.

## Equations as coded
- Biquadratic (Q2) finite elements in (R,z), weight 2 pi R, sinh-stretched grid; midplane cell about h/8 (base 90 x 80 cells, box 1000).
- Background: damped Newton on the energy  Int[ g^2/2 - g + ln(1+g) + 4 pi q rho phi ], potential of the enclosed-mass sphere on the box edge.
- Linear: div[ mu (1 + L n n).grad phi1 ] = 4 pi q rho1, L = 1/(1+g), phi1 = 0 on z = 0 (odd). Push: phi1 = -C z on the box edge, then divided by its own mass-weighted mean pull.
- Lift: rho1 = -Z(R) d rho/dz, integrated by parts, so source vector and ring-force vector are the same b_i = Int B_i rho d psi/dz. K = 4 pi q b^T H^-1 b (symmetric by construction).
- Ring acceleration: a(R) = Int K(R,R')[Z(R') - Z(R)]; the self term is taken from the response to a uniform lift, so a uniform lift costs nothing by construction.
- Bend: Galerkin, mass-weighted, S c = Int m (push - 1) B_i. Z = 20 cubic-spline intervals on [0,12], constant beyond 12, shifted to Z(0) = 0. The only regularisation is that cut-off; Rb = 6, 8, 10, 12, 14 and 8 to 32 intervals were tried.
- B: as specified (2001 x-values, 4000 y-values).

## Tables (a), (b), (c), base grid. ampl = far slope C for unit mean push. Rb8/Rb14 = B with the cut-off at 8 / 14
Columns of push and Z: R = 0, 1, 2, 3, 5, 8. Z is Z(R)/g_e with Z(0)=0.
q 0.3 h 0.1 ampl 0.7503 push [1.3279 1.1341 0.9417 0.8212 0.7331 0.732 ] Z [  0.      -0.3215  -1.2898  -3.0075  -9.0579 -25.3752] B -0.15404 sym 1e-15 unif 4e-14 Rb8 -0.15395 Rb14 -0.15403
q 1 h 0.1 ampl 0.7504 push [1.2688 1.1177 0.9578 0.8467 0.7568 0.7487] Z [  0.      -0.1258  -0.5356  -1.3161  -4.2509 -12.5591] B -0.06877 sym 4e-15 unif 6e-14 Rb8 -0.06873 Rb14 -0.06877
q 3 h 0.1 ampl 0.7506 push [1.1955 1.0945 0.9769 0.8814 0.791  0.7735] Z [ 0.     -0.0422 -0.1972 -0.5281 -1.9141 -6.1668] B -0.02862 sym 8e-16 unif 2e-14 Rb8 -0.02860 Rb14 -0.02862
q 10 h 0.1 ampl 0.751 push [1.1109 1.0614 0.9959 0.9277 0.8443 0.8144] Z [ 0.     -0.0087 -0.0473 -0.1467 -0.6561 -2.4869] B -0.00862 sym 1e-15 unif 3e-14 Rb8 -0.00861 Rb14 -0.00862
q 30 h 0.1 ampl 0.7518 push [1.0536 1.0331 1.0037 0.9648 0.9007 0.8636] Z [ 0.     -0.0015 -0.009  -0.0326 -0.1892 -0.9008] B -0.00219 sym 2e-15 unif 3e-14 Rb8 -0.00218 Rb14 -0.00218
q 0.3 h 0.2 ampl 0.7503 push [1.329  1.1243 0.945  0.8328 0.7444 0.736 ] Z [  0.      -0.3803  -1.4037  -3.1551  -9.2175 -25.4748] B -0.15982 sym 2e-15 unif 3e-14 Rb8 -0.15974 Rb14 -0.15982
q 1 h 0.2 ampl 0.7504 push [1.2743 1.1094 0.9589 0.8559 0.7667 0.7523] Z [  0.      -0.1533  -0.591   -1.3904  -4.3351 -12.6152] B -0.07173 sym 1e-15 unif 1e-14 Rb8 -0.07169 Rb14 -0.07173
q 3 h 0.2 ampl 0.7506 push [1.2037 1.0884 0.9759 0.8873 0.7991 0.7765] Z [ 0.     -0.0537 -0.2223 -0.5637 -1.9576 -6.1981] B -0.03007 sym 9e-16 unif 2e-14 Rb8 -0.03005 Rb14 -0.03007
q 10 h 0.2 ampl 0.751 push [1.1185 1.0584 0.9938 0.9301 0.8498 0.8167] Z [ 0.     -0.0119 -0.0549 -0.1589 -0.6735 -2.5009] B -0.00913 sym 3e-15 unif 9e-15 Rb8 -0.00912 Rb14 -0.00913
q 30 h 0.2 ampl 0.7518 push [1.0581 1.0321 1.0022 0.9652 0.9038 0.8651] Z [ 0.     -0.0021 -0.0107 -0.0358 -0.1949 -0.9062] B -0.00232 sym 1e-15 unif 3e-14 Rb8 -0.00232 Rb14 -0.00232
q 0.3 h 0.3 ampl 0.7503 push [1.3177 1.1168 0.9483 0.8428 0.7546 0.7402] Z [  0.      -0.4374  -1.5166  -3.3046  -9.3884 -25.5974] B -0.16576 sym 2e-15 unif 1e-14 Rb8 -0.16568 Rb14 -0.16576
q 1 h 0.3 ampl 0.7504 push [1.2681 1.1031 0.9604 0.8637 0.7757 0.756 ] Z [  0.      -0.1802  -0.6465  -1.4663  -4.4255 -12.6837] B -0.07479 sym 3e-15 unif 1e-14 Rb8 -0.07475 Rb14 -0.07479
q 3 h 0.3 ampl 0.7506 push [1.2028 1.0839 0.9756 0.8924 0.8064 0.7797] Z [ 0.     -0.0654 -0.2479 -0.6006 -2.0048 -6.2365] B -0.03159 sym 6e-16 unif 2e-14 Rb8 -0.03157 Rb14 -0.03159
q 10 h 0.3 ampl 0.751 push [1.1209 1.0562 0.9923 0.9322 0.8547 0.819 ] Z [ 0.     -0.0152 -0.0631 -0.172  -0.6928 -2.5184] B -0.00968 sym 2e-15 unif 1e-14 Rb8 -0.00967 Rb14 -0.00968
q 30 h 0.3 ampl 0.7518 push [1.0604 1.0314 1.0009 0.9656 0.9065 0.8666] Z [ 0.     -0.0028 -0.0127 -0.0393 -0.2013 -0.9131] B -0.00248 sym 3e-15 unif 1e-14 Rb8 -0.00247 Rb14 -0.00248

## Check 4: finer grid (140 x 125), box 100, box 10000 (rel = change against base)
fine 0.3 0.1 B -0.15411 rel 4.9e-04
fine 1 0.1 B -0.06879 rel 2.7e-04
fine 3 0.1 B -0.02863 rel 1.0e-04
fine 10 0.1 B -0.00862 rel 1.4e-05
fine 30 0.1 B -0.00219 rel -3.3e-06
fine 0.3 0.2 B -0.15988 rel 3.9e-04
fine 1 0.2 B -0.07175 rel 2.3e-04
fine 3 0.2 B -0.03008 rel 9.9e-05
fine 10 0.2 B -0.00913 rel 1.8e-05
fine 30 0.2 B -0.00232 rel -6.4e-07
fine 0.3 0.3 B -0.16581 rel 3.1e-04
fine 1 0.3 B -0.07481 rel 1.9e-04
fine 3 0.3 B -0.03160 rel 8.4e-05
fine 10 0.3 B -0.00968 rel 1.8e-05
fine 30 0.3 B -0.00248 rel 6.4e-07
L100 0.3 0.1 B -0.15418 rel 9.6e-04
L100 1 0.1 B -0.06883 rel 8.9e-04
L100 3 0.1 B -0.02865 rel 8.5e-04
L100 10 0.1 B -0.00863 rel 8.6e-04
L100 30 0.1 B -0.00219 rel 8.7e-04
L100 0.3 0.2 B -0.15998 rel 9.8e-04
L100 1 0.2 B -0.07180 rel 9.2e-04
L100 3 0.2 B -0.03010 rel 8.8e-04
L100 10 0.2 B -0.00914 rel 8.7e-04
L100 30 0.2 B -0.00233 rel 8.7e-04
L100 0.3 0.3 B -0.16592 rel 1.0e-03
L100 1 0.3 B -0.07486 rel 9.5e-04
L100 3 0.3 B -0.03162 rel 9.1e-04
L100 10 0.3 B -0.00969 rel 8.9e-04
L100 30 0.3 B -0.00248 rel 8.8e-04
L10000 0.3 0.1 B -0.15404 rel 2.5e-05
L10000 1 0.1 B -0.06877 rel 2.6e-05
L10000 3 0.1 B -0.02863 rel 2.4e-05
L10000 10 0.1 B -0.00862 rel 1.5e-05
L10000 30 0.1 B -0.00219 rel 9.2e-06
L10000 0.3 0.2 B -0.15982 rel 7.1e-06
L10000 1 0.2 B -0.07173 rel 1.4e-05
L10000 3 0.2 B -0.03008 rel 1.7e-05
L10000 10 0.2 B -0.00913 rel 1.2e-05
L10000 30 0.2 B -0.00232 rel 9.2e-06
L10000 0.3 0.3 B -0.16576 rel 3.3e-07
L10000 1 0.3 B -0.07479 rel 8.0e-06
L10000 3 0.3 B -0.03159 rel 1.2e-05
L10000 10 0.3 B -0.00968 rel 9.6e-06
L10000 30 0.3 B -0.00248 rel 8.1e-06

## Check 1, 2 and first trials (q=3, h=0.2), from t1.py (raw run): Newton push 1.00000 at all R, B = 4e-16; asymmetry <= 5e-15, uniform lift <= 1e-13
Cut-off/knots, B: (6,10) -0.02990; (8,13) -0.03005; (8,26) -0.03005; (10,8) -0.03007; (10,32) -0.03007; (12,20) -0.03007; (14,24) -0.03007

## Check 3 (sphere against 1-D ODE) and an extra check of the Newtonian lift response against a Hankel transform
sphere q 0.3 bvp ok True ampl FEM 0.75019 ODE 0.75021 
  r    [ 0.25  0.5   1.    2.    3.    5.    8.   15.  ] 
  FEM  [1.55846 1.27888 1.06172 0.90436 0.84134 0.79283 0.77203 0.7604 ] 
  ODE  [1.55847 1.27886 1.0617  0.90434 0.84132 0.79281 0.77202 0.76039] max rel 2.1e-05
sphere q 3 bvp ok True ampl FEM 0.75057 ODE 0.75065 
  r    [ 0.25  0.5   1.    2.    3.    5.    8.   15.  ] 
  FEM  [1.35597 1.20076 1.061   0.93952 0.88147 0.82823 0.7988  0.77679] 
  ODE  [1.35599 1.20076 1.061   0.93952 0.88146 0.82822 0.79879 0.77679] max rel 1.5e-05
sphere q 30 bvp ok True ampl FEM 0.75178 ODE 0.75202 
  r    [ 0.25  0.5   1.    2.    3.    5.    8.   15.  ] 
  FEM  [1.10787 1.07376 1.03496 0.98658 0.95193 0.90414 0.86322 0.82035] 
  ODE  [1.10788 1.07376 1.03496 0.98658 0.95193 0.90414 0.86322 0.82035] max rel 5.1e-06
Newton response h 0.1 Z^T S Z  FEM 1.332886  Hankel 1.332952
Newton response h 0.3 Z^T S Z  FEM 1.105659  Hankel 1.106044

real	0m42.381s
user	0m14.052s
sys	0m1.896s

## Check 5: full nonlinear, both signs of z, box 2e4 (last line 2e5). Also with the disc bent by the linear solution
linear [1.2037 1.0884 0.9759 0.8873 0.7991 0.7765]
ge 0.02 flat it 6 mass 1.000000 mean/ge 0.99998 ring/ge [1.2072 1.0893 0.9758 0.8862 0.7967 0.7724] ring/mean [1.2072 1.0894 0.9758 0.8862 0.7967 0.7724] t 6
ge 0.02 bent by +Z_lin*ge it 6 mass 1.000000 mean/ge 0.99998 ring/ge [1.0008 1.001  0.9999 0.999  0.9975 0.9949] ring/mean [1.0008 1.001  0.9999 0.999  0.9976 0.995 ] t 6
ge 0.02 bent by -Z_lin*ge it 6 mass 1.000000 mean/ge 0.99998 ring/ge [1.4137 1.1777 0.9517 0.7734 0.5958 0.5499] ring/mean [1.4137 1.1777 0.9517 0.7734 0.5958 0.5499] t 7
ge 0.005 flat it 6 mass 1.000000 mean/ge 0.99998 ring/ge [1.2056 1.0885 0.9759 0.8871 0.7986 0.7755] ring/mean [1.2057 1.0886 0.9759 0.8871 0.7986 0.7755] t 7
ge 0.005 bent by +Z_lin*ge it 6 mass 1.000000 mean/ge 0.99998 ring/ge [0.9992 1.0001 1.     1.     0.9999 0.9992] ring/mean [0.9992 1.0001 1.     1.     0.9999 0.9992] t 8
ge 0.005 bent by -Z_lin*ge it 6 mass 1.000000 mean/ge 0.99997 ring/ge [1.4121 1.177  0.9519 0.7743 0.5974 0.5518] ring/mean [1.4121 1.177  0.9519 0.7743 0.5974 0.5519] t 9
L=2e5 flat 5 0.9999834219228939 [1.2076 1.0893 0.9758 0.8863 0.7967 0.7724]

real	1m0.649s
user	0m23.873s
sys	0m1.113s

## Information only: adding the radial momentum flux of star motions (not in the wanted equation)
q 0.3 h 0.1 B0 -0.15404 s_z/s_R=1.0 B -0.16183 (neg. modes 1) s_z/s_R=0.6 B -0.17909 (neg. modes 2)
q 3 h 0.1 B0 -0.02862 s_z/s_R=1.0 B -0.03004 (neg. modes 1) s_z/s_R=0.6 B -0.03318 (neg. modes 2)
q 30 h 0.1 B0 -0.00219 s_z/s_R=1.0 B -0.00228 (neg. modes 1) s_z/s_R=0.6 B -0.00249 (neg. modes 2)
q 0.3 h 0.2 B0 -0.15982 s_z/s_R=1.0 B -0.18009 (neg. modes 3) s_z/s_R=0.6 B -0.26140 (neg. modes 11)
q 3 h 0.2 B0 -0.03007 s_z/s_R=1.0 B -0.03381 (neg. modes 3) s_z/s_R=0.6 B -0.46670 (neg. modes 11)
q 30 h 0.2 B0 -0.00232 s_z/s_R=1.0 B -0.00257 (neg. modes 4) s_z/s_R=0.6 B -0.00323 (neg. modes 12)
q 0.3 h 0.3 B0 -0.16576 s_z/s_R=1.0 B -0.20423 (neg. modes 9) s_z/s_R=0.6 B -0.40433 (neg. modes 15)
q 3 h 0.3 B0 -0.03159 s_z/s_R=1.0 B -0.03892 (neg. modes 9) s_z/s_R=0.6 B -0.08868 (neg. modes 15)
q 30 h 0.3 B0 -0.00248 s_z/s_R=1.0 B -0.00300 (neg. modes 9) s_z/s_R=0.6 B -0.01316 (neg. modes 15)

## What failed or needed fixing
- checks.py: my first sphere comparison was off by a constant factor (4 to 11 per cent) because my mean over the sphere used r^2 e^-r instead of r e^-r. Weight corrected; the profiles already agreed up to that constant.
- Box 10000: two of the first runs stalled in the line search on energy round-off ("NOT CONVERGED"). Tolerance 1e-12 -> 1e-10; the whole box-10000 set was rerun, all converged; base values came out identical.
- table_first.out stops where I ended it to make that change.
- Checks 2a/2b hold by construction, so they are not independent evidence; the Hankel and bent-disc checks are.
- Z(R) beyond about R = 8 depends on the cut-off; B does not (<= 0.2 per cent from 8 to 14, 0.6 per cent at 6).
- numpy matmul on this Mac raises spurious floating flags; silenced, and results asserted finite.

## Doubts about the set-up
See "Information only" above and the final message: star motions in the plane soften the disc; the bend is not small at low q; time to settle is not modelled.

Wall time: about 6 s per case, about 11 minutes of runs in all.
