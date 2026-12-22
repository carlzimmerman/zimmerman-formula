# Blind repeat of the size-by-size filtered law (blind.py, tables in blind.out)
Units G = a0 = 1. Written without opening any other program or result for this calculation.
Method
- nu: exact Mellin inversion. E = x^p gives extra = H(p) g^p with H in closed form (2F1); no fit, no smoothing.
- mu: Q(x) = x mu = x^2/(b(ln x)+x), ln b a cubic spline, Gauss-Newton on the point-mass law (real-space l=1 heat kernel).
- 2D: curl-free part of P_l F = -sqrt2 l^2 grad div (F smoothed over l), Gauss-Legendre panels with Bessel kernels.
- Sign: with the filter as defined, P_l g_N = +4 pi sqrt2 l^2 grad(rho_l) (inward); the brief's hint has a minus. Size is the same.
Numbers (see blind.out for all)
- E -> 0.770911 sqrt(x) (weak), 0.707107 = 1/sqrt2 (strong). mu -> about 1.668 x (weak), 1 - 0.707/x (strong).
- Disc, balls, force: tables in blind.out; force ratio is 1 to about 2e-4 (Newton's own share is 1 to 2e-4 of it).
Checks
- nu returns the point-mass law to 3e-7 of the extra pull in real space (9e-9 on the finer mesh).
- mu returns it to 2e-8; two knot spacings agree to 1e-5 in mu. x mu rises everywhere on ln x = -12..12.
- 2D code, one ball: 0.6 to 3.4e-4 (softening and size cuts included). E(x) = x returns the disc's g_N to 3.4e-4 or better.
- Coarse against fine (panels, size step 0.2 against 0.1): disc 1e-5 dex, balls 0.001 per cent points, forces 3e-4.
Accuracy: E/simple 1e-6; mu 1e-5; disc about 1e-4 dex; balls about 0.001 points; forces about 2e-4.
Went wrong on the way, repaired: one mu mesh (step 0.06) was misaligned and did not converge (replaced by 0.05);
the first force run also removed the pull of the other body alone, not only the self pull (fixed; the two forces then balance).
Not tested: size cut-offs were not varied for balls and forces; nothing here says whether the law is right.
