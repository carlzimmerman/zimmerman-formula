# GLOBAL-076, push scale as an integrable function of the vacuum: DEAD

Done in full, the condition is an identity and holds for every a0(rho_DE); done in part, it never picks a multiple.

**The chain.** Take ordinary mass M inside a horizon of radius R = c/H_L(rho), rho = rho_DE, with a0 = a0(rho). By the law, the energy of bringing the mass in is

    F(M, rho) = - (1/(4 pi G)) Int 4 pi r^2 dr  Int_0^(g_N) g(x; a0) dx,   r from the body to R

Work of adding mass: mu = dF/dM. Work of stretching the vacuum: X = dF/drho. The condition is d(mu)/d(rho) = d(X)/dM.

**Is it an identity?** Yes. X has two parts, the step of the horizon and the change of a0 everywhere inside:

    X = - R^2 (dR/drho) Int_0^(g_N(R)) g dx / G  -  (da0/drho) Int r^2 dr Int_0^(g_N) (dg/da0) dx / G

With both, mixed derivatives of one function F are compared, and they always agree. The horizon term is not conservative by itself, as the row says, but the second part makes up for it exactly. Worked as four separate legs round a loop, the net work is zero to rounding for a0 = 0.1, 0.5, 1 and 5 c sqrt(G rho), and also for the senseless a0 = rho^2 (GLOBAL-076.out). So the condition tests nothing.

The place of the horizon with the mass counted in, f(r; M, rho) = 0, behaves the same way: it defines r(M, rho) for any a0(rho), and df = 0 along it is again an identity.

**Second reading: only the horizon's step counts as vacuum work.** The mismatch is then

    (da0/drho) x d2F/(dM da0) = 0

The second factor is not zero, so da0/drho = 0. The push scale would not follow the vacuum at all. This is the one non-trivial answer, and it is the opposite of what the row wants. In the program only a constant a0 passes.

**Third reading: plain pressure work, rho c^2 dV, on the horizon's volume.** For weak pulls d(mu)/d(rho) goes as M^(1/2) and dV/dM as M^(-1/2), apart from logarithms. They cannot cancel for all M, whatever a0 is.

**The scaling argument.** With G, c and rho alone, a0 = k c sqrt(G rho), so d ln a0/d ln rho = 1/2 for every k. An equation linear in a0, such as a0' = a0/(2 rho), is solved by every k, and "bounded" removes none of them. Only a relation non-linear in k could choose, and none of the three readings gives one that holds.

**The added constant.** It shifts F by a function of rho alone, which drops out of the mixed derivatives. So it is not forbidden either.

**Varying rho_DE.** In the action Lambda is a constant, not a state variable. The loop cannot be walked in this theory.

**What carries the row:** the hope that a consistency test of a conservative system says more than that the system is conservative.
