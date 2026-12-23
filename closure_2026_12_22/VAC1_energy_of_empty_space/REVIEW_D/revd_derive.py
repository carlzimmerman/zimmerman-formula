#!/usr/bin/env python3
"""Review D: limits of the action (QX17 (A), QX17D) derived by hand + sympy, compared with IND.lean's fields. K = 4 pi G, c = 1 unless said.
MUTATE=1 turns the sign of the clock's restoring term in the Euler equation; check L2 must fail (exit 1)."""
import os, sys
import sympy as sp
MUT = os.environ.get("MUTATE") == "1"
ok = True
def chk(n, e, note=""):
    global ok
    r = sp.simplify(e); g = r == 0; ok &= g; print(("PASS " if g else "FAIL ") + n + ("" if g else f"  residual {r}") + (": " + note if note else ""))
t, x, eps = sp.symbols('t x epsilon'); K, mu, a0, L, s, d = sp.symbols('K mu a0 L s d', positive=True); Q = sp.Symbol('Q', positive=True)
# --- even space: pressure function p(Q) = mu^2 (Q-1)^2/(2K)
LK = mu**2*(Q-1)**2/(2*K); n = sp.diff(LK, Q); rho = sp.expand(Q*n - LK)
chk("B1 charge", n - mu**2*(Q-1)/K); chk("B2 rhoQ", rho - mu**2*(Q**2-1)/(2*K)); chk("B3 pQ", LK - mu**2*(Q-1)**2/(2*K))
chk("B4 rho+p = Q x charge (NOT charge)", rho + LK - Q*n)
# --- law: K W, its slope, Legendre
W = a0**2*(-s/a0 - sp.log(1 - s/a0)); chk("W1 (K W)' = s/(1-s/a0)", sp.diff(W, s) - s/(1 - s/a0))
print("     K W at small pull:", sp.series(W, s, 0, 4), " -> quadratic part has no a0")
# space trace/3 of T^W + stiffness part (A = 0, even): -W + |P| W'/3 + gamma(-F + Pi F')
print("     pLaw: -KW + q resp(q)/3 + L^2 (d Fs' - Fs): term by term as QX17 E4 with 2F h -> Pi F' h (QX17D); the piece P.DF'/3 is left out (zero in even space)")
# --- linear ripple: metric -(1+2 eps Phi)dt^2 + a^2(1-2 eps Psi)dx^2 (3 space dims in the volume), clock tau = T(t) + eps pi(t,x), P_x = eps p
a = sp.Function('a')(t); T = sp.Function('T')(t); Ph, Ps, pi_, p = [sp.Function(f)(t, x) for f in ('Phi', 'Psi', 'pi', 'p')]
w = sp.Function('w', positive=True)(t)            # w = T' > 0, the even clock rate Q
def pos(e): return sp.simplify(e.subs(sp.diff(T, t), w).doit())
o1 = lambda e: pos(sp.diff(e, eps).subs(eps, 0).doit())
gtt, gxx = -(1+2*eps*Ph), a**2*(1-2*eps*Ps); tau = T + eps*pi_
Qf = sp.sqrt(-(sp.diff(tau, t)**2/gtt + sp.diff(tau, x)**2/gxx)); nt, nx = -sp.diff(tau, t)/Qf, -sp.diff(tau, x)/Qf; Nt, Nx = nt/gtt, nx/gxx
l = sp.log(Qf); ndl = Nt*sp.diff(l, t) + Nx*sp.diff(l, x); Ax = -(sp.diff(l, x) + nx*ndl); Qb = w
v_low = o1(nx)                                   # n_x = a v
A1 = o1(Ax)
sg = -1 if MUT else 1
chk("L2 Euler: (a v)' = -Phi_x + A_x, A_x = -c^2 d_x(th) (exact in Q)", sp.diff(v_low, t) + sp.diff(Ph, x) - sg*A1)
rt = sp.sqrt(-gtt)*a**3*(1-3*eps*Ps); Px = eps*p
divP = sp.diff(a*(1-eps*Ps)*Px, x)/a**3         # leaf divergence, first order: p_x/a^2
rQ = divP/Qf + mu**2*(Qf-1)/K; lam = -ndl
lamterm = lambda b: (b/w**2)*sp.diff(p, x)/a**2*(-1)
cons = sp.diff(rt*Nt*rQ, t) + sp.diff(rt*(Nx*rQ - lam*Px/gxx/Qf), x)
c1 = o1(cons); nb = mu**2*(Qb-1)/K
th = sp.Function('th')(t, x)
# IND: charge contrast obeys dn' = -v_x/a, and K n dn = mu^2 Q^2 th + div P
delta = o1(rQ)/nb
full = sp.simplify(c1/a**3 - (nb*sp.diff(delta, t) + nb*sp.diff(v_low, x)/a**2 - 3*nb*sp.diff(Ps, t)))
bg = sp.solve(sp.diff(a**3*(w-1), t), sp.diff(w, t))[0]
r = sp.factor(sp.simplify(full.subs(sp.diff(w, t), bg)))
chk("L1 continuity: dn' = -v_x/a + 3 Psi' - 3H(Q-1)/Q^2 (div P)/n (last term absent in IND)", r - (-lamterm(bg)))
dl = o1(l); chk("L4 K d(rho_Q) = mu^2 Q dlnQ + (div K P)/Q", o1(rQ)*K - (sp.diff(p, x)/a**2*K/Qb + mu**2*Qb*dl))
print("     IND has mu^2 Q^2 th + div(K P): that is K times the ENERGY ripple, Q times the charge ripple. IND couples it to `charge*dn` and moves dn as a charge.")
th_, kk, nn, pp = sp.symbols('th k n p', positive=True)
sol = sp.solve([pp - kk*th_, nn - mu**2*Q*th_ - kk*pp/Q], [th_, pp], dict=True)[0]
cs_true = sp.simplify(sol[th_]/nn*mu**2*(Q-1)); cs_ind = mu**2*(Q-1)/(mu**2*Q**2+kk**2)
chk("L3 sound speed^2, true / IND = Q", cs_true/cs_ind - Q); print("     k -> 0: true", sp.simplify(cs_true.subs(kk, 0)), " IND", sp.simplify(cs_ind.subs(kk, 0)), " record (KDL1 ledger, DOF1): (Q-1)/Q")
# --- weak static: clock at rest, ln Q = -Phi + const
print("S  static, clock at rest: energy K5 to first order = K rho_b + div q + mu^2 (Q-1), Q-1 = -(Phi - Phi_0):\n     div(g - q) = 4 pi G rho_b - mu_K^2 (Phi - Phi_0).  GalEqs has the first term only.")
print("ALL PASS" if ok else "SOME FAIL"); sys.exit(0 if ok else 1)
