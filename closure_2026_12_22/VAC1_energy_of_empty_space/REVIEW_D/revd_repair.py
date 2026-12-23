#!/usr/bin/env python3
"""Review D, repairs in words first: (a) IND's `body` leaves out -mu_K^2 (Phi-Phi_0) of the action's own static equation. How big is it, and does a round solution still exist for every kappa with it?
(b) IND shows the stiffness only for SOME sheet. Take GIVEN round matter, stiffness on: the equation is the minimum condition of a convex functional, so it should be solvable at every kappa.
MUTATE=1 drops the stiffness from the residual of (b); the check must fail (exit 1)."""
import os, sys, numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import solve_banded
MUT = os.environ.get("MUTATE") == "1"; ok = True
def chk(n, g, t):
    global ok; ok &= bool(g); print(("PASS " if g else "FAIL ")+n+": "+t)
G, c, Mpc, Ms = 6.6743e-11, 2.99792458e8, 3.0857e22, 1.989e30
print("(a) size of the dropped term, mu_K^2 Phi over 4 pi G rho_b, for Phi = (200 km/s)^2, rho_b = 0.05 Msun/pc^3")
for m in (1e9, 1.84e8*0.674, 1.0, 0.5): print(f"   mu_K = {m:9.3g}/Mpc: {(m/Mpc)**2*4e10/(4*np.pi*G*0.05*Ms/(Mpc/1e6)**3):.2e}   (1/mu_K = {Mpc/m/1.496e11:.3g} AU)")
rcr = 3*(67.4e3/Mpc)**2/(8*np.pi*G); M, b = 1e11*Ms, 3e3*Mpc/1e6
for foot, rf in (("canonical", .685*rcr), ("alt", rcr)):
    for mu in (0.5, 5., 50.):
        for kap in (.01, .456, .5, 10, 1000):
            a = kap*c*np.sqrt(G*rf); m2 = (mu/Mpc)**2
            tot = lambda y: np.sign(y)*(abs(y)+np.sqrt(y*y+4*a*abs(y)))/2
            def rhs(s, u):  # u = (r^2 y / GM, dPhi)
                r = s*b; y = u[0]*G*M/r**2
                return [4*np.pi*b*r*r*(3/(4*np.pi*b**3)*(1+s*s)**-2.5) - m2*u[1]*r*r*b/(G*M), tot(y)*b]
            e = 1e-3; so = solve_ivp(rhs, (e, 60), [e**3, 0], rtol=1e-9, atol=1e-12, method="LSODA", dense_output=True)
            s = np.linspace(1, 50, 40); h = 1e-3; y = lambda s: so.sol(s)[0]*G*M/(s*b)**2; Ph = lambda s: so.sol(s)[1]
            g = (Ph(s+h)-Ph(s-h))/(2*h*b); res = np.max(abs(g*abs(g)-y(s)*(abs(g)+a)))/np.max(g*g)
            if so.status or res > 1e-3 or not np.all(np.isfinite(so.y)): chk("a", False, f"{foot} mu {mu} kappa {kap}: {so.message} {res}")
    print(f"   {foot}: 15 of 15 round solutions out to 180 kpc (mu_K 0.5, 5, 50 per Mpc; kappa 0.01 to 1000)" if ok else "   failures above")
print("(b) given Plummer ball (GM = b = 1), stiffness on (Fs = A d^6), a0 = kappa in these units")
N = 800; r = np.linspace(0, 8, N+1)[1:]; h = r[0]; rm = r-h/2; Bn = r**3/(1+r*r)**1.5/r**2; A, L2 = 1.0, 1.0
for a in (.05, .456, .5, 3., 30.):
    Gp = lambda q: q*abs(q)/(a-abs(q)); Gpp = lambda q: (2*a*abs(q)-q*q)/(a-abs(q))**2
    q = .5*(-Bn+np.sqrt(Bn**2+4*a*Bn)); q0 = q.copy()     # no-stiffness pull; outer value held there
    en = lambda q: h*np.sum(r**2*(a*a*(-q/a-np.log1p(-abs(q)/a)) - q*q/2 - Bn*q)[:]) + h*np.sum(rm**2*L2*A*np.maximum(D(q), 0)**6)
    D = lambda q: np.diff(np.r_[0, r**2*q])/(h*rm**2)
    def grad(q):
        S = 6*A*np.maximum(D(q), 0)**5; f = r**2*(Gp(q)-Bn); f[:-1] -= r[:-1]**2*L2*np.diff(S)/h; f[-1] = 0; return f, S
    for it in range(400):
        f, S = grad(q); Sp = 30*A*np.maximum(D(q), 0)**4
        k = Sp*L2/(h*h*rm**2); dia = r**2*Gpp(q)+1e-14; dia[:-1] += r[:-1]**4*(k[:-1]+k[1:]); up = np.zeros(N); lo = np.zeros(N)
        up[1:] = -r[:-1]**2*r[1:]**2*k[1:]; lo[:-1] = up[1:]; dia[-1] = 1; lo[-2] = 0
        dq = solve_banded((1, 1), np.vstack([up, dia, lo]), -f); st = 1.
        while np.any(abs(q+st*dq) >= a) or en(q+st*dq) > en(q)+1e-13*abs(en(q)): 
            st /= 2
            if st < 1e-12: break
        q = q+st*dq
        if np.max(abs(st*dq)) < 1e-13*a: break
    S = 6*A*np.maximum(D(q), 0)**5; e = np.diff(S)/h; g = Bn+q
    res = np.max(abs(g[:-1]+(0 if MUT else 1)*L2*e - q[:-1]/(1-abs(q[:-1])/a)))/np.max(g)
    chk(f"b kappa {a}", res < 1e-6 and np.max(abs(q)) < a, f"law with stiffness, residual {res:.1e}; stiffness term up to {np.max(abs(L2*e))/np.max(g):.2f} of the peak pull; extra pull changed by up to {np.max(abs(q-q0))/np.max(q0):.2f}")
print("ALL PASS" if ok else "SOME FAIL"); sys.exit(0 if ok else 1)
