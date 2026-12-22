#!/usr/bin/env python3
"""NWT26R: waves around a real static well with the term -xi K0^2 (K/K0)^n eta^2.   python3 -B well_check.py -> well_check.out
Derivation (units 16 pi G = c = 1, waves fast against H, matter held still). From NWT9's quadratic action, Phi's constraint gives zeta = -eta, the shift is traded for dK:
  L = 6 etadot^2 + 4 etadot dK - lam dK^2 - [n(n-1)/2 e eta0^2 dK^2 + 2 n e K eta0 dK eta + e K^2 eta^2] - 2 |grad eta|^2/W
dK = (2 etadot - n e K eta0 eta)/Lam, Lam = lam + n(n-1)/2 e eta0^2, so
  L = (6 + 4/Lam) etadot^2 - 2 |grad eta|^2/W - m2 eta^2,  m2 = e K^2 (1 - n^2 e eta0^2/Lam):  kinetic form POSITIVE, mass term negative when lam < n(n+1)/2 e eta0^2.
Static profile: lap phi = 4 pi G rho_b + (V eta - Vbar etabar)/2, grad eta = W grad phi, V = xi 9 H0^2 (K/K0)^n, and the clock's equation
  lam (x - 1) + (n/2) e (x^(n-1) eta^2 - etabar^2) = 2 (D_t eta)/(3 H), x = K/3H.   D_t eta = H r eta' for a still well (the clock flows out at H r).
Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED."""
import os, math, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
from scipy.linalg import eigh, cho_factor, cho_solve
np.seterr(all="ignore"); OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
G, MS, C, MPC = 6.6743e-11, 1.98892e30, 2.99792458e8, 3.0856775814913673e22; H0 = 67400 / C; GM = G * MS / C**2 / MPC; LAM = 9.2e-4
A0 = {"canonical": 9.3603e-11 * MPC / C**2, "alt": 1.1312e-10 * MPC / C**2}; E = lambda z: math.sqrt(.315 * (1 + z)**3 + .685)
W = lambda y: np.sqrt(.25 + 1 / y) - .5; WL = lambda y: W(y) - 1 / y / (2 * np.sqrt(.25 + 1 / y))
def mass(kind, M, a, R):
    if kind == "hern": return lambda r: M * r * r / (r + a)**2
    m = lambda r: r - a * np.arctan(r / a); return lambda r: M * m(np.minimum(r, R)) / m(R)
class Well:
    def __init__(s, f, n, xi, z, prof, lam=LAM, flow=1.0, etadot=0.0, cold=1.0):
        s.a0, s.n, s.lam, s.flow, s.ed = A0[f], n, lam, flow, etadot; s.e = xi * E(z)**(n - 2); s.H = H0 * E(z); s.K = 3 * s.H
        oc = cold * .2659 * (1 + z)**3 / E(z)**2; s.eb = oc / (3 * s.e); s.Mb = prof; s.t = np.linspace(math.log(5e-4), math.log(20), 1401)
    def x(s, eta, hr):                       # left side convex and rising in x: Newton from an upper bound
        rhs = np.maximum(s.lam + s.n / 2 * s.e * s.eb**2 + s.flow * 2 / 3 * hr + 2 / 3 * s.ed * (eta - s.eb), 1e-9); c = s.n / 2 * s.e * eta**2; m = np.minimum(rhs / s.lam, (rhs / np.maximum(c, 1e-300))**(1 / (s.n - 1)))
        for _ in range(7): p = c * m**(s.n - 2); m = m - (s.lam * m + p * m - rhs) / (s.lam + (s.n - 1) * p)
        return m
    def rhs(s, t, D, eta):                   # D = extra enclosed (range term), G M_b added from the profile
        r = math.exp(t); g = (D + GM * s.Mb(r)) / r**2; ag = np.maximum(np.abs(g), 1e-12); h = np.sign(g) * W(ag / s.a0) * ag; x = s.x(eta, r * h)
        return r**3 * .5 * s.e * s.K**2 * (x**s.n * eta - s.eb), r * h, x
    def shoot(s, ec, keep=False):
        D = np.zeros_like(ec); eta = ec.copy(); st = np.zeros(len(ec), int); T = [(D, eta)]; d = s.t[1] - s.t[0]
        for i, t in enumerate(s.t[:-1]):
            a1, b1, _ = s.rhs(t, D, eta); a2, b2, _ = s.rhs(t + d / 2, D + d / 2 * a1, eta + d / 2 * b1); a3, b3, _ = s.rhs(t + d / 2, D + d / 2 * a2, eta + d / 2 * b2); a4, b4, _ = s.rhs(t + d, D + d * a3, eta + d * b3)
            live = st == 0; D = np.where(live, D + d / 6 * (a1 + 2 * a2 + 2 * a3 + a4), D); eta = np.where(live, eta + d / 6 * (b1 + 2 * b2 + 2 * b3 + b4), eta); r = math.exp(t + d)
            st = np.where(live & (eta >= s.eb), 1, st); st = np.where(live & (st == 0) & (D + GM * s.Mb(r) < 0), -1, st)
            if keep: T.append((D, eta, st.copy()))
            elif not (st == 0).any(): break
        st = np.where(st == 0, -1, st); return (st, T) if keep else st
    def solutions(s):
        g = s.eb - np.geomspace(1e-9, 3e-3, 240)[::-1]; st = s.shoot(g); out = []
        for i in np.nonzero(st[1:] != st[:-1])[0]:
            lo, hi, sl = g[i], g[i + 1], st[i]
            for _ in range(8):
                q = np.linspace(lo, hi, 60); ss = s.shoot(q); j = int(np.nonzero(ss != sl)[0][0]) if (ss != sl).any() else 59; lo, hi = q[max(j - 1, 0)], q[j]
            out.append(lo)
        return out
    def fields(s, ec):
        _, T = s.shoot(np.array([ec]), keep=True); eta = np.array([q[1][0] for q in T]); D = np.array([q[0][0] for q in T]); stop = [i for i, q in enumerate(T[1:], 1) if q[2][0] != 0]; k = stop[0] if stop else len(T)
        r = np.exp(s.t); eta[k:] = s.eb; g = np.where(np.arange(len(r)) < k, np.abs(D + GM * s.Mb(r)) / r**2, 0); return r, eta, g, r[min(k, len(r) - 1)]
    def modes(s, ec, ls=(0, 1, 2), floor=1e-3):
        r, eta, g, rk = s.fields(ec); sel = slice(0, None, 4); r, eta, g = r[sel], eta[sel], g[sel]; y = np.maximum(g / s.a0, floor); h = W(np.maximum(g / s.a0, 1e-12)) * g; x = s.x(eta, r * h); n = s.n; el = s.e * x**(n - 2)
        Lam = s.lam + n * (n - 1) / 2 * el * eta**2; m2 = el * (s.K * x)**2 * (1 - n * n * el * eta**2 / Lam); Tk = 6 + 4 / Lam; d = math.log(r[1] / r[0]); N = len(r) - 1; res = {}
        def stiff(wl, wt, l):
            q = (wl * r)[:-1] * .5 + (wl * r)[1:] * .5; K = np.zeros((N + 1, N + 1)); i = np.arange(N); K[i, i] += q / d; K[i + 1, i + 1] += q / d; K[i, i + 1] -= q / d; K[i + 1, i] -= q / d
            K[np.arange(N + 1), np.arange(N + 1)] += l * (l + 1) * wt * r * d; return K[:N, :N]
        for l in ls:
            A = stiff(np.ones_like(r), np.ones_like(r), l); B = stiff(WL(y), W(y), l); S = 2 * A @ cho_solve(cho_factor(B), A); S = (S + S.T) / 2; v = (r**3 * d)[:N]
            w, V = eigh(S + np.diag(m2[:N] * v), np.diag(Tk[:N] * v), subset_by_index=[0, 0]); u = V[:, 0]**2 * v; cu = np.cumsum(u) / u.sum(); res[l] = (w[0], r[np.searchsorted(cu, .5)])
        return res, dict(xmin=x.min(), crit=(n * (n + 1) / 2 * el * eta**2).max() / s.lam, crit0=(n * (n + 1) / 2 * s.e * eta**2).max() / s.lam, neg=r[m2 < 0].max() if (m2 < 0).any() else 0., eta=eta[0], r=r, h=h, x=x)
CASES = [("cluster 1e14, z 0", 0, mass("beta", 1e14, .15, 1.5), 1.0), ("cluster 1e14, z 1", 1, mass("beta", 1e14, .12, 1.0), .5), ("cluster 3e13, z 1", 1, mass("beta", 3e13, .08, .65), .5),
         ("Milky Way 6e10, z 0", 0, mass("hern", 6e10, .0025, 0), .01), ("galaxy 6e10, z 2.5", 2.5, mass("hern", 6e10, .0015, 0), .01), ("galaxy 1e10, z 2.5", 2.5, mass("hern", 1e10, .001, 0), .01)]
def report(f, n, xi, cs, **kw):
    nm, z, pr, rp = cs; w = Well(f, n, xi, z, pr, **kw); so = w.solutions(); P(f"[{f}] n {n} xi {xi:.3g} {nm}: {len(so)} static solution(s), cosmic eta {w.eb:.1e}")
    for ec in so:
        m, d = w.modes(ec); i = np.searchsorted(d["r"], rp); g0 = GM * pr(d["r"][i]) / d["r"][i]**2; full = W(g0 / w.a0) * g0
        P(f"    centre eta {d['eta']:.2e}; flat test at K = 3H {d['crit0']:.2f}, with its own K {d['crit']:.2f} (above 1 = wrong sign); K/3H least {d['xmin']:.3f}; wrong-sign zone out to {d['neg']:.3f} Mpc; extra pull at {rp:g} Mpc {d['h'][i]/full:.2f} of full; "
          + "; ".join(f"l {l}: " + (f"GROWS at {math.sqrt(-q[0])/w.H:.1f} H, half inside {q[1]:.3f} Mpc" if q[0] < 0 else f"stable, frequency {math.sqrt(q[0])/w.H:.0f} H") for l, q in m.items()))
    return so
if __name__ == "__main__":
    P("NWT26R wells. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED\n\n== Control: n = 10, xi tiny: clock wave in a uniform box follows from the same matrices (range term off): all stable")
    report("canonical", 10, 1e-3, CASES[1], cold=0.0)
    for f, n, xi in (("canonical", 6, 1.55e4), ("alt", 8, 1.17e4)):
        P(f"\n== smallest power that passes on {f}")
        for cs in CASES: report(f, n, xi, cs)
    open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "well_check.out"), "w").write("\n".join(OUT) + "\n")
