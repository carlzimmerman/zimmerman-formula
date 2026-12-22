#!/usr/bin/env python3
"""SYN11A part 3 (T2 wells, T5, T8, T9, K inside wells).  python3 -B syn11a_wells.py canonical (or alt) -> syn11a_wells_<footing>.out ;  second argument MUTATE: range term multiplied by 100, T5 and T8 fail, exit 1.
Static equations of the joined action with the momentum trace fixed (units 16 pi G = c = 1, Mpc):  lap phi = rho_b/4 + (T_eta(eta) - T_eta(eta_bar))/4,  grad eta = W(|grad phi|/a0) grad phi,
T_eta = 2 xi K0^2 (K/K0)^n eta, K + (3/4) n xi K0 (K/K0)^(n-1) eta^2 = -q/2.   Shooting idea as NWT26R's well_check.py (credit), equations and K are this lane's.
Information only; footings never pooled. kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from scipy.linalg import eigh
np.seterr(all="ignore"); MUT = "MUTATE" in sys.argv[1:]; FT = [q for q in sys.argv[1:] if q in ("canonical", "alt")]; HERE = os.path.dirname(os.path.abspath(__file__)); OUT, BAD = [], []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
C, MPC, G, MS = 2.99792458e8, 3.0856775814913673e22, 6.6743e-11, 1.98892e30; Om, fb = 0.315, 1 / 6.41; H0 = 67400 / C; K0 = 3 * H0; GM = G * MS / C ** 2 / MPC; FOOT = tuple(FT); A0 = {"canonical": 9.3603e-11 * MPC / C ** 2, "alt": 1.1312e-10 * MPC / C ** 2}
XI = {("canonical", 6): 1.59e4, ("alt", 6): 1.44e4, ("canonical", 8): 1.29e4, ("alt", 8): 1.17e4, ("canonical", 10): 1.05e4, ("alt", 10): 9.5e3}; NS = (6, 8, 10); E = lambda z: math.sqrt(Om * (1 + z) ** 3 + 1 - Om)
W = lambda y: np.sqrt(0.25 + 1 / y) - 0.5; WL = lambda y: W(y) - 1 / y / (2 * np.sqrt(0.25 + 1 / y))
class Well:
    def __init__(s, f, n, z, M, a, xi=None):
        s.xi = (XI[f, n] if xi is None else xi) * (100 if MUT else 1); s.a0, s.n, s.z, s.M, s.a = A0[f], n, z, M, a; Kb = K0 * E(z); rc = 6 * H0 ** 2 * Om * (1 - fb) * (1 + z) ** 3; s.eb = rc / (2 * s.xi * K0 ** 2 * E(z) ** n); s.Kb = Kb; s.half = Kb + 0.75 * n * s.xi * K0 * E(z) ** (n - 1) * s.eb ** 2
        s.L2 = 6 * H0 ** 2 * (1 - Om); s.rm = 6 * H0 ** 2 * Om * (1 + z) ** 3; s.t = np.linspace(math.log(3e-4), math.log(30), 1201); s.Teb = s.Te(s.eb)
    def K(s, eta):
        K = np.full_like(np.asarray(eta, float), s.half); c = 0.75 * s.n * s.xi * K0 * np.asarray(eta, float) ** 2
        K = np.minimum(K, K0 * (s.half / np.maximum(c, 1e-300)) ** (1 / (s.n - 1)))
        for _ in range(8): q = c * (K / K0) ** (s.n - 1); K = K - (K + q - s.half) / (1 + (s.n - 1) * q / K)
        return K
    def Te(s, eta): return 2 * s.xi * K0 ** 2 * (s.K(eta) / K0) ** s.n * eta
    def Tee(s, eta): K = s.K(eta); g = s.xi * K0 ** 2 * (K / K0) ** s.n; return 2 * g * (1 - 2 * s.n ** 2 * g * eta ** 2 / (4 / 3 * K ** 2 + s.n * (s.n - 1) * g * eta ** 2))
    def Mb(s, r): return s.M * (r / (r + s.a)) ** 2
    def rhs(s, t, D, eta, rng=1.0):
        r = math.exp(t); g = (D + GM * s.Mb(r)) / r ** 2; ag = np.maximum(np.abs(g), 1e-14); return rng * r ** 3 * (s.Te(eta) - s.Teb) / 4, r * np.sign(g) * W(ag / s.a0) * ag
    def shoot(s, ec, keep=False):
        D, eta = np.zeros_like(ec), ec.copy(); st = np.zeros(len(ec), int); T = [(D, eta)]; d = s.t[1] - s.t[0]
        for t in s.t[:-1]:
            a1, b1 = s.rhs(t, D, eta); a2, b2 = s.rhs(t + d / 2, D + d / 2 * a1, eta + d / 2 * b1); a3, b3 = s.rhs(t + d / 2, D + d / 2 * a2, eta + d / 2 * b2); a4, b4 = s.rhs(t + d, D + d * a3, eta + d * b3); live = st == 0
            D = np.where(live, D + d / 6 * (a1 + 2 * a2 + 2 * a3 + a4), D); eta = np.where(live, eta + d / 6 * (b1 + 2 * b2 + 2 * b3 + b4), eta); st = np.where(live & (eta >= s.eb), 1, st); st = np.where(live & (st == 0) & (D + GM * s.Mb(math.exp(t + d)) < 0), -1, st)
            if keep: T.append((D, eta))
            elif not (st == 0).any(): break
        return (st, T) if keep else np.where(st == 0, -1, st)
    def solve(s):
        g = s.eb - np.geomspace(1e-9, 1e-3, 200)[::-1]; st = s.shoot(g); ix = np.nonzero(st[1:] != st[:-1])[0]; s.nsol = len(ix)
        if not len(ix): return False
        lo, hi, sl = g[ix[0]], g[ix[0] + 1], st[ix[0]]
        for _ in range(9): q = np.linspace(lo, hi, 50); ss = s.shoot(q); w = ss != sl; j = int(np.nonzero(w)[0][0]) if w.any() else 49; lo, hi = q[max(j - 1, 0)], q[j]
        st, T = s.shoot(np.array([lo, hi]), True); r = np.exp(s.t); D = np.array([q[0] for q in T]); e = np.array([q[1] for q in T]); same = np.abs(e[:, 0] - e[:, 1]) < 1e-3 * np.abs(e[:, 0] - s.eb) + 1e-12; k = int(np.argmin(same)) if not same.all() else len(r)
        s.r, s.eta = r, np.where(np.arange(len(r)) < k, e.mean(1), s.eb); s.g = np.where(np.arange(len(r)) < k, np.maximum(D.mean(1) + GM * s.Mb(r), 0) / r ** 2, 0.0); s.rk = r[min(k, len(r) - 1)]; return True
    def keep(s, R): g0 = GM * s.Mb(R) / R ** 2; g = float(np.interp(math.log(R), s.t, s.g)); return float(W(max(g, 1e-14) / s.a0) * g / (W(g0 / s.a0) * g0))
    def crit(s): K = s.K(s.eta); return float((s.n * (s.n + 1) / 2 * s.xi * (K / K0) ** (s.n - 2) * s.eta ** 2).max()), float((K / s.Kb).min())
    def lowest(s, ls=(0, 1, 2)):
        sl = slice(0, None, 4); r, eta, g = s.r[sl], s.eta[sl], s.g[sl]; y = np.maximum(g / s.a0, 1e-4); d = math.log(r[1] / r[0]); N = len(r) - 1; out = []
        def stiff(wl, wt, l):
            q = ((wl * r)[:-1] + (wl * r)[1:]) / 2; A = np.zeros((N + 1, N + 1)); i = np.arange(N); A[i, i] += q / d; A[i + 1, i + 1] += q / d; A[i, i + 1] -= q / d; A[i + 1, i] -= q / d; j = np.arange(N + 1); A[j, j] += l * (l + 1) * wt * r * d; return A[:N, :N]
        for l in ls:
            A = stiff(np.ones_like(r), np.ones_like(r), l); B = stiff(WL(y), W(y), l); db = 1 / np.sqrt(np.diag(B)); L_ = np.linalg.cholesky(db[:, None] * B * db[None, :]); X_ = np.linalg.solve(L_, db[:, None] * A); S = 2 * X_.T @ X_; v = (r ** 3 * d)[:N]; S = (S + S.T) / 2 + np.diag(0.5 * s.Tee(eta)[:N] * v); Dm = 1 / np.sqrt(v); out.append(eigh(Dm[:, None] * S * Dm[None, :], eigvals_only=True, subset_by_index=[0, 0])[0] / (0.5 * float(s.Tee(np.array([s.eb]))[0])))
        return out
    def lapse(s):
        """least value of -T - 2 Lambda (floor of Z, matter left out) and of the zeroth-order term read on N itself, both over the mean density"""
        K = s.K(s.eta); g = s.xi * K0 ** 2 * (K / K0) ** s.n * s.eta ** 2; floor = 2 / 3 * K ** 2 + (s.n - 1) * g - s.L2; h = W(np.maximum(s.g / s.a0, 1e-10)) * s.g; lapeta = np.gradient(s.r ** 2 * h, s.r) / s.r ** 2; ok = s.r < 0.8 * s.rk
        rb = 4 * GM * 2 * s.M * s.a / (s.r * (s.r + s.a) ** 3); return float((floor / s.rm).min()), float(((floor + 0.5 * 6.41 * rb + 2 * lapeta) / s.rm)[ok].min())
WELLS = (("galaxy 1e11, z 0", 1e11, 2e-3, 0.0), ("galaxy 1e11, z 2.5", 1e11, 2e-3, 2.5), ("cluster 1e14, z 1", 1e14, 0.1, 1.0), ("cluster 1e14, z 2.5", 1e14, 0.1, 2.5)); MORE = (("Milky Way 6e10, z 0", 6e10, 2e-3, 0.0), ("cluster 1e14, z 0", 1e14, 0.1, 0.0), ("cluster 3e14, z 1", 3e14, 0.1, 1.0), ("compact cluster 1e14 (20 kpc), z 2.5", 1e14, 0.02, 2.5), ("cluster 3e14, z 2.5 (none expected)", 3e14, 0.1, 2.5))
P(f"SYN11A wells{' MUTATE (range term x 100)' if MUT else ''}. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
P("\n== 0. Why one solution (exact, any shape of well): two solutions with differences a in phi, b in eta obey  Int |..| :  Int (W grad phi)_diff . grad a = - Int b (T_eta)_diff / 4.  The left side is >= 0 (the law's flux rises with the field), the right side <= 0 if T_eta rises with eta. So both vanish.")
P("   T_eta at fixed momentum rises with eta exactly while n(n+1)/2 e eta^2 < 2/3 (SYN4's limit; T_eta_eta = 0 there). T9's positivity and T2's uniqueness are the same condition.")
w = Well("canonical", 10, 2.5, 1e14, 0.1); e_ = np.array([1e-6]); d_ = 1e-10; check("Tee", abs((w.Te(e_ + d_) - w.Te(e_ - d_))[0] / (2 * d_) / w.Tee(e_)[0] - 1) < 1e-5, "closed form of T_eta_eta against a difference")
ok2, ok5, ok8, ok9, SM = {}, {}, {}, {}, {}
for f in FOOT:
    for n in NS:
        P(f"\n[{f}] n = {n}, xi = {XI[f, n]:.3g}"); ok = True; mx = 0
        for i, (nm, M, a, z) in enumerate(WELLS + MORE):
            s = Well(f, n, z, M, a); s.solve(); c, kk = s.crit(); fl, naive = s.lapse(); lo = s.lowest() if i < 4 else [1.0]; tm = float(s.Tee(s.eta).min() / s.Tee(np.array([s.eb]))[0])
            P(f"   {nm}: {s.nsol} solution; centre eta {s.eta[0]:.1e} (cosmic {s.eb:.1e}); n(n+1)/2 e eta^2 at most {c:.4f} (limit 0.667); K inside at least {kk:.4f} of 3H; lapse: floor of Z {fl:.3f} mean densities" + (f"; stiffness T_eta_eta at least {tm:.3f} of its cosmic value (exact lower bound for every wave of the instantaneous system), lowest eigenvalue l = 0, 1, 2: " + " / ".join(f"{q:.2f}" for q in lo) + f"; read on N itself the zeroth-order term falls to {naive:.1f}" if i < 4 else " (beyond T2's list)"))
            if i < 4: ok = ok and s.nsol == 1 and c < 2 / 3 and fl > 0 and min(lo) > 0 and tm > 0; mx = max(mx, c)
        ok2[f, n] = ok9[f, n] = ok; SM[f, n] = mx
        r5 = {(z, R): Well(f, n, z, 1e11, 2e-3) for z in (0.0, 0.2) for R in (1,)}; v5 = {}
        for (z, _), s in r5.items(): s.solve(); v5[z] = [s.keep(R) for R in (0.1, 0.3, 0.5, 1.0)]
        ok5[f, n] = min(v5[0.0][:3] + v5[0.2][:3]) >= 0.9; s = Well(f, n, 2.5, 1e10, 2e-3); s.solve(); k8 = s.keep(0.01); ok8[f, n] = k8 >= 0.9; s1 = Well(f, n, 2.5, 1e11, 2e-3); s1.solve()
        P(f"   T5: share of the law's extra pull kept around 1e11 Msun at 0.1 / 0.3 / 0.5 / 1 Mpc: z 0: " + " / ".join(f"{q:.3f}" for q in v5[0.0]) + "; z 0.2: " + " / ".join(f"{q:.3f}" for q in v5[0.2]) + f" -> {'meets' if ok5[f, n] else 'FAILS'}")
        P(f"   T8: at 10 kpc around 1e10 Msun, z 2.5: {k8:.3f} of full (1e11: {s1.keep(0.01):.3f}) -> {'meets' if ok8[f, n] else 'FAILS'}")
P("\n== 1. Cold matter piled on top (HAND, order of magnitude; the lattice scan is in syn11a_count section 7)")
P("   The cold density drops out of the eta equation up to terms rho_c u^2 of either sign. In a well of size R these are to the gradient term 2 k^2 u^2/W as W rho_c R^2, that is W times the depth: at most 1e-4 in a cluster, 1e-6 in a galaxy. No sign change.")
P("\n== 2. How far may xi fall? T9 and T3 against xi (n 10; T4's edges are in syn11a_window)")
for f in FOOT:
    row = []
    for fac in (1, 0.3, 0.1, 0.01, 1e-3): s = Well(f, 10, 2.5, 1e14, 0.1, xi=XI[f, 10] * fac); s.solve(); row.append(f"x {fac:g}: {s.crit()[0]:.3f}")
    up = []
    for fac in (3, 10, 100, 1e3): s = Well(f, 10, 2.5, 1e14, 0.1, xi=XI[f, 10] * fac); q = s.solve(); up.append(f"x {fac:g}: {s.crit()[0]:.3f} ({s.nsol})")
    P(f"[{f}] worst well, n(n+1)/2 e eta^2 at xi " + ", ".join(row) + " | upwards (solutions): " + ", ".join(up))
W5 = {f: [n for n in NS if ok2[f, n] and ok5[f, n] and ok8[f, n] and ok9[f, n]] for f in FOOT}
for f in FOOT: P(f"[{f}] T2 wells, T5, T8, T9 all met for n = {W5[f]}")
if not MUT: check("wells", all(8 in W5[f] and 10 in W5[f] for f in FOOT), "n 8 and 10")
P(f"checks failed: {BAD}"); open(os.path.join(HERE, f"syn11a_wells_{FOOT[0]}{'_MUTATE' if MUT else ''}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD or not all(W5.values()) else 0)
