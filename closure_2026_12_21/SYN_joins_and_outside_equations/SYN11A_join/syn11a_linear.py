#!/usr/bin/env python3
"""SYN11A part 2 (T1 sign, T2 universe, T3, T4, T6, T7, growth of the cold part).  python3 -B syn11a_linear.py -> syn11a_linear.out ;  MUTATE: cold put back on g (law reads all mass), T4 fails, exit 1.
Reduced linear equations of the joined action on the expanding universe, checked against the full lattice Hamiltonian of syn11a_model.py. Web field recipe: NWT9 / NWT26 (credit), rewritten.
Information only; footings never pooled. kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
MUT = "MUTATE" in sys.argv[1:]; HERE = os.path.dirname(os.path.abspath(__file__)); OUT, BAD, OK = [], [], {}
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
C, MPC = 2.99792458e8, 3.0856775814913673e22; Om, h, fb = 0.315, 0.674, 1 / 6.41; H0 = h * 1e5 / C; Or = 9.1e-5; FOOT = ("canonical", "alt"); A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}  # H0 in 1/Mpc, c = 1
XI = {("canonical", 6): 1.59e4, ("alt", 6): 1.44e4, ("canonical", 8): 1.29e4, ("alt", 8): 1.17e4, ("canonical", 10): 1.05e4, ("alt", 10): 9.5e3}; K0 = 3 * H0
P(f"SYN11A linear{' MUTATE (cold put back on g)' if MUT else ''}. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
SC = 0.0 if MUT else 1.0
# ---- background, units 16 pi G = c = 1: 6 H^2 = rho + 2 Lambda in general relativity
def back(a, xi, n, sc=SC, rad=False):
    """K, eta, densities from the Hamiltonian constraint and the eta equation"""
    rb, rc, rr, L2 = 6 * H0 ** 2 * Om * fb / a ** 3, 6 * H0 ** 2 * Om * (1 - fb) / a ** 3, (6 * H0 ** 2 * Or / a ** 4 if rad else 0.0), 6 * H0 ** 2 * (1 - Om - (Or if rad else 0)); eta = 0.0
    K = math.sqrt(1.5 * (rb + rc + rr + L2))
    if xi > 0 and sc > 0:
        for _ in range(60):
            m = xi * K0 ** 2 * (K / K0) ** n; e1 = eta
            for _ in range(20): e1 -= (2 * m * e1 - rc * math.exp(-e1)) / (2 * m + rc * math.exp(-e1))
            K1 = brentq(lambda q: 2 / 3 * q * q + (n - 1) * xi * K0 ** 2 * (q / K0) ** n * e1 ** 2 - (rb + rr + rc * math.exp(-e1) + L2), 0.2 * K, 2 * K, xtol=1e-18, rtol=1e-15); d = abs(K1 / K - 1) + abs(e1 - eta); K, eta = K1, e1
            if d < 1e-15: break
    g = xi * K0 ** 2 * (K / K0) ** n; Tee = 2 * g * (1 - 2 * n * n * g * eta ** 2 / (4 / 3 * K * K + n * (n - 1) * g * eta ** 2)) if xi > 0 else 0.0      # T_eta_eta at fixed momentum
    q = -2 * K - 1.5 * n * g * eta ** 2 / K; return dict(K=K, eta=eta, rb=rb, rc=rc * math.exp(-sc * eta), rr=rr, Tee=Tee, q=q, g=g, L2=L2)
def matrix(k2, b, W, sc=SC):
    """quadratic form of (Phi, zeta, u = d eta, f = d phi): half of it is L; k2 physical"""
    r, rc = b["rb"] + b["rc"], sc * b["rc"]; M = np.zeros((4, 4)); M[0, 1] = M[1, 0] = 4 * k2 + 3 * r; M[1, 1] = 4 * k2; M[0, 2] = M[2, 0] = 4 * k2; M[2, 2] = -4 * k2 - b["Tee"] - sc * rc; M[1, 2] = M[2, 1] = -3 * rc; M[2, 3] = M[3, 2] = -4 * k2; M[3, 3] = 4 * W * k2; return M
def source(b, db, dc, sc=SC): return np.array([b["rb"] * db + b["rc"] * dc, 0, -sc * b["rc"] * dc, 0])     # M x = source

P("\n== 1. The reduced linear equations against the full Hamiltonian on the lattice (wave cos x, k = 1, uniform background)")
from syn11a_model import Model, NF, F
import torch
for n in (6, 8, 10):
    for sc in (1.0, 0.0):
        eta0 = 0.05 if sc else 0.0; pc0, pb0 = 0.8, 0.2; xi = pc0 * math.exp(-eta0) / (2 * eta0) if sc else 3.0      # choose K = K0 = 1 and densities, then Lambda closes the constraint
        g0 = xi * eta0 ** 2; q = -2 - 1.5 * n * g0; rho = pb0 + pc0 * math.exp(-eta0); T0 = -(2 / 3 + (n - 1) * g0); m = Model(5, power=n, xi=xi, scold=sc, wconst=0.7, q_=q, qd_=1.5 * rho); lam2 = -T0 - rho
        V = m.V; z = torch.zeros(NF, V, dtype=torch.float64); z[0] = z[3] = z[5] = 1; z[6] = z[9] = z[11] = q / 3; z[12] = 1; z[13] = eta0; z[16] = pb0; z[18] = pc0; old = m.ham; m.ham = lambda zz, old=old: (lambda o: (o[0] + zz.reshape(NF, V)[12] * o[1] * lam2,) + o[1:])(old(zz)); c, J = m.jac(z.reshape(-1))
        b = dict(rb=pb0, rc=pc0 * math.exp(-eta0), Tee=2 * xi * (1 - 2 * n * n * g0 / (4 / 3 + n * (n - 1) * g0))); db, dc = 0.3, -0.7; x = np.linalg.solve(matrix(1.0, b, 0.7, sc), source(b, db, dc, sc)); cx = torch.tensor(np.cos(m.X)); d = torch.zeros(NF, V, dtype=torch.float64)
        for i in (0, 3, 5): d[i] = 2 * x[1] * cx; d[6 + i] = q / 3 * x[1] * cx
        d[12], d[13], d[14], d[16], d[18] = x[0] * cx, x[2] * cx, x[3] * cx, pb0 * db * cx, pc0 * dc * cx; r = J @ d.reshape(-1); big = float((J.abs() @ d.reshape(-1).abs()).max())
        check(f"reduced_n{n}_cold_{'own' if sc else 'on_g'}", float(c.abs().max()) < 1e-12 and float(r.abs().max()) < 1e-9 * big, f"background residual {float(c.abs().max()):.0e}; H_N, E_eta, E_phi, C, chi all vanish on the reduced solution: {float(r.abs().max()) / big:.0e} of the largest term")
        if n == 8 and sc:   # tensors and the matter equations from the same Hamiltonian
            zt = z.reshape(-1).clone().requires_grad_(True); g = torch.autograd.grad(m.ham(zt)[0].sum(), zt, create_graph=True)[0]; row = lambda i, vec: torch.autograd.grad(g[i * V:(i + 1) * V] @ vec, zt, retain_graph=True)[0].reshape(NF, V)
            c1, c2 = cx, torch.tensor(np.cos(2 * m.X)); hh = [float(row(4, q_)[4] @ q_ / (q_ @ q_)) for q_ in (c1, c2)]; pp = float(row(10, c1)[10] @ c1 / (c1 @ c1)); hp = float(row(4, c1)[10] @ c1 / (c1 @ c1)); w2 = [q_ * pp - hp ** 2 for q_ in hh]; cT2 = (w2[1] - w2[0]) / 3
            check("T7_tensor_speed", abs(cT2 - 1) < 1e-10 and pp > 0, f"tensor wave (h_yz, along x): omega^2 rises with k^2 with slope {cT2:.12f}: c_T = c; its kinetic term is positive"); OK["cT"] = True
            jj = float(row(17, c1)[17] @ c1 / (c1 @ c1)); jc = float(row(15, c1)[15] @ c1 / (c1 @ c1)); check("matter_kinetic", jj > 0 and jc > 0, f"energy of the matter flow, per wave: cold {jj:.3f}, baryons {jc:.3f} (density times k^2): positive")

P("\n== 2. T2 on the universe: is the instantaneous system ever singular? z 0 to 1100, k from 1e-3 of the horizon scale up to 1e6 of it, W 2e-3 to 1e3")
ks, zs, Ws = np.geomspace(1e-6, 1e12, 73), np.concatenate([[0], np.geomspace(0.05, 1100, 25)]), np.geomspace(2e-3, 1e3, 12)
for f in FOOT:
    for n in (6, 8, 10):
        lo, sg = 1e99, set()
        for z in zs:
            b = back(1 / (1 + z), XI[f, n], n)
            for k2 in ks * b["K"] ** 2:
                for W_ in Ws:
                    M = matrix(k2, b, W_); D = np.diag(1 / np.sqrt(np.abs(M).max(0))); d = np.linalg.det(D @ M @ D); sg.add(np.sign(d))
                    ze = -4 * k2 / (4 * k2 + 3 * (b["rb"] + b["rc"])); red = M[2, 2] + 2 * M[1, 2] * ze + M[1, 1] * ze ** 2 - 4 * k2 / W_; lo = min(lo, -red / (4 * k2 + b["rc"]))
        check(f"T2_universe_{f}_n{n}", len(sg) == 1 and lo > 0, f"determinant keeps one sign over {len(ks) * len(zs) * len(Ws)} points; form in d eta negative definite, at least {lo:.1e} of (4 k^2 + rho_c)")
x = sp.symbols("x", positive=True); worst = sp.simplify(sp.Rational(3, 2) * x / (1 + x) ** 2 - sp.Rational(1, 2)); P(f"   without any range term and W to infinity, all cold: form = rho * ({worst}), largest value {sp.simplify(worst.subs(x, 1))}: one sign even then (exact)")

P("\n== 3. T3: H(z), the lapse, and the leftover function")
def Hdot_check(f, n, z):
    a = 1 / (1 + z); d = 1e-4; q = lambda a_: back(a_, XI[f, n], n, rad=True)["q"]; b = back(a, XI[f, n], n, rad=True); qdot = (q(a * (1 + d)) - q(a * (1 - d))) / (2 * d) * b["K"] / 3
    return qdot / (1.5 * (b["rb"] + b["rc"] + 4 / 3 * b["rr"]))                                                  # lapse needed for the leaves to follow q(t), with a' = N a K/3
for f in FOOT:
    for n in (6, 8, 10):
        zz = np.concatenate([[0], np.geomspace(0.02, 1100, 60)]); dv, lp, et = [], [], []
        for z in zz:
            b = back(1 / (1 + z), XI[f, n], n, rad=True); std = H0 * math.sqrt(Om * (1 + z) ** 3 + Or * (1 + z) ** 4 + 1 - Om - Or); dv.append(b["K"] / 3 / std - 1); lp.append(Hdot_check(f, n, z)); et.append(b["eta"])
        i = int(np.argmax(np.abs(dv))); ok = abs(dv[i]) < 5e-3 and max(abs(v - 1) for v in lp) < 1e-5; OK[("T3", f, n)] = ok
        check(f"T3_{f}_n{n}", ok or MUT, f"largest departure of H from standard {100 * dv[i]:+.1e} per cent (z {zz[i]:.2g}); eta today {et[0]:.1e}; slicing equation gives N = 1 to {max(abs(v - 1) for v in lp):.0e} with a' = N a K/3, so L_c = 0")
P("   So: the Hamiltonian constraint fixes a from q, the eta equation fixes eta, chi = 0 fixes N (it vanishes only if q' = 0), and keeping the Hamiltonian constraint gives L_c {H, C} = 0, {H, C} = 1.5 (rho + pressure) not 0. q(t) only names the leaves.")

P("\n== 4. T4: growth from the full linear system (horizon terms kept)")
kv = np.geomspace(1e-5, 1e2, 6000); itg = lambda F_: float(np.sum(0.5 * (F_[1:] + F_[:-1]) * np.diff(kv))); q_ = kv / (Om * h * h)
Tk = np.log(1 + 2.34 * q_) / (2.34 * q_) * (1 + 3.89 * q_ + (16.1 * q_) ** 2 + (5.46 * q_) ** 3 + (6.71 * q_) ** 4) ** -0.25; Pk = kv ** 0.965 * Tk ** 2; xw = kv * 8 / h; Pk *= 0.81 ** 2 / itg(Pk * (3 * (np.sin(xw) - xw * np.cos(xw)) / xw ** 3) ** 2 * kv ** 2 / (2 * math.pi ** 2))
GR_ = 1.5 * (H0 * C / MPC) ** 2 * Om * math.sqrt(itg(Pk / (2 * math.pi ** 2))) * MPC; WL_ = lambda y: math.sqrt(0.25 + 1 / y) - 0.5; Wm = lambda y: WL_(y) - 1 / y / (6 * math.sqrt(0.25 + 1 / y))
def sol4(k2, b, W_, db, dc, sc):      # fast elimination of matrix(): f = u/W, zeta from the lapse row, Phi from the zeta row, u from the eta row
    r, rc = b["rb"] + b["rc"], sc * b["rc"]; S = b["rb"] * db + b["rc"] * dc; A = 4 * k2 + 3 * r; z0, z1 = S / A, -4 * k2 / A; p0, p1 = -4 * k2 * z0 / A, (3 * rc - 4 * k2 * z1) / A     # zeta = z0 + z1 u ; Phi = p0 + p1 u
    if W_ <= 0: return p0, 0.0
    u = (-sc * b["rc"] * dc - 4 * k2 * p0 + 3 * rc * z0) / (4 * k2 * p1 - 3 * rc * z1 - 4 * k2 - b["Tee"] - sc * rc - 4 * k2 / W_); return p0 + p1 * u, u
def run(kM, a0, xi, n, law, sc=SC, ai=1e-3, web=1.0, _c={}):
    key = (kM, ai); std = None
    if law:
        if key not in _c: _c[key] = run(kM, a0, 0, 2, False, 0.0, ai)
        std = _c[key]; s0 = std(0.0); d0 = fb * s0[0] + (1 - fb) * s0[2]
    ag = np.linspace(math.log(ai), 0, 300); tab = [back(math.exp(t), xi, n, sc) for t in ag]; TB = {k_: np.array([b[k_] for b in tab]) for k_ in ("K", "Tee")}; et_ = np.array([b["eta"] for b in tab])
    def bk(t):
        a = math.exp(t); K = math.exp(np.interp(t, ag, np.log(TB["K"]))); T_ = math.exp(np.interp(t, ag, np.log(np.maximum(TB["Tee"], 1e-300)))); return dict(K=K, Tee=T_, rb=6 * H0 ** 2 * Om * fb / a ** 3, rc=6 * H0 ** 2 * Om * (1 - fb) / a ** 3 * math.exp(-sc * np.interp(t, ag, et_)))
    def rhs(t, y):
        a = math.exp(t); b = bk(t); H = b["K"] / 3; k2 = (kM / a) ** 2; W_ = 0.0
        if law:
            u_ = std(t); D = (fb * u_[0] + (1 - fb) * u_[2]) / d0
            yy = fb * GR_ * D / a ** 2 * max(y[0] / max(u_[0], 1e-30), 1e-3) if sc else GR_ * D / a ** 2 * max((fb * y[0] + (1 - fb) * y[2]) / (fb * u_[0] + (1 - fb) * u_[2]), 1e-3); W_ = Wm(max(web * yy / a0, 1e-9))
        Phi, u = sol4(k2, b, W_, y[0], y[2], sc); Sg = 0.75 * (b["rb"] * y[1] + b["rc"] * y[3]); return [(-k2 * y[1] - Sg) / H, Phi / H, (-k2 * y[3] - Sg) / H, (Phi - sc * u) / H]
    b = bk(math.log(ai)); k2 = (kM / ai) ** 2; H = b["K"] / 3; so = solve_ivp(rhs, (math.log(ai), 0), [1, 0, 1, -H / (k2 + 0.75 * b["rc"])], method="DOP853", rtol=1e-8, atol=1e-13, dense_output=True); return so.sol
rng = np.random.default_rng(3); er = 0
for _ in range(200):
    b = dict(rb=rng.random(), rc=rng.random(), Tee=10 ** rng.uniform(-2, 3)); k2, W_ = 10 ** rng.uniform(-3, 4), 10 ** rng.uniform(-2, 2); d1, d2 = rng.normal(size=2); X_ = np.linalg.solve(matrix(k2, b, W_, 1.0), source(b, d1, d2, 1.0)); p_, u_ = sol4(k2, b, W_, d1, d2, 1.0); er = max(er, abs(p_ / X_[0] - 1), abs(u_ / X_[2] - 1))
check("fast_elimination", er < 1e-6, f"against the 4 x 4 system: {er:.0e}")
_S, _L = {}, {}
def over(kM, a0, xi, n, a, what="m", **kw):
    ai = kw.get("ai", 1e-3); ks_, kl_ = (kM, ai), (kM, a0, xi, n, tuple(sorted(kw.items())))
    if ks_ not in _S: _S[ks_] = run(kM, a0, 0, 2, False, 0.0, ai)
    if kl_ not in _L: _L[kl_] = run(kM, a0, xi, n, True, **kw)
    y, s = _L[kl_](math.log(a)), _S[ks_](math.log(a)); m = {"m": lambda v: fb * v[0] + (1 - fb) * v[2], "b": lambda v: v[0], "c": lambda v: v[2]}[what]; return m(y) / m(s) - 1
if not MUT:
    e4 = [1 + over(0.05, A0[f], 0, 2, 1 / 3, sc=0.0) for f in FOOT]; check("known_all_mass", all(abs(p_ / q_ - 1) < 0.1 for p_, q_ in zip(e4, (4.76, 5.40))), f"cold on g, no range term: growth at z 2 is {e4[0]:.2f} / {e4[1]:.2f} times standard (NWT3's E4: 4.76 / 5.40)")
    big = max(abs(over(k_, A0[f], 1e16, 8, 1.0)) for f in FOOT for k_ in (0.05, 3.0)); check("known_xi_huge", big < 1e-6, f"xi = 1e16: standard growth to {big:.0e}")
ST = {("canonical", 6): 1.26, ("alt", 6): 1.39, ("canonical", 8): .84, ("alt", 8): .93, ("canonical", 10): .64, ("alt", 10): .71}; G4 = {}
for f in FOOT:
    for n in (6, 8, 10):
        x_ = XI[f, n]; m4 = {(k_, z_): 100 * over(k_, A0[f], x_, n, 1 / (1 + z_)) for k_ in (0.05, 0.2) for z_ in (2, 0)}; g3 = 100 * over(3.0, A0[f], x_, n, 0.25, "b"); G4[f, n] = (max(m4.values()), g3); ok = max(map(abs, m4.values())) < 2 and abs(g3) < 5; OK[("T4", f, n)] = ok
        P(f"[{f}] n {n:2d}: total matter over standard, per cent: k 0.05 z 2 {m4[0.05, 2]:+.3f}, today {m4[0.05, 0]:+.3f}; k 0.2 z 2 {m4[0.2, 2]:+.3f}, today {m4[0.2, 0]:+.3f} (line 2); gas k 3, z 3 {g3:+.3f} (line 5): {'meets' if ok else 'FAILS'}")
if not MUT: check("SYN4_returned", all(abs(G4[k_][0] / v - 1) < 0.05 for k_, v in ST.items()), "largest excess against SYN4's sub-horizon numbers: " + ", ".join(f"{G4[k_][0]:.3f} ({v})" for k_, v in ST.items()))
P("   attacks, n 8 and 10 (largest total-matter excess today): " + "; ".join(f"[{f}] n {n}: web field / 3 {100 * max(over(k_, A0[f], XI[f, n], n, 1.0, web=1/3) for k_ in (.05, .2)):.2f}, x 3 {100 * max(over(k_, A0[f], XI[f, n], n, 1.0, web=3.) for k_ in (.05, .2)):.2f}, start at a = 1/3000 {100 * max(over(k_, A0[f], XI[f, n], n, 1.0, ai=1/3000) for k_ in (.05, .2)):.2f}" for f in FOOT for n in (8, 10)))
P("\n   The COLD part alone, growth over standard in per cent (asked for by the NWT session; no test):")
CM = 0
for f in FOOT:
    for n in (6, 8, 10):
        v = {(k_, z_): 100 * over(k_, A0[f], XI[f, n], n, 1 / (1 + z_), "c") for k_ in (0.05, 0.2, 1.0, 3.0) for z_ in (3, 2, 0)}; CM = max(CM, max(map(abs, v.values()))); P(f"[{f}] n {n:2d}: " + "; ".join(f"k {k_}: " + " / ".join(f"{v[k_, z_]:+.3f}" for z_ in (3, 2, 0)) for k_ in (0.05, 0.2, 1.0, 3.0)) + "   (z 3 / 2 / 0)")
P("   GAS alone, for the attack in RESULT.md (no line at these redshifts; linear theory, no gas pressure), per cent:")
for f in FOOT:
    for n in (6, 8, 10): P(f"[{f}] n {n:2d}: " + "; ".join(f"k {k_}: " + " / ".join(f"{100 * over(k_, A0[f], XI[f, n], n, 1 / (1 + z_), 'b'):+.2f}" for z_ in (2.2, 1, 0)) for k_ in (0.2, 1.0, 3.0)) + "   (z 2.2 / 1 / 0)")
P("   Static limit from the same equations (T5): what the law reads, and Psi against Phi, at k = 1 per Mpc, W = 3")
for f in FOOT:
    for z_ in (0.0, 0.2):
        b = back(1 / (1 + z_), XI[f, 8], 8); k2 = (1.0 * (1 + z_)) ** 2; xb, xc = [np.linalg.solve(matrix(k2, b, 3.0, 1.0), source(b, *e_, 1.0)) for e_ in ((1 / b["rb"], 0), (0, 1 / b["rc"]))]; P(f"[{f}] z {z_}: law's pull per unit density of cold over that of baryons {xc[2] / xb[2]:+.1e}; Psi/Phi - 1 = {-xb[1] / xb[0] - 1:+.1e} (order (aH/k)^2)")
        if not MUT and (abs(xc[2] / xb[2]) > 1e-3 or abs(-xb[1] / xb[0] - 1) > 1e-3): BAD.append("static limit")
P(f"   largest change of the cold part: {CM:.2f} per cent (flag above 2)")

P("\n== 5. T6: a body moving at speed v against the leaves, from the linear action (sympy)")
k, W, v, mu, Tn = sp.symbols("k W v m T", positive=True); Ph, ze, u, ph = sp.symbols("Phi zeta u f"); ga = 1 / sp.sqrt(1 - v ** 2)
L = 2 * k ** 2 * ze ** 2 + 4 * k ** 2 * ze * Ph + 4 * k ** 2 * Ph * u - 2 * k ** 2 * u ** 2 - 4 * k ** 2 * u * ph + 2 * W * k ** 2 * ph ** 2 - Tn * u ** 2 / 2 - mu * ga * Ph + mu * ga * v ** 2 * ze      # source: energy gamma m, pressure trace gamma m v^2
s_ = sp.solve([sp.diff(L, q) for q in (Ph, ze, u, ph)], [Ph, ze, u, ph], dict=True)[0]; ratio = sp.simplify(s_[Ph] / s_[Ph].subs(W, 0)); at0 = sp.simplify(ratio.subs(v, 0)); check("T6_ratio", sp.simplify(ratio - at0) == 0 and sp.simplify(at0.subs(Tn, 0) - (1 + W)) == 0, f"pull over Newton for a body at any v: {sp.factor(ratio)} : v drops out. No time derivative of eta, phi, N or zeta is left in any equation")
fac = lambda v_: (1 + v_ ** 2) / math.sqrt(1 - v_ ** 2) - 1; P(f"   the common factor gamma (1 + v^2) - 1 is {fac(6e5 / C):.1e} at 600 km/s and {fac(3e6 / C):.1e} at 3000 km/s, the same for the Newtonian part (line 0.10)")
P("   The non-linear law: its static equations hold at each instant with the density of that instant, so a moving body feels the static law of T5 (corrections v^2/c^2).")
P("\n== 6. T7: preferred frame (formulas as NWT3, derived again)")
A1, A2 = sp.symbols("A1 A2"); pp_ = sp.solve([(7 + A1 - A2) * (1 + W) - 7, (1 + A2) * (1 + W) - 1], [A1, A2], dict=True)[0]; P(f"   the law adds W U to g_00 and g_ij and nothing to g_0i (the momentum constraint holds no eta, phi): alpha1 = {sp.factor(pp_[A1])}, alpha2 = {sp.factor(pp_[A2])}")
gS = 6.6743e-11 * 1.98892e30 / (9.58 * 1.495978707e11) ** 2; gE = 6.6743e-11 * 1.98892e30 / 1.495978707e11 ** 2
for f, s_h in (("canonical", 0.902), ("alt", 0.988)):
    Ws_ = s_h * 6.9e-15 / gS; un = A0[f] / gS; ue = A0[f] / gE; P(f"[{f}] W at Saturn with model A's screen, CARRIED ({s_h} of 6.9e-15 m/s^2): {Ws_:.1e}: alpha1 {-8 * Ws_:.1e} (line 1e-4), alpha2 {-Ws_:.1e} (line 4e-7): meets. Without the screen: Saturn alpha1 {-8 * un:.1e}, alpha2 {-un:.1e} (over the line); 1 AU alpha2 {-ue:.1e}")
P("   The static equations of eta and phi are those of NWT9 (T5), so model A's static screen is the same solution; that its key F keeps the mode count was checked only with a fixed smoothing matrix. Basis: formula COMPUTED, screen CARRIED.")

P("\n== 7. T1 sign and T9: waves on a locally uniform background with two streams, all k below the horizon")
rng = np.random.default_rng(11); worst = 0; NN = 6000
for i in range(NN):
    b = dict(rb=1.0, rc=10 ** rng.uniform(-2, 3), Tee=10 ** rng.uniform(-3, 6)); W_, k2 = 10 ** rng.uniform(-2.5, 2.5), (1 + b["rc"]) * 10 ** rng.uniform(2, 8); kk = math.sqrt(k2); vb, vc = [rng.choice([0, 1]) * 10 ** rng.uniform(-6, -1.5) * rng.choice([-1, 1]) for _ in range(2)]
    g = np.array([[sol4(k2, b, W_, *e_, 1.0)[j] for e_ in ((1, 0), (0, 1))] for j in (0, 1)]); Phb, Phc = g[0], g[0] - g[1]      # potentials felt per unit contrast
    M = np.zeros((4, 4), complex); M[0, 0] = M[1, 1] = -1j * kk * vb; M[2, 2] = M[3, 3] = -1j * kk * vc; M[0, 1] = M[2, 3] = 1; M[1, [0, 2]] = -k2 * Phb; M[3, [0, 2]] = -k2 * Phc; r_ = max(np.linalg.eigvals(M).real)
    full = max(np.linalg.eigvals(0.25 * np.array([[b["rb"] * (1 + W_), b["rc"]], [b["rb"], b["rc"]]])).real); worst = max(worst, r_ ** 2 / full)
check("no_fast_growth", worst < 1.01, f"{NN} random cases (cold to baryons 0.01 to 1000, streams to 9000 km/s, k over six decades in k^2): largest growth^2 over full-law clumping {worst:.4f}; no other root, no rise with k")
words = {f: [n for n in (6, 8, 10) if OK[("T3", f, n)] and OK[("T4", f, n)]] for f in FOOT}; P(f"\nT3 and T4 met for n: canonical {words['canonical']}, alt {words['alt']}\nchecks failed: {BAD}")
bad = bool(BAD) or not all(words.values()); open(os.path.join(HERE, f"syn11a_linear{'_MUTATE' if MUT else ''}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if bad else 0)
