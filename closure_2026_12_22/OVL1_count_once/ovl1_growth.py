#!/usr/bin/env python3
"""OVL1 part B, T4: growth of structure from the non-linear static equation of the count-once energy, solved in periodic boxes filled with the linear cosmic web.
    nice -n 5 python3 -B ovl1_growth.py [threshold] [MUTATE] -> ovl1_growth[_threshold].out, .json
Minimise Int U(|D Y|, |D eta|) + (m^2 a^2/4) eta^2 + s_tot Y + s_b eta over Y and eta (comoving box, fields in a0) by splitting: linear steps in Fourier space, U pointwise in closed form or by one monotone root. m^2 = xi K0^2 (K/K0)^n, SYN11A's xi.
Then T_b(k, z), T_c(k, z) = pull on ordinary matter and on cold along Newton's, over Newton's, go into the two-fluid growth equations. threshold: s |u| added to U and the range term with n = 2, xi = 1000 (FROZEN_CRITERIA_THRESHOLD.md), with boxes at z 30 and 10 where ordinary matter lags. MUTATE: range term switched off (threshold run: s = 0, the n = 2 range term kept): runaway growth, exit 1. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math, json, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
from scipy.integrate import solve_ivp
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.dont_write_bytecode = True; from ovl1_s import S as THR, TAG; MUT = "MUTATE" in sys.argv[1:]; OUT, BAD, RES = [], [], {}
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; XI = {("canonical", 8): 1.29e4, ("alt", 8): 1.17e4, ("canonical", 10): 1.05e4, ("alt", 10): 9.5e3, ("canonical", 2): 1e3, ("alt", 2): 1e3}; NL = (2,) if TAG else (8, 10); THR = 0.0 if MUT else THR; OFF = MUT and not TAG
CL, MPC = 2.99792458e8, 3.0856775814913673e22; Om, h, fb = 0.315, 0.674, 1 / 6.41; H0s = h * 1e5 / MPC; K0 = 3 * h * 1e5 / CL          # K0 in 1/Mpc
E2 = lambda a: Om / a ** 3 + 1 - Om; CG = 1.5 * Om * H0s ** 2 * MPC                                                                  # m/s^2 per (delta / k[1/Mpc]) at a = 1
F1 = lambda x: x * x / (1 + x); G1 = lambda y: y / (1 + y)
def prox(P0, Q0, sp, sq):
    """minimise Fc(Y) + F(Y + V) + sp/2 (Y - P0)^2 + sq/2 (V - Q0)^2 over Y, V >= 0"""
    Y = sp * P0 / (1 + sp); V = np.zeros_like(Y); law = F1(Y) < sq * Q0
    if law.any():
        p, q = P0[law], Q0[law]; A_, B_, C_ = 1 + sq, sq * (1 - q), -q * sq; x0 = (-B_ + np.sqrt(B_ * B_ - 4 * A_ * C_)) / (2 * A_); lo, hi = x0.copy(), np.maximum(x0, q + p + 1e-12); x = lo.copy(); at0 = F1(x0) - sp * p >= 0
        for _ in range(60):
            y = x - q + F1(x) / sq; R = G1(np.maximum(y, 0)) + F1(x) + sp * (y - p); hi = np.where(R > 0, x, hi); lo = np.where(R > 0, lo, x); d2 = 1 - 1 / (1 + x) ** 2; dy = 1 + d2 / sq; dR = dy / (1 + np.maximum(y, 0)) ** 2 + d2 + sp * dy; xn = x - R / dR; xn = np.where((xn <= lo) | (xn >= hi), 0.5 * (lo + hi), xn)
            if np.max(np.abs(xn - x) / (xn + 1e-30)) < 1e-12: x = xn; break
            x = xn
        x = np.where(at0, x0, x); y = np.where(at0, 0.0, np.maximum(x - q + F1(x) / sq, 0)); Y[law] = y; V[law] = x - y
    return Y, V
class Box:
    def __init__(s, n, L):
        s.n, s.L = n, L; k = 2 * np.pi * np.fft.fftfreq(n, L / n); kz = 2 * np.pi * np.fft.rfftfreq(n, L / n); k[n // 2] = 0; kz = kz.copy(); kz[-1] = 0          # Nyquist planes carry no gradient
        s.k = np.meshgrid(k, k, kz, indexing="ij"); s.k2 = sum(q * q for q in s.k); s.ik2 = np.where(s.k2 > 0, 1 / np.where(s.k2 > 0, s.k2, 1), 0); s.km = np.sqrt(s.k2); s.w = np.where((np.arange(n // 2 + 1) == 0) | (np.arange(n // 2 + 1) == n // 2), 1.0, 2.0); e = np.arange(n) == n // 2; s.ny = e[:, None, None] | e[None, :, None] | (np.arange(n // 2 + 1) == n // 2)[None, None]          # grid-limit planes: their k is wrong here, so no source may put power on them (FROZEN_CRITERIA_LIGHT.md section 7)
    def f(s, x): return np.fft.rfftn(x, axes=(-3, -2, -1))
    def b(s, x): return np.fft.irfftn(x, s=(s.n,) * 3, axes=(-3, -2, -1))
    def grad(s, fh): return np.array([s.b(1j * q * fh) for q in s.k])
    def div(s, v): return sum(1j * q * s.f(c) for q, c in zip(s.k, v))
    def solve(s, stot, sbar, m2a2, ext=(0, 0, 0), sp=1.0, sq=0.05, tol=3e-5, maxit=1500, ks=(0.2,), rtol=3e-3):
        """stot, sbar: Fourier sources (a0 per Mpc). ext: uniform part of the cold pull from waves longer than the box. Stops when the responses at ks move by less than tol three checks running (25 steps apart) and the split variables agree to rtol;
        the penalty of the eta part is rebalanced on the way"""
        ex = np.array(ext, float)[:, None, None, None]; Yh = -stot * s.ik2; dY = s.grad(Yh) + ex; Eh = np.zeros_like(Yh); dE = np.zeros_like(dY); la, mu = np.zeros_like(dY), np.zeros_like(dY); ref = np.sqrt((dY ** 2).sum(0).mean()); last, calm, r, d = None, 0, 9.0, 9.0
        for it in range(1, maxit + 1):
            a_, b_ = dY + la, dE + mu; P0, Q0 = np.sqrt((a_ ** 2).sum(0)), np.sqrt((b_ ** 2).sum(0)); Y, V = prox(P0, np.maximum(Q0 - THR / sq, 0), sp, sq); p = a_ * (Y / np.maximum(P0, 1e-300)); q = b_ * (V / np.maximum(Q0, 1e-300))
            Yh = (-stot / sp - s.div(p - la)) * s.ik2; Eh = np.where(s.k2 > 0, (-sbar - sq * s.div(q - mu)) / np.where(s.k2 > 0, sq * s.k2 + 0.5 * m2a2, 1), 0); oE = dE; dY, dE = s.grad(Yh) + ex, s.grad(Eh); la += dY - p; mu += dE - q
            if it % 25 == 0:
                r = math.sqrt(((dY - p) ** 2 + (dE - q) ** 2).sum(0).mean()) / ref; d = math.sqrt(((dE - oE) ** 2).sum(0).mean()) / ref; t = np.array([v for k in ks for v in s.T(Yh, Eh, stot, k)]); calm = calm + 1 if last is not None and np.abs(t - last).max() < tol else 0; last = t
                if calm >= 3 and r < rtol: break
                rq = math.sqrt(((dE - q) ** 2).sum(0).mean())
                if it <= 400 and rq > 3 * d * ref: sq *= 2; mu /= 2
                elif it <= 400 and d * ref > 3 * rq: sq /= 2; mu *= 2
        return Yh, Eh, dict(it=it, res=max(r, d), law=float((np.sqrt((q ** 2).sum(0)) > 0).mean()), y=float(np.sqrt((dY ** 2).sum(0).mean())), u=float(np.sqrt((dE ** 2).sum(0).mean())))
    def T(s, Yh, Eh, stot, k0, wd=1.3):
        N = -stot * s.ik2; m = (s.km > k0 / wd) & (s.km < k0 * wd); W = (s.k2 * s.w)[m]; den = (W * np.abs(N[m]) ** 2).sum(); return tuple(float((W * (q[m] * np.conj(N[m])).real).sum() / den) for q in (Yh + Eh, Yh))
# ---- linear web (SYN11A's spectrum)
kv = np.geomspace(1e-5, 1e2, 6000); itg = lambda f: float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(kv)))
def shape(k): q = k / (Om * h * h); return k ** 0.965 * (np.log(1 + 2.34 * q) / (2.34 * q) * (1 + 3.89 * q + (16.1 * q) ** 2 + (5.46 * q) ** 3 + (6.71 * q) ** 4) ** -0.25) ** 2
xw = kv * 8 / h; AMP = 0.81 ** 2 / itg(shape(kv) * (3 * (np.sin(xw) - xw * np.cos(xw)) / xw ** 3) ** 2 * kv ** 2 / (2 * math.pi ** 2)); PK = lambda k: AMP * shape(k)
def std():
    r = solve_ivp(lambda t, y: [y[1], 1.5 * Om / math.exp(3 * t) / E2(math.exp(t)) * y[0] - (2 - 1.5 * Om / math.exp(3 * t) / E2(math.exp(t))) * y[1]], (math.log(1e-3), 0), [1, 1], rtol=1e-10, atol=1e-12, dense_output=True); d0 = r.sol(0.0)[0]; return lambda a: float(r.sol(math.log(a))[0] / d0)
D = std()
def web(box, seed):
    g = np.random.default_rng(seed).normal(size=(box.n,) * 3); d = box.f(g) * np.sqrt(np.where(box.k2 > 0, PK(np.where(box.k2 > 0, box.km, 1.0)), 0) * (box.n / box.L) ** 3); d[(box.k2 == 0) | box.ny] = 0; return d
def long_rms(kmin): m = kv < kmin; f = np.where(m, PK(kv), 0) / (2 * math.pi ** 2); return CG * math.sqrt(itg(f))               # rms pull (three dimensions) of waves longer than the box, z 0, m/s^2
P(f"OVL1 growth{f', threshold s = {THR:.5f} a0, range term n = 2, xi = 1000' if TAG else ''}{' MUTATE (range term off)' if OFF else ' MUTATE' if MUT else ''}. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
P("\n== 1. The solver against known answers"); B = Box(32, 100.0); rng = np.random.default_rng(5); x = np.arange(32) * 100.0 / 32
# (i) one-dimensional layers: pulls are parallel, no range term; exact answer = max(law(b), b + c) up to the constant that keeps eta periodic -> use odd sources (constant zero by symmetry)
sb = 0.004 * np.cos(2 * np.pi * x / 100) + 0.002 * np.cos(6 * np.pi * x / 100); sc = 0.030 * np.cos(2 * np.pi * x / 100) + 0.020 * np.cos(4 * np.pi * x / 100); f3 = lambda v: B.f(np.broadcast_to(v[:, None, None], (32,) * 3)); Yh, Eh, o = B.solve(f3(sb + sc), f3(sb), 0.0, tol=1e-9, maxit=6000, sq=0.2, ks=(0.0628, 0.1257), rtol=1e-7)
I = lambda c: c * 100 / (2 * np.pi); kk = 2 * np.pi / 100; bx = 0.004 / kk * np.sin(kk * x) + 0.002 / (3 * kk) * np.sin(3 * kk * x); cx = 0.030 / kk * np.sin(kk * x) + 0.020 / (2 * kk) * np.sin(2 * kk * x); lw = lambda b_: b_ / 2 + np.sqrt(b_ * b_ / 4 + b_)
sg = np.sign(bx); same = bx * cx >= 0; tot = B.grad(Yh + Eh)[0][:, 0, 0]; i = same & (np.abs(bx) > 1e-9); lt = lambda b_: lw(np.maximum(b_ - THR, 0)); ex_ = sg * np.maximum(lt(np.abs(bx)), np.abs(bx) + np.abs(cx)); ok = np.abs(tot - ex_)[i]
P(f"   layers: where b and c point the same way ({int(i.sum())} planes, {int((np.abs(cx) > lt(np.abs(bx)) - np.abs(bx))[i].sum())} locked): pull from the solver against max(law(b), b + c): largest difference {ok.max():.1e} of the largest pull {np.abs(ex_[i]).max():.3f} ({o['it']} steps)"); LAY = float(ok.max() / np.abs(ex_[i]).max())
P("   (planes where the two sources pull in opposite directions are not graded: there the periodic box lets a constant flux in, and the rule has no formula)")
check("layers", LAY < 0.05, "the solver returns the parallel formula")
W0 = web(B, 3); s0 = -0 + W0 * CG / A0["canonical"]; Yh, Eh, o = B.solve(s0, fb * s0, 1e12, tol=1e-8, rtol=1e-7); t = B.T(Yh, Eh, s0, 0.2); check("huge_range_term", abs(t[0] - 1) < 1e-4 and abs(t[1] - 1) < 1e-4, f"m^2 huge: pulls {t[0]:.6f}, {t[1]:.6f} of Newton's (standard growth)")
Yh, Eh, o = B.solve(s0, fb * s0, 0.0, maxit=3000, tol=1e-6); t0 = B.T(Yh, Eh, s0, 0.2); P(f"   no range term, z 0, k 0.2: ordinary matter {t0[0]:.2f}, cold {t0[1]:.3f} of Newton's pull; {100 * o['law']:.0f} per cent of space in the law zone ({o['it']} steps, change {o['res']:.0e})")
P("\n== 2. Response tables"); ZT = [4.2, 3.0, 2.2, 1.6, 1.1, 0.75, 0.5, 0.3, 0.15, 0.0]; TAB = {}; BX = {"long": (32, 260.0, (0.05, 0.2)), "short": (32, 16.0, (1.0, 3.0))}
for f in A0:
    for n in NL:
        for bn, (nn, L, ks) in BX.items():
            bx_ = Box(nn, L); w = web(bx_, 11); v = np.random.default_rng(12).normal(size=3); v *= long_rms(2 * math.pi / L) / A0[f] / np.linalg.norm(v)
            for z in ZT:
                a = 1 / (1 + z); m2 = 0.0 if OFF else XI[f, n] * K0 ** 2 * E2(a) ** (n / 2); s_ = w * D(a) * CG / A0[f] / a ** 2; t1 = time.time(); Yh, Eh, o = bx_.solve(s_, fb * s_, m2 * a * a, ext=v * D(a) / a ** 2 if bn == "short" else (0, 0, 0), maxit=1500, ks=ks)
                for k in ks: TAB[f, n, k, z] = bx_.T(Yh, Eh, s_, k)
                P(f"[{f}] n {n:2d} {bn:5s} z {z:4.2f}: " + "; ".join(f"k {k}: ordinary {TAB[f, n, k, z][0]:.4f}, cold {TAB[f, n, k, z][1]:.4f}" for k in ks) + f" | rms cold pull {o['y']:.4f}, extra {o['u']:.4f} a0; law zone {100 * o['law']:.0f} per cent; {o['it']} steps, change {o['res']:.0e}, {time.time() - t1:.0f} s")
def grow(f, n, k, unit=False):
    ln = [math.log(1 / (1 + z)) for z in ZT]; tb = [TAB[f, n, k, z][0] for z in ZT]; tc = [TAB[f, n, k, z][1] for z in ZT]
    def rhs(t, y):
        a = math.exp(t); o = Om / a ** 3 / E2(a); b_, c_ = (1.0, 1.0) if unit or t < ln[0] else (np.interp(t, ln, tb), np.interp(t, ln, tc)); tot = fb * y[0] + (1 - fb) * y[2]; fr = 2 - 1.5 * o; return [y[1], 1.5 * o * b_ * tot - fr * y[1], y[3], 1.5 * o * c_ * tot - fr * y[3]]
    return solve_ivp(rhs, (math.log(1e-3), 0), [1, 1, 1, 1], rtol=1e-9, atol=1e-12, max_step=0.02, dense_output=True).sol
P("\n== 3. T4: growth over standard, per cent"); RES["T4"] = {}
for f in A0:
    for n in NL:
        g = {}
        for k in (0.05, 0.2, 1.0, 3.0):
            y, s = grow(f, n, k), grow(f, n, k, True)
            for z in (3, 2, 1, 0): q, q0 = y(-math.log(1 + z)), s(-math.log(1 + z)); g[k, z] = [100 * (v / q0[0] - 1) for v in (fb * q[0] + (1 - fb) * q[2], q[0], q[2])]
        big = max(abs(g[k, z][0]) for k in (0.05, 0.2) for z in (2, 0)); gas = g[3.0, 3][1]; ok = big < 2 and abs(gas) < 5; RES["T4"][f"{f}|{n}"] = dict(total=big, gas=gas, ok=ok, table={f"{k}|{z}": v for (k, z), v in g.items()})
        P(f"[{f}] n {n:2d}: total matter k 0.05: z 2 {g[0.05, 2][0]:+.3f}, today {g[0.05, 0][0]:+.3f}; k 0.2: z 2 {g[0.2, 2][0]:+.3f}, today {g[0.2, 0][0]:+.3f} (line 2); gas k 3, z 3 {gas:+.3f} (line 5): {'meets' if ok else 'FAILS'}")
        P(f"      cold part alone, today: " + ", ".join(f"k {k} {g[k, 0][2]:+.2f}" for k in (0.05, 0.2, 1.0, 3.0)) + "; ordinary matter, today: " + ", ".join(f"k {k} {g[k, 0][1]:+.1f}" for k in (0.05, 0.2, 1.0, 3.0)) + "; at z 1: " + ", ".join(f"k {k} {g[k, 1][1]:+.2f}" for k in (0.05, 0.2, 1.0, 3.0)))
        if not ok: BAD.append(f"T4 {f} n {n}")
if TAG:
    P("\n== 4. Early times: ordinary matter lags after recombination (two fluids from z 1000, ordinary matter smooth at first), and smoothed gas"); y_ = solve_ivp(lambda t, y: (lambda o, tot: [y[1], 1.5 * o * tot - (2 - 1.5 * o) * y[1], y[3], 1.5 * o * tot - (2 - 1.5 * o) * y[3]])(Om / math.exp(3 * t) / E2(math.exp(t)), fb * y[0] + (1 - fb) * y[2]), (math.log(1 / 1001), 0), [0, 0, 1, 1], rtol=1e-9, atol=1e-12, dense_output=True).sol; RES["lag"] = {}; worst = 0
    for f in A0:
        for bn, (nn, L, ks) in BX.items():
            bx_ = Box(nn, L); w = web(bx_, 11); v = np.random.default_rng(12).normal(size=3); v *= long_rms(2 * math.pi / L) / A0[f] / np.linalg.norm(v)
            for z, kf in ((100.0, 0), (30.0, 0), (10.0, 0), (3.0, 3.0), (0.0, 3.0)):
                a = 1 / (1 + z); q = y_(math.log(a)); r_ = q[0] / q[2]; s_ = w * D(a) * CG / A0[f] / a ** 2; sb_ = fb * r_ / (fb * r_ + 1 - fb) * s_ * (np.exp(-(bx_.km / kf) ** 2 / 2) if kf else 1.0); e_ = v * D(a) / a ** 2 if bn == "short" else (0, 0, 0); Yh, Eh, o = bx_.solve(s_, sb_, XI[f, 2] * K0 ** 2 * E2(a) * a * a, ext=e_, maxit=1500, ks=ks); T_ = [bx_.T(Yh, Eh, s_, k) for k in ks]; worst = max(worst, max(abs(x - 1) for t in T_ for x in t)); RES["lag"][f"{f}|{bn}|{z}"] = [r_, o["law"], T_]
                P(f"[{f}] {bn:5s} z {z:5.1f}: ordinary over cold contrast {r_:.3f}{f', gas smoothed at k {kf}' if kf else ''}; rms cold pull {o['y']:.3f} a0; law open in {100 * o['law']:.2f} per cent of space; pull over Newton's " + "; ".join(f"k {k}: ordinary {t[0]:.4f}, cold {t[1]:.4f}" for k, t in zip(ks, T_)))
    P(f"   largest departure from Newton's pull: {worst:.1e}"); RES["lag"]["worst"] = worst
P(f"\nchecks failed: {BAD}"); json.dump(RES, open(os.path.join(HERE, f"ovl1_growth{TAG}{'_MUTATE' if MUT else ''}.json"), "w"), indent=0, default=float); open(os.path.join(HERE, f"ovl1_growth{TAG}{'_MUTATE' if MUT else ''}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
