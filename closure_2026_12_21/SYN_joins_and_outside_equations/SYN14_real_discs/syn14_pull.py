"""SYN14 step 2: the extra pull on one galaxy from all its neighbours, without a grid. Information only; footings never pooled.
Law on baryons: lap phi = 4 pi G rho_b, extra field h = curl-free part of F = W(|g|/a0) g. At the galaxy: h = Int dln r < F - 3 n (n.F) > over shells around it (own mass included in g, so the nonlinear sum is kept and the self force is nil).
Reach (NWT26): every mass's Newton pull is multiplied by k(s; M), taken from the exact solution for that mass alone. Tested against SYN12's grid in syn14_pull_test.py."""
import os, sys, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); L12 = os.path.join(os.path.dirname(HERE), "SYN12_unequal_fall_warps"); sys.path.insert(0, L12)
from syn12_lib import A0, GM, W, cterm, FOOT
np.seterr(all="ignore")
LMK = np.linspace(8, 14, 31); LRK = np.linspace(math.log(1e-3), math.log(30), 260)
def reach_table(foot, n):
    """k(r; M) = pull of phi over G M / r^2 for a lone point mass: D' = c r^2 eta, eta' = W(g) g, g = (G M + D)/r^2, eta -> 0 far out; D keeps the units m/s^2 Mpc^2"""
    c, a0 = cterm(foot, n), A0[foot]; out = np.ones((len(LMK), len(LRK)))
    if c == 0: return out
    t = np.linspace(LRK[0], LRK[-1], 1600); d = t[1] - t[0]
    def shoot(ec, g0, keep=False):
        D = np.zeros_like(ec); e = ec.copy(); st = np.zeros(len(ec), int); T = [D]
        f = lambda r, D, e: (c * r ** 3 * e, r * W(np.maximum((g0 + D) / r ** 2, 1e-22) / a0) * np.maximum((g0 + D) / r ** 2, 0))
        for x in t[:-1]:
            r0, r1, r2 = math.exp(x), math.exp(x + d / 2), math.exp(x + d); a1, b1 = f(r0, D, e); a2, b2 = f(r1, D + d / 2 * a1, e + d / 2 * b1); a3, b3 = f(r1, D + d / 2 * a2, e + d / 2 * b2); a4, b4 = f(r2, D + d * a3, e + d * b3); L = st == 0
            D = np.where(L, D + d / 6 * (a1 + 2 * a2 + 2 * a3 + a4), D); e = np.where(L, e + d / 6 * (b1 + 2 * b2 + 2 * b3 + b4), e); st = np.where(L & (e >= 0), 1, st); st = np.where(L & (st == 0) & (g0 + D < 0), -1, st)
            if keep: T.append(D)
            elif (st != 0).all(): break
        return st if not keep else (st, np.array(T))
    for i, lm in enumerate(LMK):
        g0 = GM * 10 ** lm; v = math.sqrt(g0 * a0); lo, hi = -60 * v, 0.0                                 # central eta: a log depth times sqrt(G M a0)
        for _ in range(7):
            q = np.linspace(lo, hi, 41); s = shoot(q, g0); j = int(np.argmax(s == 1)); lo, hi = q[max(j - 1, 0)], q[j]
        s, T = shoot(np.array([lo, hi]), g0, True); D = T.mean(1); same = np.abs(T[:, 0] - T[:, 1]) < 0.02 * g0; kk = np.clip(1 + D / g0, 0, 1); b = int(np.argmin(same)) if not same.all() else len(t); kk[b:] = 0; out[i] = np.interp(LRK, t, kk)
    return out
_T = {}
def kfun(foot, n):
    if (foot, n) not in _T: _T[foot, n] = reach_table(foot, n)
    return _T[foot, n]
def klook(T, M, s):
    """bilinear; M [j], s [node, j] in Mpc"""
    a = np.clip((np.log10(M) - LMK[0]) / (LMK[1] - LMK[0]), 0, len(LMK) - 1.001); i = a.astype(int); a = a - i; b = np.clip((np.log(s) - LRK[0]) / (LRK[1] - LRK[0]), 0, len(LRK) - 1.001); j = b.astype(int); b = b - j
    return (T[i, j] * (1 - a) + T[i + 1, j] * a) * (1 - b) + (T[i, j + 1] * (1 - a) + T[i + 1, j + 1] * a) * b
def sphere(n):
    k = np.arange(n) + 0.5; z = 1 - 2 * k / n; f = np.pi * (1 + 5 ** 0.5) * k; r = np.sqrt(1 - z * z); return np.stack([r * np.cos(f), r * np.sin(f), z], -1)
_U = {}
def kone(foot, n):
    """k as one curve of x = ln s - (ln M)/6 (the deep regime has no other scale); returns a fine table and the largest departure from the full table over lg M 9 to 13"""
    if (foot, n) not in _U:
        T = kfun(foot, n); x = np.linspace(LRK[0] - 14 * math.log(10) / 6, LRK[-1] - 8 * math.log(10) / 6, 6000); u = lambda i: np.interp(x, LRK - LMK[i] * math.log(10) / 6, T[i]); r = int(np.argmin(np.abs(LMK - 11))); e = max(np.abs(u(i) - u(r)).max() for i in range(len(LMK)) if 9 <= LMK[i] <= 13)
        _U[foot, n] = (x[0], 1 / (x[1] - x[0]), u(r).astype(np.float32), float(e))
    return _U[foot, n]
def pull(M1, X, M, cases, rmin=0.004, rmax=6.0, dl=0.14, nang=162, soft=0.003, rot=None, bg=0.0, gc=None):
    """M1 own baryons, X [j,3] positions relative to the galaxy (Mpc), M [j]. Returns the extra pull [case, 3] in m/s^2. cases = [(foot, n)]. bg: mean baryon density taken out (Msun/Mpc^3), unlimited reach only.
    Masses that overlap share one screen: the screen of a lump goes as the root of its whole mass, so each mass is looked up at M_eff(x) = the sum of the masses whose own reach covers x.
    gc: function(Y) giving the field of the range term itself (reference(), below) in place of the k factors."""
    lr = np.arange(math.log(rmin), math.log(rmax), dl) + dl / 2; n = sphere(nang)
    if rot is not None: n = n @ rot
    r = np.exp(lr); nn = np.tile(n, (len(r), 1)).astype(np.float32); rr = np.repeat(r, len(n)).astype(np.float32); Y = rr[:, None] * nn; out = []; done = {}
    X = np.concatenate([X, np.zeros((1, 3))]).astype(np.float32); M = np.append(M, M1); s2 = (rr ** 2)[:, None] + (X ** 2).sum(1) - 2 * Y @ X.T; np.maximum(s2, 0, out=s2); s2[:, :-1] += soft ** 2; s2[:, -1] = rr ** 2; m = (GM * M * 1e12).astype(np.float32); gu = m / (s2 * np.sqrt(s2)); lm6 = (np.log(M) / 6).astype(np.float32); ls = None
    for ft, k in cases:
        q = gu
        if k and gc is None:
            if k not in done:                                    # the two footings share k to better than 1 per cent; canonical is used
                x0, ix, tab, _ = kone("canonical", k); ls = 0.5 * np.log(s2) if ls is None else ls; top = len(tab) - 1
                K = tab[np.clip((ls - lm6 - x0) * ix, 0, top).astype(np.int32)]; Me = np.maximum(K @ M.astype(np.float32), np.float32(M1)); l6 = np.maximum(np.log(Me)[:, None] / 6, lm6); K = tab[np.clip((ls - l6 - x0) * ix, 0, top).astype(np.int32)]; q = gu * K; done[k] = q @ X - q.sum(1)[:, None] * Y
            g = done[k].copy()
        else:
            g = q @ X - q.sum(1)[:, None] * Y
            if not k: g += (4e12 / 3 * math.pi * GM * bg * rr)[:, None] * nn
            elif gc is not None: g += 1e12 * gc(ft, k, Y)
        F = W((np.sqrt((g ** 2).sum(-1)) + 1e-13) / (A0[ft] * 1e12))[:, None] * g; I = F - 3 * nn * (nn * F).sum(-1)[:, None]; out.append(1e-12 * I.reshape(len(r), -1, 3).mean(1).sum(0) * dl)
    return np.array(out, float)
def reference(M1, X, M, N=128, box=16.0):
    """field of the range term, c eta, solved on a fine grid by SYN12's solver; eta is smooth, the masses themselves stay points in pull()"""
    import syn12_lib as s12; from scipy.ndimage import map_coordinates; import scipy.fft as sf
    g = s12.Grid(N, box); XX = np.concatenate([X, np.zeros((1, 3))]); MM = np.append(M, M1); k = np.abs(XX).max(1) < box / 2 - 0.3; rho = g.deposit(XX[k], MM[k]); memo = {}
    def gc(ft, n, Y):
        if (ft, n) not in memo:
            c, a0 = cterm(ft, n), A0[ft]; src = sf.rfftn((4 * np.pi * GM * rho).astype(np.float32)); k2 = np.where(np.isfinite(g.k2), g.k2, 0).astype(np.float32); wt = lambda q: W((np.sqrt(q[0] ** 2 + q[1] ** 2 + q[2] ** 2) + 1e-22) / a0).astype(np.float32)
            dot = lambda a, b: float(np.sum(a.real * b.real + a.imag * b.imag, dtype=np.float64)); b = -k2 * src; phi = -src / (g.k2 + c * 10); last = None
            for it in range(25):
                w = wt(g.grad(phi)); wb = float(np.median(w)); pre = 1 / (g.k2 ** 2 + c * wb * g.k2); A = lambda p: k2 ** 2 * p - c * g.flux(w, g.grad(p)); r = b - A(phi); z = pre * r; p = z.copy(); rz = dot(r, z)
                for _ in range(4): q = A(p); al = rz / dot(p, q); phi = phi + al * p; r = r - al * q; z = pre * r; nn = dot(r, z); p = z + nn / rz * p; rz = nn
                extra = phi + src / g.k2; f = np.stack([-u for u in g.grad(extra)]); e = 1 if last is None else float(np.sqrt(((f - last) ** 2).mean() / (f ** 2).mean())); last = f
                if e < 3e-3: break
            memo[ft, n] = f
        P_ = ((Y + box / 2) / g.d).T; return np.stack([map_coordinates(q, P_, order=1, mode="grid-wrap") for q in memo[ft, n]], -1)
    return gc
def randrot(rng):
    q = rng.normal(size=4); q /= np.linalg.norm(q); a, b, c, d = q
    return np.array([[1 - 2 * (c * c + d * d), 2 * (b * c - a * d), 2 * (b * d + a * c)], [2 * (b * c + a * d), 1 - 2 * (b * b + d * d), 2 * (c * d - a * b)], [2 * (b * d - a * c), 2 * (c * d + a * b), 1 - 2 * (b * b + c * c)]])
