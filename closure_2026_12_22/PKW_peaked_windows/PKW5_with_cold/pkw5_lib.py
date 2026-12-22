"""PKW5 library: the peaked-window law joined with cold dark energy, forms J0, J1, J2 of CANDIDATES.md. Units: kpc, Msun, m/s^2.
e(u) is the coordinator's solution (../quick_look/laws.npz), checked in pkw5_check.py. Halos, their answer formula and the constants come from BLW6's library (read only).
MUTATE: e times 2/3. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math
HERE = os.path.dirname(os.path.abspath(__file__)); _B6 = os.path.join(HERE, "..", "..", "BLW_window_law", "BLW6_with_cold"); sys.path[:0] = [_B6]
_a = sys.argv; MUT = "MUTATE" in _a[1:]; sys.argv = _a[:1]
from blw6_lib import np, GK, A0, FEET, X5, RHOB0, KPC, MSUN, G, NWT, REPO, law, nu, m200, par, coldin, shells, answer, answered, mn, rhoc
sys.argv = _a
from scipy.interpolate import BSpline
CUT = {"canonical": .0844, "alt": .0895}; FORMS = ("J0", "J1", "J2"); MS = (3, 4); CANDS = [(F, m) for m in MS for F in FORMS]; NAME = lambda k: "same halos, no law" if k is None else f"{k[0]} m {k[1]}"
KN = np.linspace(math.log(1e-13), math.log(1e8), 96); HK = KN[1] - KN[0]; _T = np.concatenate([KN[0] - HK * np.arange(3, 0, -1), KN, KN[-1] + HK * np.arange(1, 4)]); _Z = np.load(os.path.join(HERE, "..", "quick_look", "laws.npz"))
class E:
    """tables of Phi0 = u^2 e(u) and phi = Phi0', and where phi = t on the way up (u1) and on the way down (u2; none if t is under the plateau)"""
    def __init__(s, m, k=1.):
        b = BSpline(_T, _Z[str(m)], 3); s.L = np.linspace(KN[0] + 1e-9, KN[-1] - 1e-9, 40000); s.d = s.L[1] - s.L[0]; u = np.exp(s.L); S, S1 = b(s.L), b.derivative()(s.L); P, f = k * u ** 1.5 * S, k * u ** .5 * (1.5 * S + S1)
        j = int(np.searchsorted(u, 30.)); f[j:] = f[j]; J = int(np.argmax(f[:j])); f[:J + 1] = np.maximum.accumulate(f[:J + 1]); f[J:] = np.minimum.accumulate(f[J:]); P[j:] = P[j] + f[j] * (u[j:] - u[j])          # the coordinator's spline is not held by its fit above u of about 1000; phi is flat there (PKW4: 0.2716 and 0.2901)
        s.top, s.flat, s.utop = float(f[J]), float(f[-1]), float(u[J]); s.lP, s.lf = np.log(P), np.log(f); s.l0, s.l1 = s.lf[0], s.lf[J]; s.lt = np.linspace(s.l0, s.l1, 40000); up = s.lf[:J + 1] + 1e-13 * np.arange(J + 1); s.iv = np.interp(s.lt, up, s.L[:J + 1]); dn = s.lf[J:j + 1][::-1] + 1e-13 * np.arange(j + 1 - J); s.lt2 = np.linspace(math.log(s.flat), s.l1, 4000); s.iv2 = np.interp(s.lt2, dn, s.L[J:j + 1][::-1])
    def _i(s, L, t): x = np.clip((L - s.L[0]) / s.d, 0, len(s.L) - 1.001); i = x.astype(int); f = x - i; return np.exp(t[i] * (1 - f) + t[i + 1] * f)
    def both(s, u): L = np.log(np.maximum(u, 1e-300)); lo = np.minimum(L - s.L[0], 0); return s._i(L, s.lP) * np.exp(1.5 * lo), s._i(L, s.lf) * np.exp(.5 * lo)
    def inv(s, t):
        l = np.log(np.maximum(t, 1e-300)); x = np.clip((l - s.l0) / (s.lt[1] - s.lt[0]), 0, len(s.lt) - 1.001); i = x.astype(int); f = x - i; u1 = np.where(l >= s.l1, np.inf, np.exp(s.iv[i] * (1 - f) + s.iv[i + 1] * f + 2 * np.minimum(l - s.l0, 0)))
        return u1, np.where(t <= s.flat, np.inf, np.exp(np.interp(l, s.lt2, s.iv2)))
LAW = {m: E(m, 2 / 3 if MUT else 1.) for m in MS}
def vari(F, m, foot, b, qb, k, qk, rs, energy=False):
    """V_b, V_qb, and the cold part's (V_k, V_qk) of CANDIDATES.md section 3; densities in Msun/kpc^3, rs = sqrt(s) in kpc"""
    ss = rs * rs; A = A0[foot] / (GK * rs); b_ = np.maximum(b, 1e-300); c = -ss * qb / (3 * b_); cp = np.maximum(c, 0); w, w1 = cp ** m, m * cp ** (m - 1); u = b_ / A; P, f = LAW[m].both(u); z = np.zeros_like(b_)
    if F == "J0": t, u1, u2, P1, P2 = z, z, u, z, P
    else: K = k if F == "J1" else np.maximum(-ss * qk / 3, 0); t = 2 * K / (A * np.maximum(w, 1e-300)); u1, u2 = LAW[m].inv(t); u1 = np.where(t > 0, u1, 0.); u2 = np.minimum(u2, u); on = (u1 < u2); u1 = np.where(on, u1, u2); P2, P1 = LAW[m].both(u2)[0], np.where(u1 > 0, LAW[m].both(u1)[0], 0.); P1 = np.where(on, P1, P2)
    Q = np.maximum(P2 - P1, 0) * (c > 0); ac = np.where(c > 0, u2 - u1, 0.)                          # Q; what acts, in units of A: matter between u1 and min(u, u2)
    if energy: return A * A * w * np.maximum(P2 - P1 - t * (u2 - u1), 0) * (c > 0)
    Vb = A * w * np.maximum(f - t, 0) - (c / b_) * A * A * w1 * Q; Vq = -ss / (3 * b_) * A * A * w1 * Q
    return Vb, Vq, (-2 * A * ac if F == "J1" else z), (2 * ss / 3 * A * ac * (qk < 0) if F == "J2" else z)
def ang(p, q):
    """direction averages of exp(-|p-q|^2/2) and of (|p-q|^2 - 3) exp(..), and their slopes in p"""
    pq = np.maximum(p * q, 1e-300); a, b = q - p, q + p; e1, e2 = np.exp(-a * a / 2), np.exp(-b * b / 2); x0 = (e1 - e2) / (2 * pq); x2 = ((a * a - 1) * e1 - (b * b - 1) * e2) / (2 * pq); d0 = (a * e1 + b * e2) / (2 * pq) - x0 / p; d2 = (a * (a * a - 3) * e1 + b * (b * b - 3) * e2) / (2 * pq) - x2 / p
    sm = pq < 1e-4; g = np.exp(-(p * p + q * q) / 2); return np.where(sm, g, x0), np.where(sm, (p * p + q * q - 3) * g, x2), d0, d2
def smooth(r, src, rs):
    """density and Laplacian at r of shells (radius, mass) smoothed with rs"""
    n = (2 * math.pi) ** -1.5 / rs ** 3; a, b, _, _ = ang(np.maximum(r, 1e-5 * rs)[:, None] / rs, np.maximum(src[0], 1e-6 * rs)[None] / rs); return n * (a @ src[1]), n / rs ** 2 * (b @ src[1])
_t, _w = np.polynomial.legendre.leggauss(8)
class Round:
    """round system at field radii r: ordinary matter = point + shells (bs, bm), cold = shells (cs, cm), cosmic means at redshift z on top (mean = True both, "cold" the cold part's only, False none). pull(F, m, foot) -> extra inward pulls (light and ordinary matter, cold)"""
    def __init__(s, r, point=0., bs=None, bm=None, cs=None, cm=None, z=0., mean=True, dl=.09, lo=None, hi=None, step=.3):
        s.r = np.atleast_1d(np.asarray(r, float)); src = [np.array([0.] * (point > 0)), np.array([point] * (point > 0))]; Rb = 0.
        if bs is not None: src = [np.append(src[0], bs), np.append(src[1], bm)]; Rb = bs[-1]
        mu = RHOB0 * (1 + z) ** 3 * (mean is True); mc = X5 * RHOB0 * (1 + z) ** 3 * bool(mean); lo = max(.0844, .1 * s.r.min()) if lo is None else lo; hi = (20 * s.r.max() if not mean else min(20 * s.r.max(), 60e3)) if hi is None else hi; s.dl = dl; s.W = []
        for rs in np.exp(np.arange(math.log(lo) + dl / 2, math.log(hi), dl)):
            top = min(Rb + 1.8 * rs, 10 * rs) if Rb else 1.8 * rs; ne = int(math.ceil(top / (step * 4 * rs))); e = np.linspace(0, top, ne + 1); x = (e[:-1, None] + (e[1] - e[0]) * (_t + 1) / 2).ravel(); wx = np.tile(_w * (e[1] - e[0]) / 2, ne); near = s.r < top + 8 * rs
            if not near.any(): continue
            b, qb = smooth(x, src, rs); k, qk = smooth(x, (cs, cm), rs) if cs is not None else (0 * x, 0 * x); p = s.r[near] / rs; pp = np.maximum(p, .02)[:, None]; _, _, d0, d2 = ang(pp, x[None] / rs); kk = 4 * math.pi * x * x * wx * (2 * math.pi) ** -1.5 / rs ** 4 * (p[:, None] / pp); s.W.append((rs, near, b + mu, qb, k + mc * (cs is not None), qk, kk * d0, kk * d2 / rs ** 2))
    def pull(s, F, m, foot, cut=None):
        o = np.zeros((2, len(s.r))); cut = CUT[foot] if cut is None else cut
        for rs, near, b, qb, k, qk, D0, D2 in s.W:
            g = min(max((math.log(rs / cut) if cut else 9) / s.dl + .5, 0), 1)
            if g == 0: continue
            Vb, Vq, Vk, Vqk = vari(F, m, foot, b, qb, k, qk, rs); f = -2 * math.pi * GK * 2 * rs * rs * s.dl * g; o[0, near] += f * (D0 @ Vb + D2 @ Vq)
            if F != "J0": o[1, near] += f * (D0 @ Vk + D2 @ Vqk)
        return o
