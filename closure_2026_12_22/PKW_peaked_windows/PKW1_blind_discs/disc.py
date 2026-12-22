"""PKW1: pull of the peaked window law for axisymmetric matter (NOTES.md, method 3). Units kpc, km/s, Msun.
Every smoothing is an exact Gaussian kernel (Bessel in the plane, error functions in height); no finite differences."""
import math
import numpy as np
from scipy.special import i0e, i1e, erf, erfc, erfcx
G = 4.30091e-6
CUT = 6.5
np.seterr(under="ignore")


class Res:                                              # f = 1 production, f = 2 doubled
    def __init__(s, f=1):
        s.f = f; s.n = 5 if f == 1 else 7; s.h = 1.0 if f == 1 else 0.7; s.dl = 0.15 / f; s.lo = 0.06 / f; s.hi = 30.0 * f


def gl(br, n):
    x, w = np.polynomial.legendre.leggauss(n); a, b = br[:-1, None], br[1:, None]
    return (0.5 * (a + b) + 0.5 * (b - a) * x).ravel(), (0.5 * (b - a) * w).ravel()


def panels(lo, hi, h, kinks=()):
    b = [np.linspace(lo, hi, max(int(math.ceil((hi - lo) / h - 1e-9)), 1) + 1)]
    k = np.asarray(kinks, float); b.append(k[(k > lo) & (k < hi)]); b = np.unique(np.concatenate(b))
    return b[np.concatenate([[True], np.diff(b) > 1e-9 * max(hi, 1e-9)])]


def gau(z, s): return np.exp(-z * z / (2 * s)) / math.sqrt(2 * math.pi * s)


def ker(R, Rp, s, deriv=False):
    """A = plane kernel (weight R' dR'), its 2-D Laplacian, and with deriv their d/dR."""
    R = R[:, None]; Rp = Rp[None, :]; z = R * Rp / s; ex = np.exp(-(R - Rp) ** 2 / (2 * s)) / s
    A = ex * i0e(z); B = ex * i1e(z); q = (R * R + Rp * Rp) / s ** 2 - 2 / s
    LA = q * A - 2 * R * Rp / s ** 2 * B
    if not deriv: return A, LA
    dA = -R / s * A + Rp / s * B; dB = -R / s * B + Rp / s * A - B / R
    return A, LA, dA, 2 * R / s ** 2 * A + q * dA - 2 * Rp / s ** 2 * B - 2 * R * Rp / s ** 2 * dB


# ---------------------------------------------------------------- height profiles, smoothed; each returns (V, V'')
class ExpZ:
    def __init__(s, h): s.h = h
    def __call__(s, z, v):
        z = np.abs(z); h = s.h; r = math.sqrt(2 * v); a, b = (v / h - z) / r, (v / h + z) / r; g = np.exp(-z * z / (2 * v))
        with np.errstate(over="ignore", invalid="ignore"):
            t1 = np.where(a > 0, g * erfcx(np.maximum(a, 0)), np.exp(np.minimum(v / (2 * h * h) - z / h, 700)) * erfc(np.minimum(a, 0)))
        V = (t1 + g * erfcx(b)) / (4 * h)
        return V, (V - gau(z, v)) / h ** 2


class SechZ:                                            # 1 / (2 zg cosh^2(z / zg))
    def __init__(s, zg): s.zg = zg
    def __call__(s, z, v):
        sg = math.sqrt(v); V = np.empty(len(z)); W = np.empty(len(z)); zg = s.zg
        for i, z0 in enumerate(z):
            lo, hi = max(z0 - 8 * sg, -20 * zg), min(z0 + 8 * sg, 20 * zg)
            if hi <= lo: V[i] = W[i] = 0; continue
            x, w = gl(panels(lo, hi, min(sg, 0.7 * zg)), 6); r = w / (2 * zg * np.cosh(x / zg) ** 2); g = gau(z0 - x, v)
            V[i] = r @ g; W[i] = r @ (g * ((z0 - x) ** 2 / v ** 2 - 1 / v))
        return V, W


class GauZ:
    def __init__(s, s0): s.s0 = s0
    def __call__(s, z, v): t = v + s.s0; g = gau(z, t); return g, g * (z * z / t ** 2 - 1 / t)


# ---------------------------------------------------------------- matter
class Sep:                                              # Sigma(R) x height profile
    def __init__(s, Sig, zprof, Rmax, kinks=()): s.Sig, s.zp, s.Rmax, s.k = Sig, zprof, Rmax, np.union1d(np.asarray(kinks, float), np.linspace(0, Rmax, 41))
    def fields(s, Rb, n, zn, v, res):
        sg = math.sqrt(v); V, W = s.zp(zn, v); a, L = [], []
        for R1, R2 in Rb:
            Rt, _ = gl(np.array([R1, R2]), n); lo, hi = max(R1 - 7.5 * sg, 0.0), min(R2 + 7.5 * sg, s.Rmax)
            if hi <= lo: a.append(np.zeros(n)); L.append(np.zeros(n)); continue
            x, w = gl(panels(lo, hi, res.h * sg, s.k), 6); A, LA = ker(Rt, x, v); f = w * x * s.Sig(x); a.append(A @ f); L.append(LA @ f)
        a, L = np.concatenate(a)[:, None], np.concatenate(L)[:, None]
        return a * V, L * V + a * W
    def mass(s): x, w = gl(panels(0, s.Rmax, s.Rmax / 400, s.k), 6); return float(2 * math.pi * np.sum(w * x * s.Sig(x)))


class Balls:                                            # round shells of constant density: sum of d_k x (r < a_k)
    def __init__(s, r_out, rho): s.a = np.asarray(r_out, float); s.d = np.asarray(rho, float) - np.append(rho[1:], 0.0)
    def fields(s, Rb, n, zn, v, res):
        Rt = np.concatenate([gl(np.array(b), n)[0] for b in Rb]); r = np.sqrt(Rt[:, None] ** 2 + zn[None, :] ** 2); sh = r.shape; r = r.ravel(); f = np.zeros(len(r)); L = np.zeros(len(r)); q = math.sqrt(2 * v)
        for a, d in zip(s.a, s.d):
            if d == 0: continue
            if a < 0.03 * math.sqrt(v):                        # far below the window: a Gaussian with the ball's second moment
                t = v + a * a / 5; g = d * 4 / 3 * math.pi * a ** 3 * (2 * math.pi * t) ** -1.5 * np.exp(-r * r / (2 * t)); f += g; L += g * (r * r / t ** 2 - 3 / t); continue
            m = r < a + 8 * math.sqrt(v); x = r[m]; g1, g2 = gau(x - a, v), gau(x + a, v)
            f[m] += d * (0.5 * (erf((x + a) / q) - erf((x - a) / q)) + v / x * (g2 - g1))
            L[m] += d * (a * ((x - a) * g1 + (x + a) * g2) / v - g1 + g2) / x
        return f.reshape(sh), L.reshape(sh)
    def mass(s): return float(np.sum(s.d * 4 / 3 * math.pi * s.a ** 3))


class Gen:                                              # any rho(R, |z|); breaks: panel edges fine enough for its structure
    def __init__(s, rho, Rk, zk): s.rho, s.Rk, s.zk = rho, np.asarray(Rk, float), np.asarray(zk, float)
    def fields(s, Rb, n, zn, v, res):
        sg = math.sqrt(v); z0, z1 = float(np.min(np.abs(zn))) if np.min(zn) * np.max(zn) > 0 else 0.0, float(np.max(np.abs(zn)))
        zs, wz = gl(panels(max(z0 - 7.5 * sg, 0), min(z1 + 7.5 * sg, s.zk[-1]), res.h * sg, s.zk), 6); f = np.zeros((n * len(Rb), len(zn))); L = f.copy()
        d1, d2 = zn[:, None] - zs[None, :], zn[:, None] + zs[None, :]; g1, g2 = gau(d1, v), gau(d2, v)
        V = wz * (g1 + g2); W = wz * (g1 * (d1 ** 2 / v ** 2 - 1 / v) + g2 * (d2 ** 2 / v ** 2 - 1 / v))
        for i, (R1, R2) in enumerate(Rb):
            Rt, _ = gl(np.array([R1, R2]), n); lo, hi = max(R1 - 7.5 * sg, 0.0), min(R2 + 7.5 * sg, s.Rk[-1])
            if hi <= lo: continue
            x, w = gl(panels(lo, hi, res.h * sg, s.Rk), 6); A, LA = ker(Rt, x, v); q = s.rho(x[:, None], zs[None, :]) * (w * x)[:, None]; k = slice(i * n, (i + 1) * n)
            aq, lq = A @ q, LA @ q; f[k] = aq @ V.T; L[k] = lq @ V.T + aq @ W.T
        return f, L


# ---------------------------------------------------------------- the law
def source(rho, L, s, a0, law):
    """(F_rho, F_L) of the added term; law = ('m', m, E) or ('N',) for e = w = 1 or ('C',) for e = 1, w = c uncut."""
    r = np.maximum(rho, 1e-290)
    if law[0] == "N": return 2 * rho, 0 * rho
    if law[0] == "C": return -s * L / 3, -s * rho / 3        # rho^2 c = -s rho L / 3
    _, m, ef = law; e, h = ef(G * r * math.sqrt(s) / a0)
    if m == 0: return r * (2 * e + h), 0 * r
    c = np.maximum(-s * L / (3 * r), 0); w1 = c ** (m - 1); wp = m * w1; w = w1 * c
    return r * ((2 * e + h) * w - e * c * wp), -(s / 3) * r * e * wp


def blocks(Rd, sg, res):                                # target panels covering +-CUT sigma around every wanted radius
    lo, hi = np.maximum(Rd - CUT * sg, 0), Rd + CUT * sg; o = np.argsort(lo); iv = []
    for a, b in zip(lo[o], hi[o]):
        if iv and a <= iv[-1][1]: iv[-1][1] = max(iv[-1][1], b)
        else: iv.append([a, b])
    out = []
    for a, b in iv: p = panels(a, b, res.h * sg); out += list(zip(p[:-1], p[1:]))
    return out


def sigmas(smin, smax, res): n = int(math.ceil(math.log(smax / smin) / res.dl)); return smin * np.exp(np.arange(n + 1) * res.dl)


def pull(parts, mixes, jobs, Rd, res, smin, smax, z0=None, keep=False):
    """parts: matter; mixes: list of coefficient rows; jobs: list of (mix index, a0, law). In the plane (z0 None): inward radial pull at Rd,
    array (jobs, radii). With z0: downward pull at (Rd, z0)."""
    Rd = np.asarray(Rd, float); S = sigmas(smin * res.lo / 0.06, smax * res.hi / 30.0, res); out = np.zeros((len(S), len(jobs), len(Rd)))
    for i, sg in enumerate(S):
        s = sg * sg; Rb = blocks(Rd, sg, res); Rn, wR = gl_blocks(Rb, res.n)
        if z0 is None: zn, wz = gl(panels(0, CUT * sg, res.h * sg), res.n); wz = 2 * wz; dz = zn
        else: zn, wz = gl(panels(z0 - CUT * sg, z0 + CUT * sg, res.h * sg), res.n); dz = z0 - zn
        F = [p.fields(Rb, res.n, zn, s, res) for p in parts]
        B = wz * gau(dz, s); B2 = B * (dz ** 2 / s ** 2 - 1 / s); idx = [np.abs(Rn - r) <= (CUT + 1.01) * sg for r in Rd]; KR = []
        for r, m in zip(Rd, idx):
            A, LA, dA, dLA = ker(np.array([r]), Rn[m], s, True); w = wR[m] * Rn[m]; KR.append((w * A[0], w * LA[0], w * dA[0], w * dLA[0]))
        if z0 is not None: Bz = B * (-dz / s); B2z = B * (-(dz ** 3) / s ** 3 + 3 * dz / s ** 2)
        for j, (k, a0, law) in enumerate(jobs):
            rho = sum(c * f[0] for c, f in zip(mixes[k], F)); L = sum(c * f[1] for c, f in zip(mixes[k], F)); q, p = source(rho, L, s, a0, law)
            if z0 is None: v = q @ B + p @ B2, p @ B; val = [K[2] @ v[0][m] + K[3] @ v[1][m] for K, m in zip(KR, idx)]
            else: v = q @ Bz + p @ B2z, p @ Bz; val = [K[0] @ v[0][m] + K[1] @ v[1][m] for K, m in zip(KR, idx)]
            out[i, j] = -2 * math.pi * G * np.array(val) * 2 * s
    w = np.full(len(S), math.log(S[1] / S[0])); w[0] *= .5; w[-1] *= .5
    tot = np.tensordot(w, out, axes=1)
    for j, (_, _, law) in enumerate(jobs): tot[j] += out[-1, j] / (3.0 if law[0] != "m" else 2.0)      # far windows fall as sigma^-3 (Newton) or sigma^-2 (deep law)
    return (tot, S, out) if keep else tot


def gl_blocks(Rb, n):
    x, w = np.polynomial.legendre.leggauss(n); b = np.array(Rb); a, c = b[:, :1], b[:, 1:]
    return (0.5 * (a + c) + 0.5 * (c - a) * x).ravel(), (0.5 * (c - a) * w).ravel()


# ---------------------------------------------------------------- separate round program (own smoothing on lines through the centre)
def round_pull(r, rho_s, a0, law, S, n=8, h=0.5):
    """inward pull at radii r for round matter; rho_s(x, s) -> (smoothed density, its Laplacian). Direct sum over windows."""
    r = np.asarray(r, float); out = np.zeros((len(S), len(r)))
    for i, sg in enumerate(S):
        s = sg * sg
        for j, x in enumerate(r):
            p = panels(max(x - 8 * sg, 0), x + 8 * sg, h * sg, [math.sqrt(3) * sg]); y, w = gl(p, n); f, L = rho_s(y, s); q, l = source(f, L, s, a0, law); a = w * y
            def odd(d):                                  # d-th derivative of the odd-extended line kernel at x
                H = [lambda t: 1 + 0 * t, lambda t: -t / s, lambda t: t * t / s ** 2 - 1 / s, lambda t: -t ** 3 / s ** 3 + 3 * t / s ** 2][d]
                t1, t2 = x - y, x + y; return H(t1) * gau(t1, s) - H(t2) * gau(t2, s)
            P0 = a @ (q * odd(0) + l * odd(2)); P1 = a @ (q * odd(1) + l * odd(3)); out[i, j] = -2 * math.pi * G * (P1 / x - P0 / x ** 2) * 2 * s
    w = np.full(len(S), math.log(S[1] / S[0])); w[0] *= .5; w[-1] *= .5
    return w @ out + out[-1] / (3.0 if law[0] != "m" else 2.0)
