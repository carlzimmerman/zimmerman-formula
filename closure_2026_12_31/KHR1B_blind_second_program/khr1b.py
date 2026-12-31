#!/usr/bin/env python3
"""KHR1B: blind second program for KHR1 part A.

Written from LTF1's RULES.md (sections 1 to 4 and 6) and the brief's two changes alone:
 (a) the middle is the mean place and velocity of ALL bits within 10 kpc (mass weighted);
 (b) the galaxy's cold charge is laid on the law out to the radius r_e where the mean
     density of stars + cold charge falls to 200 rho_m (1 + z_f)^3, z_f = 1.

Usage:
  python3 -B khr1b.py run SET GAL ORB N DRAW OUT.json [nomeet] [broken]
  python3 -B khr1b.py body                      (prints the laid cold mass and edge)
Units kpc, km/s, Msun. See PLAN.md for every choice the rules leave open.
"""
import sys, os, json, time, math, random
import numpy as np
import scipy.fft as sfft
from scipy.spatial import cKDTree

# ---------------------------------------------------------------- constants
G = 4.30197e-6
A0 = 3490.54
GYR = 1.022712                      # 1 billion years in kpc/(km/s)
D0 = 0.0740741
EPS = 0.003
BW = 0.0752
KMEET = 2.0889e-5
NSTAR = 8000
SOFT = 0.3
RHO_M = 0.315 * 2.7754e11 * 0.674 ** 2 / 1e9
ZF = 1.0
RHO_EDGE = 200.0 * RHO_M * (1.0 + ZF) ** 3
RE_CUT = 3200.0                     # E taken as nil beyond this R for the cluster's own part
W_REST = 1.0 / 6.0
GAL = {"3e10": (3e10, 3.0), "1e11": (1e11, 5.0)}
ST_G, ST_C, ST_X = 0, 1, 2
FOURPIG = 4.0 * math.pi * G
FPRE = A0 * A0 / FOURPIG            # a0^2 / (4 pi G)


# ---------------------------------------------------------------- the push and the wall
def Efun(D):
    D = np.asarray(D, dtype=float)
    out = np.zeros_like(D)
    m = D > D0
    if np.any(m):
        Dm = D[m]
        b = 1.0 + EPS - Dm
        root = 2.0 * Dm / (b + np.sqrt(b * b + 4.0 * EPS * Dm))
        out[m] = np.minimum((Dm - D0) / EPS, root)
    return out


def E_scalar(D):
    if D <= D0:
        return 0.0
    b = 1.0 + EPS - D
    return min((D - D0) / EPS, 2.0 * D / (b + math.sqrt(b * b + 4.0 * EPS * D)))


_UD = np.concatenate([np.linspace(0.0, 0.5, 500001), np.geomspace(0.5, 1e5, 200001)[1:]])
_UE = Efun(_UD)
_UV = np.concatenate([[0.0], np.cumsum(0.5 * (_UE[1:] + _UE[:-1]) * np.diff(_UD))])


def Ufun(D):
    return np.interp(D, _UD, _UV)


def Sfun(D):
    t = np.clip(2.0 * np.asarray(D, float) / D0 - 1.0, 0.0, 1.0)
    return t * t * (3.0 - 2.0 * t)


def bSp(D):
    t = np.clip(2.0 * np.asarray(D, float) / D0 - 1.0, 0.0, 1.0)
    return 12.0 * BW * t * (1.0 - t) / D0


# ---------------------------------------------------------------- the galaxy's body
def star_mass_in(r, Ms, a):
    rc = 60.0 * a
    Xc = (rc / (rc + a)) ** 2
    return Ms * np.minimum((r / (r + a)) ** 2 / Xc, 1.0)


def D_on_law(g):
    """D from E - D = g and D = max(D0, E/(1+E)) + eps E (bisection in E)."""
    g = np.asarray(g, float)
    lo = np.zeros_like(g)
    hi = (g + 1.0) / (1.0 - EPS) + 1.0
    for _ in range(100):
        E = 0.5 * (lo + hi)
        f = E - g - np.maximum(D0, E / (1.0 + E)) - EPS * E
        neg = f < 0
        lo = np.where(neg, E, lo)
        hi = np.where(neg, hi, E)
    E = 0.5 * (lo + hi)
    return E - g


def cold_body(gal):
    """Cold charge at rest on the law, ending at r_e (rule (b) of the brief)."""
    Ms, Re = GAL[gal]
    a = Re / 1.8153
    r = np.geomspace(1e-4, 3000.0, 300001)
    Mst = star_mass_in(r, Ms, a)
    D = D_on_law(G * Mst / (r * r * A0))
    Mc = np.maximum.accumulate(D * A0 * r * r / G)
    dens = (Mst + Mc) / (4.0 / 3.0 * math.pi * r ** 3)
    below = dens <= RHO_EDGE
    i = int(np.argmax(below))
    if not below[i]:
        raise RuntimeError("edge not found")
    # refine between i-1 and i (log-linear in density)
    l1, l2 = math.log(dens[i - 1]), math.log(dens[i])
    fr = (l1 - math.log(RHO_EDGE)) / (l1 - l2)
    re = math.exp(math.log(r[i - 1]) + fr * (math.log(r[i]) - math.log(r[i - 1])))
    Mce = float(np.interp(re, r, Mc))
    keep = r < re
    rt = np.concatenate([[0.0], r[keep], [re]])
    Mt = np.concatenate([[0.0], Mc[keep], [Mce]])
    return dict(re=re, Mcold=Mce, r=rt, M=Mt, Ms=Ms, Re=Re, a=a)


# ---------------------------------------------------------------- the cluster
class Cluster:
    LR = np.array([50, 150, 250, 400, 600, 720, 960, 1360, 2000], float)
    LV = {"P": [0, 0.0015, 0.0126, 0.0534, 0.2683, 0.297, 0.371, 0.440, 0.611],
          "J": [0, 0.0015, 0.0126, 0.0534, 0.2683, 0.275, 0.347, 0.463, 0.605]}
    CR = np.array([50, 150, 250, 400, 600, 720], float)
    CV = np.array([0.388, 0.2962, 0.0861, 0.0657, 0.0566, 0.0])

    def __init__(self, SET):
        self.rs = 320.0
        self.M0 = 5e14 / (math.log(6.0) - 5.0 / 6.0)
        self.LVs = np.array(self.LV[SET], float)
        R = np.geomspace(1e-2, 1e6, 40001)
        self.lR = np.log(R)
        self.R = R
        rho = self.rho(R)
        M = self.Mass(R)
        # Jeans, isotropic: sigma^2 rho = int_R^inf rho G M / r^2 dr
        f = rho * G * M / R ** 2
        seg = 0.5 * (f[1:] + f[:-1]) * np.diff(R)
        tail = np.zeros_like(R)
        tail[:-1] = np.cumsum(seg[::-1])[::-1]
        self.sig = np.sqrt(tail / rho)
        cold = 6.0 / 7.0 * rho
        fL = self.fL(R)
        fC = self.fC(R)

        def cum(fr):
            g = 4.0 * math.pi * R * R * cold * fr
            c = np.concatenate([[0.0], np.cumsum(0.5 * (g[1:] + g[:-1]) * np.diff(R))])
            return c + 6.0 / 7.0 * fr[0] * self.Mass(R[0])
        self.ML = cum(fL)
        self.MC = cum(fC)
        self.D0t = G * self.ML / (R * R * A0)
        self.Dct = G * self.MC / (R * R * A0)
        inside = (R < RE_CUT).astype(float)
        Etot = Efun(self.D0t + self.Dct) * inside
        fH = A0 * (Etot - bSp(self.Dct))
        fY = A0 * Etot

        def rcum(ff):
            s = 0.5 * (ff[1:] + ff[:-1]) * np.diff(R)
            out = np.zeros_like(R)
            out[:-1] = np.cumsum(s[::-1])[::-1]
            return out
        self.HLt = rcum(fH)
        self.ylt = rcum(fY)
        self.pushC_t = fH           # a0 [E(D0+Dc) - b S'(Dc)] outward on C
        self.pushG_t = A0 * Efun(self.D0t)

    def rho(self, R):
        x = R / self.rs
        return self.M0 / (4.0 * math.pi * self.rs ** 3) / (x * (1.0 + x) ** 2)

    def Mass(self, R):
        x = R / self.rs
        return self.M0 * (np.log1p(x) - x / (1.0 + x))

    def Phi(self, R):
        x = R / self.rs
        return -G * self.M0 * np.log1p(x) / R

    def fL(self, R):
        return np.interp(R, self.LR, self.LVs)

    def fC(self, R):
        return np.interp(R, self.CR, self.CV)

    def tab(self, t, R):
        return np.interp(np.log(np.maximum(R, 1e-2)), self.lR, t)

    def vcirc(self, R):
        R = np.maximum(R, 1e-3)
        return np.sqrt(G * self.Mass(R) / R)


def orbit_start(cl, ORB):
    if ORB == "alone":
        return np.zeros(3), np.zeros(3)
    if ORB == "round500":
        Ra = 500.0
        return np.array([Ra, 0, 0.0]), np.array([0, float(cl.vcirc(Ra)), 0.0])
    ra, rp = {"o1500_300": (1500.0, 300.0), "o1000_150": (1000.0, 150.0)}[ORB]
    v2 = 2.0 * (cl.Phi(ra) - cl.Phi(rp)) / ((ra / rp) ** 2 - 1.0)
    return np.array([ra, 0, 0.0]), np.array([0, math.sqrt(v2), 0.0])


# ---------------------------------------------------------------- nested isolated grids
class Nest:
    """Grids centred on the middle, each 'ratio' times finer than the last, isolated
    (zero-padded) FFT convolutions with the softened kernel x/(r^2+s^2)^(3/2)."""

    BUF = float(os.environ.get("KHR1B_BUF", "0.0"))

    def __init__(self, n=32, W0=1280.0, nlev=6, ratio=4):
        self.n, self.L, self.ratio = n, nlev, ratio
        self.W = [W0 / ratio ** l for l in range(nlev)]
        self.h = [2.0 * w / n for w in self.W]
        self.s = [max(SOFT, h) for h in self.h]
        n2 = 2 * n
        self.shape2 = (n2, n2, n2)
        off = np.arange(n2)
        off = np.where(off < n, off, off - n2).astype(float)
        self.kD = []
        self.kT = []
        sub = (np.arange(8) + 0.5) / 8.0 - 0.5
        SX, SY, SZ = [u.ravel() for u in np.meshgrid(sub, sub, sub, indexing="ij")]
        for l in range(nlev):
            h = self.h[l]
            x = off * h
            X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
            kd = self._kernels(X, Y, Z, h)
            # near offsets: the kernels averaged over the source cell (8^3 points)
            near = np.nonzero((np.abs(off) <= 2))[0]
            for i in near:
                for j in near:
                    for k in near:
                        ux, uy, uz = X[i, j, k] + h * SX, Y[i, j, k] + h * SY, Z[i, j, k] + h * SZ
                        sv = self._kernels(ux, uy, uz, h)
                        for key in sv:
                            kd[key][i, j, k] = sv[key].mean()
            # the cell itself: vector kernel 0 by symmetry; push tensor exactly a0 delta_ij / 3
            for key in kd:
                kd[key][0, 0, 0] = 0.0
            for c in range(3):
                kd[(c, c)][0, 0, 0] = A0 / 3.0
            self.kD.append([sfft.rfftn(kd[c], workers=1) for c in range(3)])
            T = {}
            for i in range(3):
                for j in range(i, 3):
                    T[(i, j)] = sfft.rfftn(kd[(i, j)], workers=1)
                    T[(j, i)] = T[(i, j)]
            self.kT.append(T)
        c, q = n // 2, n // (2 * ratio)
        cm = np.zeros((n, n, n), bool)
        cm[c - q:c + q, c - q:c + q, c - q:c + q] = True
        self.cmask = cm.ravel()
        self.cellpos = []
        for l in range(nlev):
            xc = (np.arange(n) + 0.5) * self.h[l] - self.W[l]
            X, Y, Z = np.meshgrid(xc, xc, xc, indexing="ij")
            self.cellpos.append(np.stack([X.ravel(), Y.ravel(), Z.ravel()], axis=1))
        self.xw = {}
        for m in range(nlev):
            for l in range(m):
                self.xw[(l, m)] = self.cic(l, self.cellpos[m])
        self.vol = [h ** 3 for h in self.h]

    @staticmethod
    def _kernels(X, Y, Z, h):
        """D kernel (G/a0) u/(u^2+0.3^2)^(3/2) per unit mass, and the push tensor
        a0 h^3 d_i d_j G with G = -1/(4 pi r), d_i d_j G = (delta_ij r^2 - 3 u_i u_j)/(4 pi r^5)."""
        r2 = X * X + Y * Y + Z * Z
        out = {}
        inv3 = (r2 + SOFT ** 2) ** -1.5
        U = (X, Y, Z)
        for c in range(3):
            out[c] = G / A0 * U[c] * inv3
        with np.errstate(divide="ignore", invalid="ignore"):
            inv5 = np.where(r2 > 0, r2, np.inf) ** -2.5
        pre = A0 * h ** 3 / (4.0 * math.pi)
        for i in range(3):
            for j in range(i, 3):
                t = -3.0 * U[i] * U[j] * inv5
                if i == j:
                    t = t + r2 * inv5
                out[(i, j)] = pre * t
        return out

    def level_of(self, p):
        a = np.max(np.abs(p), axis=1)
        lev = np.full(len(p), -1, dtype=np.int64)
        for l in range(self.L):
            lev[a < self.W[l] - 2.0 * self.h[l]] = l
        return lev

    def level_eval(self, p):
        """Where gravity is read: a level is used only BUF coarser cells inside its deposit box,
        so that bits just outside a finer box are never read at the coarser grid's resolution."""
        a = np.max(np.abs(p), axis=1)
        lev = np.full(len(p), -1, dtype=np.int64)
        for l in range(self.L):
            b = self.W[l] - 2.0 * self.h[l] - (self.BUF * self.h[l - 1] if l > 0 else 0.0)
            lev[a < b] = l
        return lev

    def cic(self, l, p):
        n = self.n
        u = (p + self.W[l]) / self.h[l] - 0.5
        i0 = np.floor(u).astype(np.int64)
        f = u - i0
        np.clip(i0, 0, n - 2, out=i0)
        P = len(p)
        idx = np.empty((P, 8), np.int64)
        w = np.empty((P, 8))
        k = 0
        for dx in (0, 1):
            wx = f[:, 0] if dx else 1.0 - f[:, 0]
            for dy in (0, 1):
                wy = f[:, 1] if dy else 1.0 - f[:, 1]
                for dz in (0, 1):
                    wz = f[:, 2] if dz else 1.0 - f[:, 2]
                    idx[:, k] = ((i0[:, 0] + dx) * n + (i0[:, 1] + dy)) * n + (i0[:, 2] + dz)
                    w[:, k] = wx * wy * wz
                    k += 1
        return idx, w

    def cic_grad(self, l, p):
        """Derivatives of the CIC weights with respect to the bit's place, (P, 8, 3)."""
        n = self.n
        h = self.h[l]
        u = (p + self.W[l]) / h - 0.5
        i0 = np.floor(u).astype(np.int64)
        f = u - i0
        np.clip(i0, 0, n - 2, out=i0)
        P = len(p)
        dw = np.empty((P, 8, 3))
        k = 0
        for dx in (0, 1):
            wx = f[:, 0] if dx else 1.0 - f[:, 0]
            gx = (1.0 if dx else -1.0) / h
            for dy in (0, 1):
                wy = f[:, 1] if dy else 1.0 - f[:, 1]
                gy = (1.0 if dy else -1.0) / h
                for dz in (0, 1):
                    wz = f[:, 2] if dz else 1.0 - f[:, 2]
                    gz = (1.0 if dz else -1.0) / h
                    dw[:, k, 0] = gx * wy * wz
                    dw[:, k, 1] = wx * gy * wz
                    dw[:, k, 2] = wx * wy * gz
                    k += 1
        return dw

    def restrict(self, l, m, V):
        """Transpose of interpolating grid l to the cells of grid m: V (n^3, 3) on m -> grid l."""
        idx, w = self.xw[(l, m)]
        n3 = self.n ** 3
        out = np.empty((n3, 3))
        for c in range(3):
            out[:, c] = np.bincount(idx.ravel(), weights=(w * V[:, c][:, None]).ravel(), minlength=n3)
        return out

    def Y_from_src(self, l, src):
        """Y(x) = a0^2/(4 pi G) sum_cells src . K_D(x - x_c), src = V' times the cell volume."""
        n = self.n
        acc = None
        for c in range(3):
            S = self.fft(src[:, c].reshape(n, n, n)) * self.kD[l][c]
            acc = S if acc is None else acc + S
        return sfft.irfftn(acc, s=self.shape2, workers=1)[:n, :n, :n].ravel() * FPRE

    def dep(self, idx, w, m):
        n3 = self.n ** 3
        return np.bincount(idx.ravel(), weights=(w * m[:, None]).ravel(), minlength=n3).reshape(self.n, self.n, self.n)

    @staticmethod
    def interp(F, idx, w):
        # F: (c, n^3)
        return np.einsum("cpk,pk->pc", F[:, idx], w)

    def fft(self, a):
        return sfft.rfftn(a, s=self.shape2, workers=1)

    def vec_from_spec(self, l, S):
        n = self.n
        out = np.empty((3, n ** 3))
        for c in range(3):
            out[c] = sfft.irfftn(S * self.kD[l][c], s=self.shape2, workers=1)[:n, :n, :n].ravel()
        return out

    def grad_phi(self, l, S):
        """D-like field of the deposit with spectrum S: (G/a0) sum m x/(r^2+s^2)^(3/2), (3, n^3)."""
        return self.vec_from_spec(l, S)

    def y_from_V(self, l, V):
        """grad y with y = a0 sum_cells V . grad G_s h^3, by the exact second-derivative kernel."""
        n = self.n
        SV = [self.fft(V[c].reshape(n, n, n)) for c in range(3)]
        out = np.empty((3, n ** 3))
        T = self.kT[l]
        for j in range(3):
            acc = SV[0] * T[(0, j)] + SV[1] * T[(1, j)] + SV[2] * T[(2, j)]
            out[j] = sfft.irfftn(acc, s=self.shape2, workers=1)[:n, :n, :n].ravel()
        return out, None


# ---------------------------------------------------------------- shapes (set J)
def S2_of(h, n):
    a = np.where(np.abs(n[:, :1]) < 0.9, np.array([[1.0, 0, 0]]), np.array([[0, 1.0, 0]]))
    e1 = a - np.sum(a * n, axis=1)[:, None] * n
    e1 /= np.linalg.norm(e1, axis=1)[:, None]
    e2 = np.cross(n, e1)
    Q = np.stack([e1, e2, n], axis=2)
    hp = np.einsum("pji,pjk,pkl->pil", Q, h, Q)
    H00, H11, H01 = hp[:, 0, 0], hp[:, 1, 1], 0.5 * (hp[:, 0, 1] + hp[:, 1, 0])
    k0, k1 = 0.5 * (hp[:, 0, 2] + hp[:, 2, 0]), 0.5 * (hp[:, 1, 2] + hp[:, 2, 1])
    det = H00 * H11 - H01 * H01
    tr = H00 + H11
    q = (H11 * k0 * k0 - 2.0 * H01 * k0 * k1 + H00 * k1 * k1) / det
    return (tr * tr - 4.0 * det) / (8.0 * det) + q / (2.0 * (hp[:, 2, 2] - q))


def S2_and_P(h, n, d=1e-6):
    S2 = S2_of(h, n)
    P = np.empty_like(h)
    for j in range(3):
        for k in range(3):
            hp = h.copy()
            hm = h.copy()
            hp[:, j, k] += d
            hm[:, j, k] -= d
            hp = 0.5 * (hp + np.transpose(hp, (0, 2, 1)))
            hm = 0.5 * (hm + np.transpose(hm, (0, 2, 1)))
            P[:, j, k] = (S2_of(hp, n) - S2_of(hm, n)) / (2.0 * d)
    return S2, P


# ---------------------------------------------------------------- spheres, heights, held
RG = np.geomspace(1e-2, 3e4, 900)


def rev_cum(f, x):
    s = 0.5 * (f[1:] + f[:-1]) * np.diff(x)
    out = np.zeros_like(x)
    out[:-1] = np.cumsum(s[::-1])[::-1]
    return out


def mass_profile(r, m):
    o = np.argsort(r)
    cm = np.cumsum(m[o])
    k = np.searchsorted(r[o], RG, side="right")
    return np.where(k > 0, cm[np.maximum(k - 1, 0)], 0.0)


def held_mask(r, u2, mass, hv):
    r = np.maximum(r, 1e-6)
    o = np.argsort(r)
    rs, ms, u2s, hs = r[o], mass[o], u2[o], hv[o]
    k = np.ones(len(r), bool)
    for _ in range(500):
        mk = ms * k
        inner = np.cumsum(mk) - mk
        ot = mk / rs
        outer = np.cumsum(ot[::-1])[::-1] - ot
        phi = -G * (inner / rs + outer)
        nk = k & (0.5 * u2s + phi + hs < 0.0)
        if np.array_equal(nk, k):
            break
        k = nk
    out = np.empty(len(r), bool)
    out[o] = k
    return out


# ---------------------------------------------------------------- meetings
class Ctx:
    """Everything a round of meetings needs, as Python lists for speed."""
    pass


def _rest(c, b):
    s = c.st[b]
    v = c.v[b]
    if s == ST_G:
        dx, dy, dz = v[0] - c.vm[0], v[1] - c.vm[1], v[2] - c.vm[2]
        lim = c.vcg[b] * W_REST
        return dx * dx + dy * dy + dz * dz <= lim * lim
    if s == ST_C:
        lim = c.vcc[b] * W_REST
        return v[0] * v[0] + v[1] * v[1] + v[2] * v[2] <= lim * lim
    return False


def _may(c, b, k):
    if k == ST_G:
        return c.held[b]
    return c.cluster and not c.held[b]


def _H(c, b, k):
    return c.Hg[b] if k == ST_G else c.Hc[b]


def _depth(c, b):
    return c.yg[b] if c.st[b] == ST_G else c.yc[b]


def _apply_pair(c, i, j, w, wn, wpn):
    vi, vj = c.v[i], c.v[j]
    f = wpn / wn
    for a in range(3):
        V = 0.5 * (vi[a] + vj[a])
        vi[a] = V + 0.5 * f * w[a]
        vj[a] = V - 0.5 * f * w[a]


def _apply_cl(c, i, vp, w, wn, wpn):
    vi = c.v[i]
    f = wpn / wn
    for a in range(3):
        vi[a] = 0.5 * (vi[a] + vp[a]) + 0.5 * f * w[a]


def _book(c, wn, wpn, lost, paid):
    c.led_dw += (wn * wn - wpn * wpn) / 4.0
    c.led_lost += lost
    c.led_paid += paid
    c.led_err = max(c.led_err, abs((wn * wn - wpn * wpn) / 4.0 - lost - paid))


def own_pair(c, i, j):
    """Rules 1 to 4. Returns a short tag of what happened."""
    si, sj = c.st[i], c.st[j]
    if si == ST_X and sj == ST_X:
        return "XX"
    vi, vj = c.v[i], c.v[j]
    w = [vi[0] - vj[0], vi[1] - vj[1], vi[2] - vj[2]]
    wn = math.sqrt(w[0] * w[0] + w[1] * w[1] + w[2] * w[2])
    if si == ST_X or sj == ST_X:
        x, k = (i, sj) if si == ST_X else (j, si)
        if wn >= 375.0 or not _may(c, x, k):
            return "2none"
        Hk = _H(c, x, k)
        pay = 4.0 * max(Hk, 0.0)
        w2 = (0.85 * wn) ** 2 - pay
        if w2 < 0.0:
            return "2none"
        wpn = math.sqrt(w2)
        if wn > 0:
            _apply_pair(c, i, j, w, wn, wpn)
        c.st[x] = k
        _book(c, wn, wpn, (1 - 0.85 ** 2) * wn * wn / 4.0, pay / 4.0)
        if wn > 30.0:
            c.reset.add(i); c.reset.add(j)
        return "2heal"
    if wn < 750.0:
        if si != sj and (_rest(c, i) or _rest(c, j)):
            return "3a"
        if c.setP and wn * wn < 0.2 * 0.5 * (_depth(c, i) + _depth(c, j)):
            return "3b"
        changed = False
        if wn > 0:
            _apply_pair(c, i, j, w, wn, 0.85 * wn)
            _book(c, wn, 0.85 * wn, (1 - 0.85 ** 2) * wn * wn / 4.0, 0.0)
            changed = True
        tag = "3c"
        if si != sj:
            fi = _H(c, i, si) - _H(c, i, sj)
            fj = _H(c, j, sj) - _H(c, j, si)
            b, fall, to = (i, fi, sj) if fi >= fj else (j, fj, si)
            if fall > 0 and _may(c, b, to):
                c.st[b] = to
                changed = True
                tag = "3c_over"
        if changed and wn > 30.0:
            c.reset.add(i); c.reset.add(j)
        return tag
    movers = [b for b in (i, j) if not _rest(c, b)]
    if not movers:
        return "4rest"
    cost = sum(max(-_H(c, b, c.st[b]), 0.0) for b in movers)
    if wn * wn / 4.0 < cost:
        return "4none"
    wpn = math.sqrt(wn * wn - 4.0 * cost)
    _apply_pair(c, i, j, w, wn, wpn)
    for b in movers:
        c.st[b] = ST_X
    _book(c, wn, wpn, 0.0, cost)
    c.reset.add(i); c.reset.add(j)
    return "4break"


def cl_meet(c, i, rnd):
    """Rules 5 to 8 with a partner drawn from the cluster's charge at R."""
    fL, fC = c.fL[i], c.fC[i]
    fO = c.fO
    u = rnd.random()
    if u < fL:
        kind = "L"
    elif u < fL + fC:
        kind = "C"
    elif u < fL + fC + fO:
        kind = "O"
    else:
        kind = "X"
    sg = c.sig[i] * (1.25 if kind == "L" else 1.0)
    vp = [rnd.gauss(0.0, sg), rnd.gauss(0.0, sg), rnd.gauss(0.0, sg)]
    c.last_vp = vp
    c.last_kind = kind
    vi = c.v[i]
    w = [vi[0] - vp[0], vi[1] - vp[1], vi[2] - vp[2]]
    wn = math.sqrt(w[0] * w[0] + w[1] * w[1] + w[2] * w[2])
    s = c.st[i]
    if s == ST_X:
        if kind in ("L", "C") and wn < 375.0:
            if kind == "C":
                if not _may(c, i, ST_C):
                    return kind + "5none"
                k = ST_C
            else:
                k = ST_G if c.held[i] else ST_C
                if not _may(c, i, k):
                    return kind + "5none"
            pay = 4.0 * max(_H(c, i, k), 0.0)
            w2 = (0.85 * wn) ** 2 - pay
            if w2 < 0:
                return kind + "5none"
            wpn = math.sqrt(w2)
            if wn > 0:
                _apply_cl(c, i, vp, w, wn, wpn)
            c.st[i] = k
            _book(c, wn, wpn, (1 - 0.85 ** 2) * wn * wn / 4.0, pay / 4.0)
            if wn > 30:
                c.reset.add(i)
            return kind + "5heal"
        return kind + "5none"
    if kind == "X":
        if wn < 375.0 and wn > 0:
            _apply_cl(c, i, vp, w, wn, 0.85 * wn)
            _book(c, wn, 0.85 * wn, (1 - 0.85 ** 2) * wn * wn / 4.0, 0.0)
            if wn > 30:
                c.reset.add(i)
            return "X6"
        return "X6none"
    if kind == "L":
        pm = True
    elif kind == "C":
        pm = (vp[0] ** 2 + vp[1] ** 2 + vp[2] ** 2) > (c.vcc[i] * W_REST) ** 2
    else:
        pm = rnd.random() < c.movshare
    bm = not _rest(c, i)
    if wn < 750.0:
        touch = kind == "L" or (s == ST_C and kind == "C") or (bm and pm)
        if not touch:
            return kind + "7none"
        if c.setP:
            dp = c.yl[i] if kind in ("L", "C") else _depth(c, i)
            if wn * wn < 0.2 * 0.5 * (_depth(c, i) + dp):
                return kind + "7limit"
        changed = False
        if wn > 0:
            _apply_cl(c, i, vp, w, wn, 0.85 * wn)
            _book(c, wn, 0.85 * wn, (1 - 0.85 ** 2) * wn * wn / 4.0, 0.0)
            changed = True
        tag = kind + "7touch"
        if s == ST_G and kind == "C" and c.Hc[i] < c.Hg[i] and _may(c, i, ST_C):
            c.st[i] = ST_C
            changed = True
            tag = kind + "7over"
        if changed and wn > 30:
            c.reset.add(i)
        return tag
    if not bm:
        return kind + "8rest"
    own = max(-_H(c, i, s), 0.0)
    if kind == "L" or not pm:
        pc = 0.0
    elif kind == "O":
        pc = own
    else:
        pc = math.inf
    cost = own + pc
    if wn * wn / 4.0 < cost:
        return kind + "8none"
    wpn = math.sqrt(wn * wn - 4.0 * cost)
    _apply_cl(c, i, vp, w, wn, wpn)
    c.st[i] = ST_X
    _book(c, wn, wpn, 0.0, cost)
    c.reset.add(i)
    return kind + "8break"


def own_draws(pc, m, hT, rng):
    """Who meets whom among the galaxy's own cold bits in a time hT."""
    N = len(pc)
    dd, nn = cKDTree(pc).query(pc, k=17)
    r16 = np.maximum(dd[:, 16], 0.3)
    rho = 15.0 * m / (4.0 / 3.0 * math.pi * r16 ** 3)
    p = 1.0 - np.exp(-KMEET * rho * hT)
    meet = np.nonzero(rng.uniform(0, 1, N) < p)[0]
    rng.shuffle(meet)
    pick = rng.integers(1, 17, len(meet))
    return meet, nn[meet, pick], rho


# ---------------------------------------------------------------- the simulation
class Sim:
    def __init__(self, SET, gal, ORB, N, draw, nomeet=False, broken=False, dt_gyr=None,
                 nest=None, quiet=False):
        self.SET, self.gal, self.ORB, self.N, self.draw = SET, gal, ORB, int(N), int(draw)
        self.nomeet, self.broken = nomeet, broken
        self.setP = SET == "P"
        self.rng = np.random.default_rng(self.draw)
        self.rnd = random.Random(int(self.rng.integers(2 ** 62)))
        self.dt = (dt_gyr if dt_gyr else float(os.environ.get("KHR1B_DT", "0.001"))) * GYR
        self.cl = None if ORB == "alone" else Cluster(SET)
        self.nest = nest if nest is not None else Nest()
        self.body = cold_body(gal)
        self.quiet = quiet
        self._lay()
        self.guard_n = 0
        self.guard_E = 0.0
        self.led = dict(dw=0.0, lost=0.0, paid=0.0, err=0.0)

    # ---- laying the bodies
    def _lay(self):
        b = self.body
        rng = self.rng
        Ms, a = b["Ms"], b["a"]
        rc = 60.0 * a
        Xc = (rc / (rc + a)) ** 2
        # stars: Hernquist cut at 60 a, Ms inside the cut
        def iso(n):
            z = rng.uniform(-1, 1, n)
            ph = rng.uniform(0, 2 * math.pi, n)
            q = np.sqrt(1 - z * z)
            return np.stack([q * np.cos(ph), q * np.sin(ph), z], axis=1)
        s = np.sqrt(rng.uniform(0.0, Xc, NSTAR))
        rstar = a * s / (1.0 - s)
        ps = rstar[:, None] * iso(NSTAR)
        vs = self._eddington(rstar)[:, None] * iso(NSTAR)
        # cold: inverse of M_cold(<r), drawn after the stars (stars do not depend on N)
        N = self.N
        rcold = np.interp(rng.uniform(0.0, b["Mcold"], N), b["M"], b["r"])
        pc = rcold[:, None] * iso(N)
        x0, v0 = orbit_start(self.cl, self.ORB) if self.cl is not None else (np.zeros(3), np.zeros(3))
        self.pos = np.concatenate([ps, pc]) + x0
        self.vel = np.concatenate([vs, np.zeros((N, 3))]) + v0
        self.ns = NSTAR
        self.mstar = Ms / NSTAR
        self.mcold = b["Mcold"] / N
        self.mass = np.concatenate([np.full(NSTAR, self.mstar), np.full(N, self.mcold)])
        self.state = np.full(N, ST_X if self.broken else ST_G, dtype=np.int8)
        self.mid = x0.copy()
        self.vmid = v0.copy()
        self.mid, self.vmid = self.middle(self.mid)
        # shapes
        self.hmat = np.tile(np.eye(3), (N, 1, 1))
        self.has_shape = np.zeros(N, bool)
        self.car = np.zeros(0, np.int64)
        self.nbr = np.zeros((0, 16), np.int64)
        self.vol = np.zeros(N)
        self.D1tab = np.zeros_like(RG)
        self.Lcar = None

    def _eddington(self, rstar):
        b = self.body
        Ms, a = b["Ms"], b["a"]
        rc = 60.0 * a
        Xc = (rc / (rc + a)) ** 2
        r = np.geomspace(1e-5, 1e5, 60001)
        M = star_mass_in(r, Ms, a) + np.interp(r, b["r"], b["M"], right=b["Mcold"])
        dM = np.diff(M)
        rm = 0.5 * (r[1:] + r[:-1])
        tailt = dM / rm
        outer = np.zeros_like(r)
        outer[:-1] = np.cumsum(tailt[::-1])[::-1]
        Psi = G * (M / r + outer)
        Psic = float(np.interp(rc, r, Psi))
        inside = r < rc
        ri = r[inside][::-1]
        psi = (Psi[inside] - Psic)[::-1]          # increasing
        rho = (Ms / Xc) * a / (2 * math.pi * ri * (ri + a) ** 3)
        drho = np.gradient(rho, psi)
        pmax = psi[-1]
        eg = np.geomspace(1e-7 * pmax, pmax, 3000)
        t = np.linspace(0, 1, 801)
        I = np.empty_like(eg)
        for k, e in enumerate(eg):
            tt = t * math.sqrt(e)
            vals = 2.0 * np.interp(e - tt * tt, psi, drho)
            I[k] = np.trapz(vals, tt)
        f = np.maximum(np.gradient(I, eg), 0.0)
        psir = np.interp(rstar, r, Psi) - Psic
        vmax = np.sqrt(2.0 * np.maximum(psir, 0.0))
        xs = np.linspace(0.0, 1.0, 129)[1:-1]
        E = psir[:, None] - 0.5 * (xs[None, :] * vmax[:, None]) ** 2
        pdf = (xs[None, :] * vmax[:, None]) ** 2 * np.interp(E, eg, f, left=0.0)
        top = 1.3 * pdf.max(axis=1) + 1e-300
        out = np.zeros(len(rstar))
        todo = np.arange(len(rstar))
        while len(todo):
            v = self.rng.uniform(0, 1, len(todo)) * vmax[todo]
            E = psir[todo] - 0.5 * v * v
            p = v * v * np.interp(E, eg, f, left=0.0)
            ok = self.rng.uniform(0, 1, len(todo)) * top[todo] < p
            out[todo[ok]] = v[ok]
            todo = todo[~ok]
        return out

    # ---- the middle
    def middle(self, m0, pos=None, vel=None):
        pos = self.pos if pos is None else pos
        vel = self.vel if vel is None else vel
        m = np.array(m0, float)
        for _ in range(200):
            d = pos - m
            sel = np.einsum("ij,ij->i", d, d) < 100.0
            if not np.any(sel):
                break
            w = self.mass[sel]
            new = (w[:, None] * pos[sel]).sum(0) / w.sum()
            if np.linalg.norm(new - m) < 1e-5:
                m = new
                break
            m = new
        d = pos - m
        sel = np.einsum("ij,ij->i", d, d) < 100.0
        w = self.mass[sel]
        vm = (w[:, None] * vel[sel]).sum(0) / w.sum()
        return m, vm

    # ---- forces
    def cold_fields_at(self, gp):
        """D0 vector, Dc,cluster vector, R-hat, R and the E-cut at global points gp."""
        cl = self.cl
        R = np.linalg.norm(gp, axis=1)
        Rh = gp / np.maximum(R, 1e-9)[:, None]
        d0 = cl.tab(cl.D0t, R)
        dcc = cl.tab(cl.Dct, R)
        return d0, dcc, Rh, R

    def Vg(self, Dg, gp):
        Dgn = np.linalg.norm(Dg, axis=1)
        Dgh = Dg / np.maximum(Dgn, 1e-300)[:, None]
        if self.cl is None:
            return (Efun(Dgn) - bSp(Dgn))[:, None] * Dgh
        d0, dcc, Rh, R = self.cold_fields_at(gp)
        T = d0[:, None] * Rh + Dg
        Tn = np.linalg.norm(T, axis=1)
        return (Efun(Tn) / np.maximum(Tn, 1e-300))[:, None] * T - Efun(d0)[:, None] * Rh - bSp(Dgn)[:, None] * Dgh

    def Vc(self, Dcb, gp):
        d0, dcc, Rh, R = self.cold_fields_at(gp)
        cut = (R < RE_CUT).astype(float)
        Dc = dcc[:, None] * Rh + Dcb
        Dcn = np.linalg.norm(Dc, axis=1)
        T = d0[:, None] * Rh + Dc
        Tn = np.linalg.norm(T, axis=1)
        V = cut[:, None] * ((Efun(Tn) / np.maximum(Tn, 1e-300))[:, None] * T - Efun(d0 + dcc)[:, None] * Rh)
        V -= (bSp(Dcn) / np.maximum(Dcn, 1e-300))[:, None] * Dc - bSp(dcc)[:, None] * Rh
        return V

    def Fdens(self, Dg, Dcb, gp):
        """Integrands of F'' (push part, the term linear in D_k taken out) for C1 and U0."""
        Dgn = np.linalg.norm(Dg, axis=1)
        if self.cl is None:
            fg = Ufun(Dgn) - BW * Sfun(Dgn)
            return fg, np.zeros_like(fg), Ufun(Dgn)
        d0, dcc, Rh, R = self.cold_fields_at(gp)
        T = d0[:, None] * Rh + Dg
        Tn = np.linalg.norm(T, axis=1)
        lin = np.sum(Rh * Dg, axis=1)
        fg = Ufun(Tn) - Ufun(d0) - Efun(d0) * lin - BW * Sfun(Dgn)
        u0 = Ufun(Tn) - Ufun(d0)
        cut = (R < RE_CUT).astype(float)
        Dc = dcc[:, None] * Rh + Dcb
        Dcn = np.linalg.norm(Dc, axis=1)
        Tc = np.linalg.norm(d0[:, None] * Rh + Dc, axis=1)
        linc = np.sum(Rh * Dcb, axis=1)
        fc = cut * (Ufun(Tc) - Ufun(d0 + dcc) - Efun(d0 + dcc) * linc)
        fc -= BW * (Sfun(Dcn) - Sfun(dcc)) - bSp(dcc) * linc
        return fg, fc, u0

    def fields(self, pos, mid, want_F=False):
        """Grid part: gravity of the galaxy on all bits, galaxy-added push on G and on C."""
        nest = self.nest
        L, n = nest.L, nest.n
        p = pos - mid
        lev = nest.level_of(p)
        st = self.state
        ns = self.ns
        mG = np.zeros(len(pos)); mC = np.zeros(len(pos))
        isG = np.zeros(len(pos), bool); isG[ns:] = st == ST_G
        isC = np.zeros(len(pos), bool); isC[ns:] = st == ST_C
        mG[isG] = self.mass[isG]
        mC[isC] = self.mass[isC]
        mS = self.mass - mG - mC
        hasC = bool(isC.any())
        DGr, DGf, DCr, DCf, DAr, DAf = [], [], [], [], [], []
        W8 = []
        for l in range(L):
            sel = np.nonzero(lev >= l)[0]
            idx, w = nest.cic(l, p[sel])
            W8.append((sel, idx, w))
            ring = (lev[sel] == l).astype(float)
            core = 1.0 - ring
            last = l == L - 1
            sG_r = nest.fft(nest.dep(idx, w, mG[sel] * ring))
            sS_r = nest.fft(nest.dep(idx, w, mS[sel] * ring))
            sG_c = None if last else nest.fft(nest.dep(idx, w, mG[sel] * core))
            sS_c = None if last else nest.fft(nest.dep(idx, w, mS[sel] * core))
            if hasC:
                sC_r = nest.fft(nest.dep(idx, w, mC[sel] * ring))
                sC_c = None if last else nest.fft(nest.dep(idx, w, mC[sel] * core))
            DGr.append(nest.grad_phi(l, sG_r))
            DGf.append(DGr[-1] if last else nest.grad_phi(l, sG_r + sG_c))
            if hasC:
                DCr.append(nest.grad_phi(l, sC_r))
                DCf.append(DCr[-1] if last else nest.grad_phi(l, sC_r + sC_c))
                aR = sG_r + sS_r + sC_r
                aF = aR if last else aR + sG_c + sS_c + sC_c
            else:
                aR = sG_r + sS_r
                aF = aR if last else aR + sG_c + sS_c
            DAr.append(nest.grad_phi(l, aR))
            DAf.append(DAr[-1] if last else nest.grad_phi(l, aF))
        # D at the cells of every level
        DGcell, DCcell = [], []
        for m in range(L):
            d = DGf[m].T.copy()
            for l in range(m):
                d += nest.interp(DGr[l], *nest.xw[(l, m)])
            DGcell.append(d)
            if hasC:
                d = DCf[m].T.copy()
                for l in range(m):
                    d += nest.interp(DCr[l], *nest.xw[(l, m)])
                DCcell.append(d)
        # push sources: V' times the cell volume on the cells each level owns (not its core);
        # the full source of a level adds the owned cells of every finer level, restricted
        # by the transpose of the interpolation, so the push is the exact slope of the summed F.
        def sources(Vfun, Dcells):
            own = []
            for m in range(L):
                gp = nest.cellpos[m] + mid
                V = Vfun(Dcells[m], gp) * nest.vol[m]
                if m < L - 1:
                    V[nest.cmask] = 0.0
                own.append(V)
            Yr, Yf = [], []
            for m in range(L):
                Yr.append(nest.Y_from_src(m, own[m]))
                if m == L - 1:
                    Yf.append(Yr[-1])
                else:
                    src = own[m].copy()
                    for k in range(m + 1, L):
                        src += nest.restrict(m, k, own[k])
                    Yf.append(nest.Y_from_src(m, src))
            return Yr, Yf
        GYr, GYf = sources(self.Vg, DGcell)
        CYr, CYf = sources(self.Vc, DCcell) if hasC else ([], [])
        Ftot = dict(g=0.0, c=0.0, u0=0.0)
        if want_F:
            for m in range(L):
                gp = nest.cellpos[m] + mid
                cm = np.zeros(n ** 3, bool) if m == L - 1 else nest.cmask
                Dcb = DCcell[m] if hasC else np.zeros_like(DGcell[m])
                fg, fc, u0 = self.Fdens(DGcell[m], Dcb, gp)
                keep = ~cm
                Ftot["g"] += FPRE * nest.vol[m] * fg[keep].sum()
                Ftot["c"] += FPRE * nest.vol[m] * fc[keep].sum()
                Ftot["u0"] += FPRE * nest.vol[m] * u0[keep].sum()
        # to the bits
        P = len(pos)
        Dall = np.zeros((P, 3))
        yG = np.zeros((P, 3))
        yC = np.zeros((P, 3))
        leve = nest.level_eval(p)
        for l in range(L):
            sel, idx, w = W8[l]
            le = leve[sel]
            ring = le == l
            out = le > l
            if out.any():
                Dall[sel[out]] += nest.interp(DAr[l], idx[out], w[out])
            if ring.any():
                Dall[sel[ring]] += nest.interp(DAf[l], idx[ring], w[ring])
            ring = lev[sel] == l
            for (Yr_, Yf_, tgt, msk, on) in ((GYr, GYf, yG, isG, True), (CYr, CYf, yC, isC, hasC)):
                if not on:
                    continue
                ms = msk[sel]
                if not ms.any():
                    continue
                dw = nest.cic_grad(l, (pos[sel[ms]] - mid))
                ii = idx[ms]
                rg = ring[ms]
                Yv = np.where(rg[:, None], Yf_[l][ii], Yr_[l][ii])
                tgt[sel[ms]] += np.einsum("pk,pkc->pc", Yv, dw)
        self._parts = dict(Dall=Dall, yG=yG, yC=yC, isG=isG, isC=isC)
        acc = -A0 * Dall
        far = lev < 0
        if far.any():
            sel, idx, w = W8[0]
            Mg = self.mass[sel].sum()
            com = (self.mass[sel][:, None] * pos[sel]).sum(0) / Mg
            d = pos[far] - com
            r = np.linalg.norm(d, axis=1)
            acc[far] = -G * Mg * d / (r ** 3)[:, None]
        acc[isG] += yG[isG]
        if hasC:
            acc[isC] += yC[isC]
        return acc, Ftot

    def accel(self, want_F=False):
        acc, F = self.fields(self.pos, self.mid, want_F)
        cl = self.cl
        if cl is not None:
            R = np.linalg.norm(self.pos, axis=1)
            Rh = self.pos / np.maximum(R, 1e-9)[:, None]
            acc -= (G * cl.Mass(np.maximum(R, 1e-3)) / np.maximum(R, 1e-3) ** 2)[:, None] * Rh
            ns = self.ns
            isG = np.zeros(len(R), bool); isG[ns:] = self.state == ST_G
            isC = np.zeros(len(R), bool); isC[ns:] = self.state == ST_C
            acc[isG] += cl.tab(cl.pushG_t, R[isG])[:, None] * Rh[isG]
            if isC.any():
                acc[isC] += cl.tab(cl.pushC_t, R[isC])[:, None] * Rh[isC]
        if self.SET == "J" and not self.nomeet and len(self.car):
            acc[self.ns:] += self.shape_acc()
        return acc, F

    # ---- set J
    def shape_acc(self, store=True):
        ns = self.ns
        pc = self.pos[ns:]
        vc = self.vel[ns:]
        idx, nb = self.car, self.nbr
        dx = pc[nb] - pc[idx][:, None, :]
        dv = vc[nb] - vc[idx][:, None, :]
        M = np.einsum("pkj,pkl->pjl", dx, dx)
        Minv = np.linalg.inv(M + 1e-12 * np.eye(3)[None])
        c = np.einsum("pjl,pkl->pkj", Minv, dx)
        Lm = np.einsum("pkj,pkl->pjl", dv, c)
        rel = pc[idx] - self.mid
        r = np.linalg.norm(rel, axis=1)
        nh = rel / np.maximum(r, 1e-9)[:, None]
        h = self.hmat[idx]
        S2, P = S2_and_P(h, nh)
        D1 = np.interp(r, RG, self.D1tab)
        Wd = FPRE * Ufun(D1)
        A = (2.0 * self.vol[idx] * Wd)[:, None, None] * np.einsum("pjk,pkl->pjl", P, h)
        f = np.einsum("plj,pkl->pkj", A, c)
        out = np.zeros_like(pc)
        np.add.at(out, nb.ravel(), f.reshape(-1, 3))
        out[idx] -= f.sum(axis=1)
        if store:
            self.Lcar = Lm
        return out / self.mcold

    def evolve_shapes(self, dt):
        if self.Lcar is None or not len(self.car):
            return
        Amat = np.eye(3)[None] - dt * self.Lcar
        h = self.hmat[self.car]
        self.hmat[self.car] = np.einsum("pji,pjk,pkl->pil", Amat, h, Amat)

    # ---- spheres
    def spheres(self):
        ns = self.ns
        rel = self.pos - self.mid
        r = np.linalg.norm(rel, axis=1)
        st = self.state
        rc = r[ns:]
        mg = np.where(st == ST_G, self.mcold, 0.0)
        mc = np.where(st == ST_C, self.mcold, 0.0)
        MG = mass_profile(rc, mg)
        MC = mass_profile(rc, mc)
        MA = mass_profile(r, self.mass)
        D1 = G * MG / (RG * RG * A0)
        D1c = G * MC / (RG * RG * A0)
        E1v = Efun(D1)
        Hg = rev_cum(A0 * (E1v - bSp(D1)), RG)
        yg = rev_cum(A0 * E1v, RG)
        y2 = rev_cum(A0 * Efun(D1c), RG)
        self.D1tab = D1
        return dict(r=r, D1=D1, Hg=Hg, yg=yg, y2=y2, MA=MA)

    def held_now(self, sp):
        ns = self.ns
        u = self.vel - self.vmid
        u2 = np.einsum("ij,ij->i", u, u)
        hv = np.zeros(len(u2))
        isG = self.state == ST_G
        hv[ns:][isG] = np.interp(sp["r"][ns:][isG], RG, sp["Hg"])
        return held_mask(sp["r"], u2, self.mass, hv)

    # ---- a round of meetings
    def tick(self, hT):
        ns = self.ns
        N = self.N
        cl = self.cl
        sp = self.spheres()
        held = self.held_now(sp)[ns:]
        rc = sp["r"][ns:]
        pc = self.pos[ns:]
        vc = self.vel[ns:]
        c = Ctx()
        c.st = self.state.tolist()
        c.v = vc.tolist()
        c.vm = self.vmid.tolist()
        c.held = held.tolist()
        c.setP = self.setP
        c.cluster = cl is not None
        Hg = np.interp(rc, RG, sp["Hg"])
        yg = np.interp(rc, RG, sp["yg"])
        y2 = np.interp(rc, RG, sp["y2"])
        MA = np.interp(rc, RG, sp["MA"])
        vcg = np.sqrt(G * MA / np.maximum(rc, 1e-6))
        c.Hg, c.yg, c.vcg = Hg.tolist(), yg.tolist(), vcg.tolist()
        st = self.state
        u = vc - self.vmid
        restG = np.einsum("ij,ij->i", u, u) <= (vcg * W_REST) ** 2
        nG = int((st == ST_G).sum())
        c.movshare = float(((st == ST_G) & ~restG).sum()) / nG if nG else 0.0
        c.fO = 0.18 * float((st != ST_X).sum()) / N
        if cl is not None:
            R = np.linalg.norm(pc, axis=1)
            HL = cl.tab(cl.HLt, R)
            yl = cl.tab(cl.ylt, R)
            c.Hc = (HL + y2).tolist()
            c.yc = (yl + y2).tolist()
            c.yl = yl.tolist()
            c.vcc = cl.vcirc(R).tolist()
            c.sig = cl.tab(cl.sig, R).tolist()
            c.fL = cl.fL(R).tolist()
            c.fC = cl.fC(R).tolist()
            rhoc = 6.0 / 7.0 * cl.rho(np.maximum(R, 1e-3))
        else:
            z = [0.0] * N
            c.Hc, c.yc, c.yl, c.vcc, c.sig, c.fL, c.fC = z, z, z, z, z, z, z
        c.reset = set()
        c.led_dw = c.led_lost = c.led_paid = c.led_err = 0.0
        # own meetings: density from 16 neighbours of the galaxy's cold bits, all states
        meet, partners, rho = own_draws(pc, self.mcold, hT, self.rng)
        self.vol = self.mcold / rho
        for i, j in zip(meet.tolist(), partners.tolist()):
            own_pair(c, i, j)
        if cl is not None:
            pcl = 1.0 - np.exp(-KMEET * rhoc * hT)
            mc = np.nonzero(self.rng.uniform(0, 1, N) < pcl)[0]
            self.rng.shuffle(mc)
            for i in mc.tolist():
                cl_meet(c, i, self.rnd)
        self.state = np.array(c.st, dtype=np.int8)
        self.vel[ns:] = np.array(c.v)
        self.led["dw"] += c.led_dw
        self.led["lost"] += c.led_lost
        self.led["paid"] += c.led_paid
        self.led["err"] = max(self.led["err"], c.led_err)
        # let go
        sp = self.spheres()
        held = self.held_now(sp)[ns:]
        D1b = np.interp(rc, RG, sp["D1"])
        Hgb = np.interp(rc, RG, sp["Hg"])
        go = (self.state == ST_G) & ~held & (D1b < D0 / 2) & (np.abs(Hgb) < 1.0)
        self.state[go] = ST_X
        # shapes
        if self.SET == "J":
            self.update_shapes(c.reset)

    def update_shapes(self, reset):
        ns = self.ns
        u = self.vel[ns:] - self.vmid
        slow = (self.state == ST_G) & (np.einsum("ij,ij->i", u, u) <= 900.0)
        fresh = slow & ~self.has_shape
        if reset:
            rs = np.fromiter(reset, np.int64)
            fresh[rs[slow[rs]]] = True
        self.hmat[fresh] = np.eye(3)
        self.has_shape = slow.copy()
        car = np.nonzero(slow)[0]
        # guard: a fresh shape beyond S^2 = 100, energy thrown away added up
        if len(car):
            rel = self.pos[ns:][car] - self.mid
            r = np.linalg.norm(rel, axis=1)
            nh = rel / np.maximum(r, 1e-9)[:, None]
            S2 = S2_of(self.hmat[car], nh)
            bad = ~(S2 <= 100.0)
            if bad.any():
                D1 = np.interp(r[bad], RG, self.D1tab)
                Ebad = self.vol[car[bad]] * FPRE * Ufun(D1) * np.where(np.isfinite(S2[bad]), S2[bad], 0.0)
                self.guard_n += int(bad.sum())
                self.guard_E += float(Ebad.sum())
                self.hmat[car[bad]] = np.eye(3)
        self.car = car
        if len(car) >= 17:
            tree = cKDTree(self.pos[ns:][car])
            _, nn = tree.query(self.pos[ns:][car], k=17)
            self.nbr = car[nn[:, 1:]]
        else:
            self.car = np.zeros(0, np.int64)
            self.nbr = np.zeros((0, 16), np.int64)

    # ---- reading
    def record(self, t):
        b = self.body
        radii = [4.0 / 3.0 * b["Re"], 10.0, 30.0, 100.0, 300.0]
        r = np.linalg.norm(self.pos - self.mid, axis=1)
        ns = self.ns
        st = self.state
        cold = np.zeros(len(r), bool); cold[ns:] = True
        sel = dict(all=np.ones(len(r), bool), stars=~cold)
        for nm, k in (("G", ST_G), ("C", ST_C), ("X", ST_X)):
            s = np.zeros(len(r), bool); s[ns:] = st == k
            sel[nm] = s
        out = {"t": round(t, 4)}
        for nm, s in sel.items():
            out[nm] = [float(self.mass[s & (r < R)].sum()) for R in radii]
        N = self.N
        out["share"] = [float((st == k).sum()) / N for k in (ST_G, ST_C, ST_X)]
        sp = self.spheres()
        held = self.held_now(sp)[ns:]
        rc = sp["r"][ns:]
        vcg = np.sqrt(G * np.interp(rc, RG, sp["MA"]) / np.maximum(rc, 1e-6))
        u = self.vel[ns:] - self.vmid
        rest = np.einsum("ij,ij->i", u, u) <= (vcg * W_REST) ** 2
        isG = st == ST_G
        nG = max(int(isG.sum()), 1)
        out["rest"] = float((rest & isG).sum()) / nG
        out["held"] = float((held & isG).sum()) / nG
        out["guard_n"] = self.guard_n
        out["guard_E"] = self.guard_E
        return out

    # ---- the run
    def run(self, T_gyr=5.0, out_every_gyr=0.1, meet_gyr=0.004, log=None):
        t0 = time.time()
        dtg = self.dt / GYR
        nsteps = int(round(T_gyr / dtg))
        per_out = int(round(out_every_gyr / dtg))
        per_meet = max(1, int(round(meet_gyr / dtg)))
        hT = per_meet * self.dt
        acc, F = self.accel(want_F=True)
        self.U0 = F["u0"]
        if self.SET == "J" and not self.nomeet:
            self.spheres()
            self.update_shapes(set())
            # volumes need the density: take it now
            pc = self.pos[self.ns:]
            dd, _ = cKDTree(pc).query(pc, k=17)
            r16 = np.maximum(dd[:, 16], 0.3)
            self.vol = self.mcold / (15.0 * self.mcold / (4.0 / 3.0 * math.pi * r16 ** 3))
            acc, _ = self.accel()
        outs = [self.record(0.0)]
        for k in range(1, nsteps + 1):
            self.vel += 0.5 * self.dt * acc
            self.pos += self.dt * self.vel
            self.mid, self.vmid = self.middle(self.mid)
            acc, _ = self.accel()
            self.vel += 0.5 * self.dt * acc
            if self.SET == "J" and not self.nomeet:
                self.evolve_shapes(self.dt)
            if not self.nomeet and k % per_meet == 0:
                self.mid, self.vmid = self.middle(self.mid)
                self.tick(hT)
                if self.SET == "J":
                    acc, _ = self.accel()
            if k % per_out == 0:
                outs.append(self.record(k * dtg))
                if log:
                    log(outs[-1], time.time() - t0)
        return outs, time.time() - t0


def main(argv):
    if len(argv) >= 2 and argv[1] == "body":
        for g in ("3e10", "1e11"):
            b = cold_body(g)
            print(f"{g}: laid cold mass {b['Mcold']:.4e} Msun, edge r_e = {b['re']:.2f} kpc")
        return 0
    if len(argv) < 8 or argv[1] != "run":
        print(__doc__)
        return 2
    SET, gal, ORB, N, draw, outp = argv[2], argv[3], argv[4], int(argv[5]), int(argv[6]), argv[7]
    flags = argv[8:]
    nomeet = "nomeet" in flags
    broken = "broken" in flags
    T = float(os.environ.get("KHR1B_T", "5.0"))
    sim = Sim(SET, gal, ORB, N, draw, nomeet=nomeet, broken=broken)

    def log(o, s):
        print(f"t={o['t']:.2f} all={['%.3e' % x for x in o['all']]} share={['%.3f' % x for x in o['share']]} {s:.0f}s",
              flush=True)
    outs, sec = sim.run(T_gyr=T, log=log)
    res = {"set": SET, "gal": gal, "orb": ORB, "N": N, "draw": draw, "nomeet": nomeet, "broken": broken,
           "sec": sec, "U0": sim.U0, "dt_gyr": sim.dt / GYR, "ledger": sim.led, "out": outs}
    with open(outp, "w") as f:
        json.dump(res, f)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
