"""SCM1B solver wrapper: tables of u1(S) and of the outside solution that dies away, then the C routine."""
import os, ctypes as ct, numpy as np, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); W = os.path.join(HERE, "_work"); os.makedirs(W, exist_ok=True)
LIB = os.path.join(W, "scm1b_halo.so")
if not os.path.exists(LIB) or os.path.getmtime(LIB) < os.path.getmtime(os.path.join(HERE, "scm1b_halo.c")):
    subprocess.check_call(["clang", "-O3", "-shared", "-o", LIB, os.path.join(HERE, "scm1b_halo.c")])
L = ct.CDLL(LIB); P = np.ctypeslib.ndpointer(float, flags="C"); d, i = ct.c_double, ct.c_int
L.setup.argtypes = [d, P, i, d, d, P, i, d, d, i, d, d]; L.halos.argtypes = [d, P, i, P, i, d, P, i, d, P, i]
L.udec.restype = L.u1_of.restype = d; L.udec.argtypes = [d, d]; L.u1_of.argtypes = [d]

def GG(u):                       # S^2/(2 theta) as a function of u1
    ser = sum((-1.) ** n * (1. / n - (n - 1) / 2.) * u ** n for n in range(3, 14))
    return np.where(u < 0.05, ser, u - np.log1p(u) - (u / (1 + u)) ** 2 / 2)
_lu = np.linspace(np.log(1e-10), np.log(1e6), 60001); _lT = np.log(GG(np.exp(_lu)))
T0, dT = -60., 0.005; TU = np.interp(T0 + dT * np.arange(16001), _lT, _lu)
X0, dX, NX = np.log(0.004), 0.01, 960; S0, dS, NS = -14., 0.02, 1100

def u_flux(z, S, th):
    u1 = np.exp(np.interp(np.log(S * S / (2 * th)), T0 + dT * np.arange(TU.size), TU)); uc = u1 * u1 / (1 + u1)
    A = z + th * uc; b = 1 - A; F = np.minimum(z / (1 - th), 1 - 1e-9)
    u = np.where(z <= (1 - th) * uc / (1 + uc), F / (1 - F), np.where(z < u1 / (1 + u1), 2 * A / (b + np.sqrt(b * b + 4 * th * A)), z / np.maximum(1 - z, 1e-9)))
    return u, np.where(u < uc, 1., np.where(u < u1, (u1 - u) / (u1 - uc), 0.))

def outside_table(th, seed=1e-9):
    """many inward runs, each begun at its own large x with a tiny S; ln u on a grid (ln x, ln S)"""
    fn = os.path.join(W, "dec_%g_%g.npy" % (th, seed))
    if os.path.exists(fn): return np.load(fn)
    h = dX / 5; n = NX * 5; k0 = np.unique(np.r_[np.arange(20, n), ]); x_start = np.exp(X0 + h * k0)
    k0 = k0[x_start < 59]; N = k0.size                       # start index on the fine ln x grid
    S = np.full(N, seed); Y = np.zeros(N); on = np.zeros(N, bool); tab = np.zeros((NX, NS)); lS = S0 + dS * np.arange(NS)
    x = np.exp(X0 + h * k0); u = S * (1 + 1 / x); u1 = np.exp(np.interp(np.log(S * S / (2 * th)), _lT, _lu)); uc = u1**2 / (1 + u1)
    f = np.where(u < uc, (1 - th) * u / (1 + u), np.where(u < u1, u / (1 + u) - th * (uc - u * u / (1 + u)), u / (1 + u))); Y = x * x * f
    dead = np.zeros(N, bool)
    def rhs(xx, s, y):
        uu, w = u_flux(np.minimum(y / xx**2, 1 - 1e-6), s, th); return -uu * xx, -xx**3 * s * w
    for k in range(k0[-1], -1, -1):
        a = np.nonzero((k0 >= k) & ~dead)[0]
        xx = np.exp(X0 + h * k)
        if k % 5 == 0:
            uu, _ = u_flux(np.minimum(Y[a] / xx**2, 1 - 1e-6), S[a], th); s = np.log(S[a]); o = np.argsort(s); s, lu = s[o], np.log(uu[o])
            j = k // 5
            if s.size > 3:
                tab[j] = np.interp(lS, s, lu, right=20.); lo = lS < s[0]; tab[j][lo] = lS[lo] + lu[0] - s[0]
            else: tab[j] = lS
        if k == 0: break
        s, y = S[a], Y[a]; hh = -h; xm, xe = np.exp(X0 + h * (k - .5)), np.exp(X0 + h * (k - 1))
        k1, l1 = rhs(xx, s, y); k2, l2 = rhs(xm, s + hh/2*k1, y + hh/2*l1); k3, l3 = rhs(xm, s + hh/2*k2, y + hh/2*l2); k4, l4 = rhs(xe, s + hh*k3, y + hh*l3)
        S[a] = s + hh/6*(k1 + 2*k2 + 2*k3 + k4); Y[a] = y + hh/6*(l1 + 2*l2 + 2*l3 + l4)
        dead[a] = (Y[a] / xe**2 > 0.99) | (S[a] > 1e4)
    np.save(fn, tab); return tab

_keep = {}
def use(th):
    if th not in _keep: _keep[th] = np.ascontiguousarray(outside_table(th))
    L.setup(th, TU, TU.size, T0, dT, _keep[th], NX, X0, dX, NS, S0, dS)
FR = np.array([1., .9, .8, .65, .5])
def halos(m, rr, rs, Xmax=150., h=0.005, fr=FR):
    """m = mu r_M; rr radii, rs grid of soft-part radii, both in r_M. Rows: fraction, core end, shell start, shell end, X, dip, M/M_b at rr"""
    n = rs.size * 8; out = np.zeros((n, 6 + rr.size)); k = L.halos(m, m * rs, rs.size, fr, fr.size, Xmax, np.ascontiguousarray(m * rr), rr.size, h, out, n)
    o = out[:k].copy(); o[:, 1:4] /= m; return o
