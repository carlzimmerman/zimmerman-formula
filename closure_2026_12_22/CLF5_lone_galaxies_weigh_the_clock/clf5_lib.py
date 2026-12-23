"""CLF5 library: the action's own halo with one stiffness (section 4, ONE), dimensionless. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
Lengths r_M = sqrt(G M_b / a0), pulls a0, m = mu r_M, Z = |Xi| / (a0 r_M). Charge at rest inside R: F = x^2 mu(g) g, F(0) = 1, F' = m^2 Z x^2, Z' = -g (CLF2). No charge outside: CLF3's `outside` with the key off, a family of one amplitude, S = m Z as a function of y = m x and the pull. Edge = where the two meet; X = x^2 g - 1 there."""
import os, sys, math, json; sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v, "1")
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); REPO = os.path.dirname(UP); EXT = os.path.join(REPO, "_external_data"); OUTD = os.path.join(EXT, "clf5"); os.makedirs(OUTD, exist_ok=True)
sys.path.insert(0, os.path.join(UP, "CLF3_soft_where_held")); import clf3_term as C3
A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); FT = ("canonical", "alt"); KPC = 3.0856776e19; GMS = 6.6743e-11 * 1.98892e30
MU1 = (0., .5, .95, 1.5, 2., 2.3, 2.6, 3., 3.5, 5., 6.3, 10.); MUT = (6.3, 10., 16.); TH = .8
ED = np.array([60., *np.geomspace(60, 100, 4)[1:], *np.geomspace(100, 160, 4)[1:], *np.geomspace(160, 250, 4)[1:], 400., 630., 1000.]); NR = len(ED) - 1; NV = 11; BE = (10.3, 10.7, 11.0, 11.2, 11.5); NB = 4
rM = lambda M, ft: np.sqrt(GMS * M / A0[ft]) / KPC                                        # kpc
law = lambda n: n / 2 + np.sqrt(n * n / 4 + n)
DT = .01; T = np.arange(math.log(1e-4), math.log(700.), DT); XI = np.exp(T)
_out = None
def outside():
    """lny (rising), lnu [row, amplitude], lnS"""
    global _out
    if _out is None:
        y, (S, u, P) = C3.outside(np.linspace(math.log(1e-13), math.log(3e3), 900), 1., key=False, xmin=5e-5)
        with np.errstate(all="ignore"): _out = np.log(y[::-1]), np.log(u[::-1]), np.log(S[::-1])
    return _out
def lnSout(ly, lu):
    LY, LU, LS = outside(); i = int(np.clip(np.searchsorted(LY, ly) - 1, 0, len(LY) - 2)); w = (ly - LY[i]) / (LY[i + 1] - LY[i]); r = []
    for k in (i, i + 1): o = np.isfinite(LU[k]) & np.isfinite(LS[k]); r.append(np.interp(lu, LU[k][o], LS[k][o]))
    return (1 - w) * r[0] + w * r[1]
def inside(m, D, keep=False):
    """integrate from the centre for every depth D; returns every meeting with the outside: arrays (index of D, ln x, X), and with keep the enclosed total mass ell(x)"""
    D = np.asarray(D, float); F = np.ones(len(D)); Z = 1 / XI[0] + D; dF = lambda t, F, Z: m * m * Z * math.exp(3 * t); dZ = lambda t, F, Z: -law(np.maximum(F, 1e-12) * math.exp(-2 * t)) * math.exp(t); q0 = None; H = []; E = np.zeros((len(D), len(T))) if keep else None
    for i, t in enumerate(T):
        g = law(np.maximum(F, 1e-12) / XI[i] ** 2); L = XI[i] ** 2 * g
        if keep: E[:, i] = L
        with np.errstate(all="ignore"): q = np.where(Z > 0, np.log(m * np.maximum(Z, 1e-300)) - lnSout(t + math.log(m), np.log(g)), -9.)
        if q0 is not None:
            for j in np.flatnonzero((q0 > 0) != (q > 0)): w = q0[j] / (q0[j] - q[j]); H.append((j, t - DT + w * DT, (1 - w) * L0[j] + w * L[j] - 1, q0[j] > 0))
        q0, L0 = q, L; h = DT
        k1, l1 = dF(t, F, Z), dZ(t, F, Z); k2, l2 = dF(t + h / 2, F + h / 2 * k1, Z + h / 2 * l1), dZ(t + h / 2, F + h / 2 * k1, Z + h / 2 * l1); k3, l3 = dF(t + h / 2, F + h / 2 * k2, Z + h / 2 * l2), dZ(t + h / 2, F + h / 2 * k2, Z + h / 2 * l2); k4, l4 = dF(t + h, F + h * k3, Z + h * l3), dZ(t + h, F + h * k3, Z + h * l3); F = F + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4); Z = Z + h / 6 * (l1 + 2 * l2 + 2 * l3 + l4)
    return np.array(H, float).reshape(-1, 4), E
# ---- projections. G = pi p^2 DeltaSigma, in units of M_b, as a function of q = p / edge
XG = np.unique(np.r_[np.geomspace(2.0, 160., 61), 59.5]); MG = np.geomspace(1e-3, .85, 44); QG = np.unique(np.r_[np.geomspace(2e-3, .3, 60), 1 - .7 * np.linspace(1, 0, 61) ** 2]); _s = np.linspace(0, 1, 1201)
def project(lx, ell, R, q=QG):
    """point mass 1 plus the charge ell(x) - 1, all inside R: enclosed in the cylinder less pi p^2 surface density"""
    de = np.gradient(ell, lx) / np.exp(lx); end = np.interp(math.log(R), lx, ell); p = np.minimum(q, 1 - 1e-12) * R; Tm = np.arccosh(R / p); t = Tm[:, None] * _s; x = p[:, None] * np.cosh(t); d = np.interp(np.log(x), lx, de); w = lambda f: np.trapz(f, _s, axis=1) * Tm
    return np.minimum(np.interp(np.log(p), lx, ell) + w(d * (1 - np.tanh(t)) * p[:, None] * np.sinh(t)), 1e9) - .5 * p * w(d / np.cosh(t)) + 0 * end
ell0 = lambda x: .5 + np.sqrt(.25 + x * x)
def table(m):
    """edge R(X) and G(X, q) at one m; ONE(0) in closed form"""
    if m == 0: R = np.sqrt(XG * (XG + 1)); return R, np.array([project(T, ell0(XI), r) for r in R]), np.zeros(len(XG))
    D = np.geomspace(.3, 60, 260); H, _ = inside(m, D); H = H[(H[:, 3] == 1)]; j = H[:, 0].astype(int); o = np.argsort(j); assert np.all(np.diff(H[o, 2]) > 0) and len(np.unique(j)) == len(j), "one halo for each share"; from scipy.interpolate import CubicSpline as CS
    d = np.exp(CS(np.log(H[o, 2]), np.log(D[j[o]]))(np.log(XG))); H2, E = inside(m, d, True); H2 = H2[H2[:, 3] == 1]; H2 = H2[np.argsort(H2[:, 0])]; assert len(H2) == len(XG); return np.exp(H2[:, 1]), np.array([project(T, E[i], math.exp(H2[i, 1])) for i in range(len(XG))]), H2[:, 2] / XG - 1
class One:
    """DeltaSigma of ONE for any mass, share, footing and mu, Msun/pc^2 at projected radii p (kpc)"""
    def __init__(s): z = np.load(OUTD + "/halos.npz"); s.R, s.G, s.R0, s.G0 = z["R"], z["G"], z["R0"], z["G0"]
    def get(s, M, ft, mu, p, X=None):
        """M [n]; p [k]; returns [n, X grid, k] and the edge in kpc [n, X grid]"""
        M = np.atleast_1d(np.asarray(M, float)); r = rM(M, ft); m = mu / 1e3 * r; out = np.zeros((len(M), len(XG), len(p))); Ed = np.zeros((len(M), len(XG)))
        for i in range(len(M)):
            if mu == 0: R, G = s.R0, s.G0
            elif m[i] < MG[0]: w = m[i] / MG[0]; R, G = np.exp((1 - w) * np.log(s.R0) + w * np.log(s.R[0])), (1 - w) * s.G0 + w * s.G[0]
            else: f = np.log(m[i] / MG[0]) / np.log(MG[1] / MG[0]); f = min(f, len(MG) - 1.001); k = int(f); w = f - k; R, G = np.exp((1 - w) * np.log(s.R[k]) + w * np.log(s.R[k + 1])), (1 - w) * s.G[k] + w * s.G[k + 1]
            for x in range(len(XG)): q = p / (r[i] * R[x]); out[i, x] = np.where(q < 1, np.interp(q, QG, G[x]), 1 + XG[x])
            out[i] *= M[i] / np.pi / p ** 2 / 1e6; Ed[i] = r[i] * R
        return out, Ed
# ---- the ordinary halo, not cut; and cut to a ball, for what lies outside an edge
nf = lambda y: np.log1p(y) - y / (1 + y); cM = lambda M: 9 * (np.asarray(M, float) / 1e12) ** -.1
def gN(y):
    """projected mass less pi p^2 Sigma of an NFW halo over M_s = 4 pi rho rs^3, y = p / rs"""
    y = np.where(np.abs(np.asarray(y, float) - 1) < 1e-4, 1.0001, y); s = np.sqrt(np.abs(y * y - 1)); F = np.where(y < 1, np.arccosh(1 / np.minimum(y, 1)), np.arccos(1 / np.maximum(y, 1))) / s; return np.log(y / 2) + F - y * y * (1 - F) / (2 * (y * y - 1))
def nfw(M, p, RV12): c = cM(M); rs = RV12 * (M / 1e12) ** (1 / 3) / c; return M / nf(c) * gN(p / rs) / np.pi / p ** 2 / 1e6
def gball(y, e):
    """the same for the part inside radius e (units rs), y [k]"""
    out = np.full(len(y), nf(e)); k = np.flatnonzero(y < e)
    if len(k): p = y[k]; Tm = np.arccosh(e / p); t = Tm[:, None] * _s[::3]; x = p[:, None] * np.cosh(t); d = x / (1 + x) ** 2; w = lambda f: np.trapz(f, _s[::3], axis=1) * Tm; out[k] = nf(p) + w(d * (1 - np.tanh(t)) * p[:, None] * np.sinh(t)) - .5 * p * w(d / np.cosh(t))
    return out
