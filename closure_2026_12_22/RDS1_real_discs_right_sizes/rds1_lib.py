"""RDS1 library: the bend of every disc per unit extra pull, all discs at once, with a free size factor k = TH50/R_d. The equations are those of SYN14's syn14_bend.py (rigid halo, first live halo) and of its blind repeat's live.py
(second live halo); only the loops are gone. rds1_check.py shows that the stored numbers of both come back at the old sizes. Reads measured warps only through fitter(). Information only; footings never pooled."""
import os, sys, math, io, contextlib
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np; np.seterr(all="ignore"); from astropy.io import fits
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); SYN = os.path.join(ROOT, "closure_2026_12_21", "SYN_joins_and_outside_equations"); S14 = os.path.join(SYN, "SYN14_real_discs"); ED = os.path.join(ROOT, "_external_data", "syn14_warps"); XD = os.path.join(ROOT, "_external_data", "rds1"); sys.path[:0] = [os.path.join(SYN, "SYN12_unequal_fall_warps"), S14, os.path.join(S14, "repeat")]
import syn12_disc as sd, stiff as st2; from syn12_lib import A0, GM
KAP = {0.1: 1.332, 0.2: 1.569, 0.3: 1.708}; HS = (0.1, 0.2, 0.3); FOOT = ("canonical", "alt"); NB = sd.NB; G_ = 4.30091e-6; KMS = 1e6 / 3.0857e19
S_ = np.load(ED + "/sources.npz"); N = np.load(ED + "/measurement/measurement/new_w1.npz"); H = np.load(ED + "/catalogue/catalogue/warp_halos.npy"); I = S_["rows"]; own = S_["own"]; Mb = S_["Mb"][own]; D = S_["dD"]; th = np.asarray(N["th50"], float)[I]; T50 = th / 206265 * D * 1e3      # kpc
Vv, rs0 = 10 ** H[I, 9], 10 ** H[I, 11]; M0 = Vv ** 3 / (10 * G_ * 0.07); R0 = G_ * M0 / Vv ** 2; OB = np.load(ED + "/bend.npz")["ob"]
def size(k): return np.clip(T50 / k, 0.3, 30)
# ---- tables
_t = {}
def table(kind, h):
    if (kind, h) not in _t: z = np.load(os.path.join(XD, f"stiff_{kind}_{h}.npz")); _t[kind, h] = {k: z[k] for k in z.files}; assert all(np.isfinite(v).all() for v in _t[kind, h].values())
    return _t[kind, h]
def row(x, X, T):
    """linear in x, clipped; T [node, ...] -> [disc, ...]"""
    x = np.clip(x, X[0], X[-1]); j = np.clip(np.searchsorted(X, x, side="right") - 1, 0, len(X) - 2); t = (x - X[j]) / (X[j + 1] - X[j]); s = (slice(None),) + (None,) * (T.ndim - 1); return (1 - t)[s] * T[j] + t[s] * T[j + 1]
# ---- projection and filter with the window 3 TH50 = 3 k R_d
_w = {}
def wv(k):
    if k not in _w:
        LX = 3 * k; xx = np.linspace(-LX, LX, 201); yy = np.linspace(-14, 14, 1401); R = np.sqrt(xx[:, None] ** 2 + yy ** 2); wl = np.exp(-R); Ix = wl.sum(1); wl /= Ix[:, None]; w = np.sqrt(Ix / Ix.max()); X = np.stack([np.ones_like(xx), xx, np.sqrt(np.abs(xx))], 1) * w[:, None]
        _w[k] = 0.5 * LX ** -0.5 / 3.75 * ((np.linalg.pinv(X)[2] * w) @ np.einsum("jxy,xy->xj", sd.basis(R), wl)), st2.project(1.0, L=LX)[0]
    return _w[k]
rr = (np.arange(1400) + 0.5) * 0.01; B1 = sd.basis(rr); sg = np.exp(-rr) * rr * 0.01; BB = np.einsum("ik,jk,k->kij", B1, B1, sg).reshape(len(rr), -1)
def geo(lo, hi, n): return lo[:, None] * np.exp(np.log(hi / lo)[:, None] * np.linspace(0, 1, n))
def lerp(x, r, f):
    """f given on geometric grids r [disc, n], linear in r, at x [disc, m]"""
    l = np.log(r[:, 1] / r[:, 0])[:, None]; n = r.shape[1]; j = np.clip((np.log(x / r[:, :1]) / l).astype(int), 0, n - 2); a = lambda q, s: np.take_along_axis(q, j + s, 1); j = np.where(x < a(r, 0), np.maximum(j - 1, 0), np.where(x > a(r, 1), np.minimum(j + 1, n - 2), j)); t = np.clip((x - a(r, 0)) / (a(r, 1) - a(r, 0)), 0, 1); return a(f, 0) * (1 - t) + a(f, 1) * t
def grad(f, r):
    """numpy.gradient on uneven grids, row by row"""
    h = np.diff(r, axis=1); a, b = h[:, :-1], h[:, 1:]; o = np.empty_like(f); o[:, 1:-1] = (a ** 2 * f[:, 2:] + (b ** 2 - a ** 2) * f[:, 1:-1] - b ** 2 * f[:, :-2]) / (a * b * (a + b)); o[:, 0] = (f[:, 1] - f[:, 0]) / h[:, 0]; o[:, -1] = (f[:, -1] - f[:, -2]) / h[:, -1]; return o
def tri(up, di, lo, b):
    """tridiagonal, all discs at once; up[j] multiplies x[j+1], lo[j] multiplies x[j-1]"""
    n = di.shape[1]; c, d = np.empty_like(di), np.empty_like(di); c[:, 0] = up[:, 0] / di[:, 0]; d[:, 0] = b[:, 0] / di[:, 0]
    for j in range(1, n): m = di[:, j] - lo[:, j] * c[:, j - 1]; c[:, j] = up[:, j] / m; d[:, j] = (b[:, j] - lo[:, j] * d[:, j - 1]) / m
    x = np.empty_like(di); x[:, -1] = d[:, -1]
    for j in range(n - 2, -1, -1): x[:, j] = d[:, j] - c[:, j] * x[:, j + 1]
    return x
def bend1(q, Mb_, Rd, M, R2, rs, g, tab, k, live=True):
    """SYN14's rings: (rigid, live 1, balance of live 1), w1 per m/s^2 before the image step"""
    t = row(np.log(np.clip(q, tab["QG"][0], tab["QG"][-1])), np.log(tab["QG"]), tab["T"]); n = len(q); m, E = t[:, :NB], t[:, NB:2 * NB]; S = ((t[:, 2 * NB:2 * NB + NB * NB] + t[:, 2 * NB + NB * NB:]) * q[:, None]).reshape(n, NB, NB); S[:, range(NB), range(NB)] -= S.sum(2)
    aR = GM * Mb_ / (Rd * 1e-3) ** 2 / q; r = geo(np.full(n, 1e-3), 30 * R2, 900); x = r / rs[:, None]; rho = x ** -g * (1 + x) ** (g - 3) * np.exp(-(r / (1.5 * R2[:, None])) ** 2); l = np.log(r[:, 1] / r[:, 0])[:, None]; f = rho * r ** 3; mc = np.concatenate([np.zeros((n, 1)), np.cumsum(0.5 * (f[:, 1:] + f[:, :-1]) * l, 1)], 1) + f[:, :1] / (3 - g); nm = (M / lerp(R2[:, None], r, mc)[:, 0])[:, None]; Mc, rho = mc * nm, rho * nm / (4 * np.pi)
    R_ = rr * Rd[:, None]; Mr = lerp(R_, r, Mc) / Mb_[:, None]; fr = Mc[:, -1] / (Mc[:, -1] + Mb_); Hm = ((Mr * q[:, None] / rr ** 3) @ BB).reshape(n, NB, NB); rhs = (E - (1 - fr)[:, None] * m) / aR[:, None]; W = wv(k)[0]; A = S + Hm; rig = np.linalg.solve(A, rhs[..., None])[..., 0] @ W
    if not live: return rig, None, None
    y = r / Rd[:, None]; Md = Mb_[:, None] * (1 - (1 + y) * np.exp(-y)); kp = 4 * np.pi * grad(rho, r) * r ** 4 / (Mc + Md); di = -2 / l ** 2 - 2 - kp; up = np.broadcast_to(1 / l ** 2 + 0.5 / l, di.shape).copy(); lo = np.broadcast_to(1 / l ** 2 - 0.5 / l, di.shape).copy(); b = kp * r; di[:, 0] = (-1 / l - 1)[:, 0]; up[:, 0] = (1 / l)[:, 0]; b[:, 0] = 0; di[:, -1] = (1 / l + 2)[:, 0]; lo[:, -1] = (-1 / l)[:, 0]; b[:, -1] = 0
    p = tri(up, di, lo, b); w = grad(Md, r); chk = (w * (grad(p, r) / 3 + 2 * p / (3 * r)) * grad(r, np.broadcast_to(np.arange(900.0), r.shape))).sum(1) / Mb_ / (Mc[:, -1] / Mb_)
    h1 = Hm.sum(2); P2 = lerp(R_, r, p / r) @ (B1 * sg).T; Z = A - h1[:, :, None] * h1[:, None, :] / h1.sum(1)[:, None, None]; z = np.einsum("nij,nj->ni", np.linalg.pinv(Z), rhs - P2 * (rhs.sum(1) / P2.sum(1))[:, None]); return rig, z @ W, chk
n2 = 1500; r2 = (np.arange(n2) + 0.5) * 14 / n2; w2 = r2 * np.exp(-r2); w2 = w2 / w2.sum(); NODE = st2.NODE; T2 = np.array([np.interp(r2, NODE, e) for e in np.eye(len(NODE))]); m2 = T2 @ w2; TT = np.einsum("ik,jk,k->kij", T2, T2, w2).reshape(n2, -1); NN = len(NODE)
def bend2(foot, Mb_, Rd, M, R2, rs, g, tab, k, nt=1400, width=0.1):
    """the blind repeat's rings and live halo (main route): (rigid, live, balance over round shells), w1 per m/s^2; lengths to Mpc inside"""
    Rd, R2, rs = Rd * 1e-3, R2 * 1e-3, rs * 1e-3; n = len(Rd); r = geo(2e-4 * Rd, 6 * R2, nt); d = np.log(r[:, 1] / r[:, 0])[:, None]; x = r / rs[:, None]; e = np.clip((r - R2[:, None]) / (width * R2[:, None]), -60, 60); T = 1 / (1 + np.exp(e)); rho = x ** -g * (1 + x) ** (g - 3)
    c = lambda f: np.concatenate([np.zeros((n, 1)), np.cumsum(0.5 * (f[:, 1:] + f[:, :-1]) * d, 1)], 1) + f[:, :1] / (3 - g); nm = (M / lerp(R2[:, None], r, c(rho * r ** 3))[:, 0])[:, None]; Mh = nm * c(rho * T * r ** 3); Mt = Mh[:, -1]; dl = -g - (3 - g) * x / (1 + x) - r / (width * R2[:, None]) * (1 - T); y = r / Rd[:, None]; md = Mb_[:, None] * np.where(y < 1e-3, y * y / 2 - y ** 3 / 3, 1 - np.exp(-y) * (1 + y))
    q = nm * rho * T * r ** 3 * dl / (Mh + md); nu2 = GM * Mh / r ** 3; lam = np.where(q[:, 0] > -2.25, (-3 + np.sqrt(np.maximum(9 + 4 * q[:, 0], 0))) / 2, -1.5); fb = Mb_ / (Mb_ + Mt); d1 = d[:, 0]; di = -2 / d ** 2 - q; up = np.broadcast_to(1 / d ** 2 + 1.5 / d, di.shape).copy(); lo = np.broadcast_to(1 / d ** 2 - 1.5 / d, di.shape).copy(); l0, u0 = 1 / d1 ** 2 - 1.5 / d1, 1 / d1 ** 2 + 1.5 / d1; di[:, 0] += -2 * d1 * lam * l0; up[:, 0] += l0; di[:, -1] += -6 * d1 * u0; lo[:, -1] += u0; b = np.zeros_like(di); b[:, -1] -= 2 * d1 * u0 * 3 * fb
    w = tri(up, di, lo, b); wt = grad(w, np.log(r)); dm = grad(md, np.broadcast_to(np.arange(float(nt)), md.shape)); chk = (((w + wt / 3) * dm).sum(1) / dm.sum(1) - fb) / (1 - fb)
    gd = GM * Mb_ / Rd ** 2; ly = np.log10(gd / A0[foot]); K = gd[:, None, None] * (tab["KN"][0] + row(ly, tab["ly"], tab["KL"])); K = (K + K.transpose(0, 2, 1)) / 2; K[:, range(NN), range(NN)] -= K.sum(2); X = np.broadcast_to(r2, (n, n2)) * Rd[:, None]; MM = ((lerp(X, r, nu2) * Rd[:, None]) @ TT).reshape(n, NN, NN); A = K + MM; P = wv(k)[1]
    rig = np.linalg.solve(A, (m2[None] * (1 - fb)[:, None])[..., None])[..., 0] @ P; liv = np.linalg.solve(A, (((1 - lerp(X, r, w)) * w2) @ T2.T)[..., None])[..., 0] @ P; return rig, liv, chk
def qof(foot, Mb_, Rd): return GM * Mb_ / (Rd * 1e-3) ** 2 / A0[foot]
def largest(Mb_, Rd, M, R2, rs):
    """SYN14's 'what the halo can hold': largest mean pull of the cold halo on a round disc, slope 0.5, m/s^2"""
    x = np.geomspace(0.01, 20, 300); f = x ** -0.5 * (1 + x) ** -2.5 * x ** 3; m = np.concatenate([[0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(np.log(x)))]) + f[0] / 2.5
    return np.array([np.max(np.interp(x * a, x * a, m) / np.interp(R, x * a, m) * Mh / ((x * a) ** 2 + (1.7 * d) ** 2)) for a, R, Mh, d in zip(rs, R2, M, Rd)]) * G_ * KMS * (1 + Mb_ / M)
def counted(factor=1.0):
    """ALL17's counted halo of each disc: cold mass, R200, r_s [Msun, kpc]"""
    sys.path.insert(0, os.path.join(HERE, "..", "ALL17_one_candidate"))
    with contextlib.redirect_stdout(io.StringIO()): import all17_lib as A7
    Mc = Mb * 10 ** np.interp(np.log10(Mb), A7.L.LGB, A7.L.LGL - A7.L.LGB); RC = 3 * 0.07 ** 2 / (8 * np.pi * G_); c = 5.71 * (Mc / (2e12 / 0.7)) ** -0.084; R = (3 * Mc / (800 * np.pi * RC)) ** (1 / 3); return factor * Mc * 5.41 / 6.41, R, R / c
AMOUNT = {"canonical": (1, 0.77, 0.61, 0.53, 0.32), "alt": (1, 0.67, 0.59, 0.50, 0.30)}
def bends_raw(foot, h, g, mb, T5, M, R2, rs, ob, k):
    """w1 per m/s^2 with the image step: rigid, live 1, live 2 (= rigid x the blind program's live over rigid), and which discs balance"""
    Rd = np.clip(T5 / k, 0.3, 30); r1, l1, c1 = bend1(qof(foot, mb, Rd), mb, Rd, M, R2, rs, g, table("series", h), k); r_, l_, c2 = bend2(foot, mb, Rd, M, R2, rs, g, table("mesh", h), k)
    return dict(rigid=r1 * ob, live1=l1 * ob, live2=r1 * ob * l_ / r_, ok1=np.abs(c1 - 1) < 0.05, ok2=np.abs(c2 - 1) < 0.05, mesh_rigid=r_ * ob)
def bends(foot, h, g, M, R2, rs, k=None, sz=1.0, ms=1.0): return bends_raw(foot, h, g, Mb * ms, T50, M, R2, rs, OB, (KAP[h] if k is None else k) / sz)
def fitter(foot, mode="mock"):
    """SYN14's fit program, run unedited up to its mode switch: its data, forecasts, likelihood and fit"""
    old = sys.argv; sys.argv = ["x", mode, foot]; src = open(S14 + "/syn14_fit.py").read().split('if mode == "mock":')[0].replace('open(os.path.join(HERE, f"syn14_fit_{mode}_{foot}.out"), "w")', 'open(os.devnull, "w")').replace("print(*a, flush=True); print(*a, file=O, flush=True)", "pass"); g = {"__name__": "f", "__file__": S14 + "/syn14_fit.py"}; exec(compile(src, "syn14_fit", "exec"), g); sys.argv = old; return g
