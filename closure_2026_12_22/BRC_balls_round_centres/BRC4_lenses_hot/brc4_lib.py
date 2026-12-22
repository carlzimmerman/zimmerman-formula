"""BRC4 library: balls round the centre, terms T1 (galaxy law on ordinary matter) and T2 (far law on all matter), for round systems. Own code for the law; halos, halo answer and constants from BLW6's library (read only).
Units: kpc, Msun, pulls in m/s^2; inside the law tables G = a0 = 1. All formulas: CANDIDATES.md section 1.
MUTATE on the command line: a0 times 2. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math
HERE = os.path.dirname(os.path.abspath(__file__)); _a = list(sys.argv); MUT = "MUTATE" in _a[1:]; sys.argv = _a[:1]
sys.path.insert(0, os.path.join(HERE, "..", "..", "BLW_window_law", "BLW6_with_cold"))
from blw6_lib import np, GK, A0 as A0_, FEET, X5, RHOB0, NWT, REPO, m200, shells, answer, par, coldin
sys.argv = _a; A0 = {f: a * (2 if MUT else 1) for f, a in A0_.items()}
P_, F_, LCUT = .5, 3., .03                                                    # by hand, frozen: power of the determinant, blur s = r^2/F_, L = 30 pc
law = lambda b: .5 * b + np.sqrt(.25 * b * b + b)                             # a0 = 1
ystar = lambda sig: sig / (1 - sig)                                           # T2 is on where N < ystar a0
# ---- lone point mass: solve H - (law's extra) so that pull + push of D = the wanted extra
DL = .05; LY = np.arange(math.log(1e-16), math.log(1e10), DL); Y = np.exp(LY); N_ = len(Y)
_r = Y ** -.5; _w = np.full(N_, DL); _w[0] = _w[-1] = DL / 2
CUM = np.tril(np.ones((N_, N_)), 0) * (Y * DL)[None]; CUM[:, 0] *= .5; CUM[np.arange(N_), np.arange(N_)] *= .5; CUM[0] = 0; CUM[:, 0] += 2 / 3 * Y[0]        # I(y) = Int_0^y K dy, the start as K ~ sqrt(y)
_t = F_ * _r[:, None] ** 2 / _r[None] ** 2
PUSH = (P_ * np.exp(-_t / 2) * 2 * F_ * _r[:, None] / _r[None] ** 2 * (1 - _t / 2) * (_r * _w / 2)[None] / Y[None]) @ CUM   # push at x of a lone point: matrix on K
class Table:
    """K(y) and its integral I(y), y = G m/(a0 r^2)"""
    def __init__(s, K): s.K = K; s.hi = np.maximum.accumulate(K); s.I = CUM @ K; s.top = float(K[-1])
    def k(s, y): return np.interp(np.log(np.maximum(y, 1e-300)), LY, s.K, left=0.) * (y > 0)
    def i(s, y): L = np.log(np.maximum(y, 1e-300)); return np.where(L > LY[-1], s.I[-1] + s.top * (y - Y[-1]), np.interp(L, LY, s.I, left=0.)) * (y > 0)
    def beside(s, y, c):
        """beside a cold pull c: Int_0^y [K - c]_+ dy' and the length of the stretch in y' where K > c. K may rise, sink and rise again (H does), so the bracket is summed as it stands"""
        o, g = s.i(y), np.array(y, float); top = np.interp(np.log(np.maximum(y, 1e-300)), LY, s.hi, left=0.); dead = (c > 0) & (c >= top); o[dead] = 0; g[dead] = 0; j = np.flatnonzero((c > 0) & (y > 0) & ~dead)
        if not len(j): return o, g
        a, b = J0, J1; L = np.clip((np.log(np.maximum(y[j], 1e-300)) - LY[a]) / DL, 0, b - a - 1.001); i = L.astype(int); w = L - i
        for lo in range(0, len(j), 200):
            q = slice(lo, lo + 200); d = s.K[None, a:b] - c[j[q]][:, None]; e = np.maximum(d, 0) * Y[None, a:b]; f0, f1 = d[:, :-1], d[:, 1:]; fr = np.where((f0 > 0) & (f1 > 0), 1., np.where((f0 <= 0) & (f1 <= 0), 0., np.maximum(f0, f1) / np.maximum(np.abs(f1 - f0), 1e-300))); fr = np.where(np.isfinite(fr), fr, 0)
            v = np.where(fr == 1, .5 * (e[:, 1:] + e[:, :-1]), .5 * np.maximum(e[:, 1:], e[:, :-1]) * fr) * DL; n = fr * (Y[a + 1:b] - Y[a:b - 1])[None]; k = np.arange(d.shape[0]); V = np.c_[0 * k, np.cumsum(v, 1)]; M = np.c_[0 * k, np.cumsum(n, 1)]; m, u = i[q], w[q]; o[j[q]] = V[k, m] * (1 - u) + V[k, m + 1] * u; g[j[q]] = M[k, m] * (1 - u) + M[k, m + 1] * u
        big = j[y[j] > Y[b - 2]]; o[big] = s.i(y[big]) - c[big] * y[big] if len(big) and (s.K[a:b].min() >= 0) and (c[big] < .4).all() else o[big]; g[big] = np.where(c[big] < .4, y[big], g[big]); return np.maximum(o, 0), g
J0, J1 = int(np.searchsorted(LY, math.log(1e-13))), int(np.searchsorted(LY, math.log(1e9)))
h1 = law(Y) - Y
def table1(solved=True):
    K = np.linalg.solve(np.eye(N_) + PUSH, h1) if solved else h1.copy(); T = Table(K); i = int(np.argmax(K[:-60])); T.peak = (float(Y[i]), float(K[i]), float(K[i:-60].min()), float(K[-60])); return T
def table2(sig, solved=True, signed=False):
    h = law(sig * Y) - Y; h = np.where(Y < ystar(sig), h, 0.)
    if not solved: return Table(h)
    if signed: return Table(np.linalg.solve(np.eye(N_) + PUSH, h))
    on = h > 0
    for _ in range(200):                                                       # K >= 0; pull + push = h where K > 0
        K = np.zeros(N_); i = np.flatnonzero(on); K[i] = np.linalg.solve(np.eye(len(i)) + PUSH[np.ix_(i, i)], h[i]); gap = h - PUSH @ K; new = (on & (K > 0)) | (~on & (gap > 1e-12))
        if (new == on).all(): break
        on = new
    return Table(np.maximum(K, 0))
_T = {}
def tab(kind, sig=0., solved=True, signed=False):
    k = (kind, round(sig, 6), solved, signed)
    if k not in _T: _T[k] = table1(solved) if kind == 1 else table2(sig, solved, signed)
    return _T[k]
# ---- round systems
class Matter:
    """a point and spread matter given by its enclosed mass C at the edges e; between edges C runs straight in log r"""
    def __init__(s, point=0., e=None, C=None):
        s.p = float(point); s.e = np.zeros(0) if e is None else np.asarray(e, float); s.C = np.zeros(0) if C is None else np.asarray(C, float); s.n = len(s.e); s.tot = float(s.C[-1]) if s.n else 0.
        if s.n: s.m = np.diff(np.r_[0., s.C]); s.rs = np.r_[s.e[0] * .7, np.sqrt(s.e[1:] * s.e[:-1])]                       # shells for the blur
    def inside(s, r):
        if not s.n: return s.p + 0 * r
        return s.p + np.where(r < s.e[0], s.C[0] * (r / s.e[0]) ** 2, np.interp(np.log(r), np.log(s.e), s.C))
    def plus(s, o):
        if not o.n: return Matter(s.p + o.p, s.e, s.C)
        if not s.n: return Matter(s.p + o.p, o.e, o.C)
        e = np.union1d(s.e, o.e); return Matter(s.p + o.p, e, s.inside(e) - s.p + o.inside(e) - o.p)
    def blur(s, ss):
        """A and B over n0: blurred density at the centre and -s times its second derivative"""
        if not s.n: return s.p + 0 * ss, s.p + 0 * ss
        u = s.rs[None] ** 2 / ss[:, None]; e = np.exp(-u / 2) * s.m[None]; return s.p + e.sum(1), s.p + (e * (1 - u / 3)).sum(1)
R_ = np.exp(np.arange(math.log(LCUT), math.log(4e5), .04)); DR = R_ * .04; S_ = R_ ** 2 / F_; N0 = (2 * math.pi * S_) ** -1.5
class Opt:
    """readings. sig 0: no T2; t1 False: no T1. X1, X2; mean "z" physical at z, "today"; X1, X2 raised by one if inrho; push: D's push; solved: H and H2 solved; larger: only the larger extra pull; dfac: quick look's D (all mass of the ball as a point)"""
    def __init__(s, sig=.05, t1=True, X1=100., X2=1., mean="z", inrho=False, push=True, solved=True, signed=False, larger=False, ballD=False, K2=None, sub=None): s.__dict__.update(sig=sig, t1=t1, X1=X1 + inrho, X2=X2 + inrho, mean=mean, push=push, solved=solved, signed=signed, larger=larger, ballD=ballD, K2=K2, sub=sub)
    def but(s, **k): o = Opt(); o.__dict__.update(s.__dict__); o.__dict__.update(k); return o
def _D(m, X, rho, ballM=None):
    A, B = m.blur(S_) if ballM is None else (ballM, ballM); den = np.maximum(A + X * rho / N0, 1e-300); B = np.maximum(B, 0); q = B / den; return q ** (3 * P_), q ** (3 * P_ - 1) / den, q ** (3 * P_) / den        # D, D/B, D/(A + X rho) (both over n0)
def _push(x, V, Db, Da):
    """pull at x from the change of D; V in the units of pull times mass"""
    t = x[:, None] ** 2 / S_[None]; e = np.exp(-t / 2) * 2 * x[:, None] / S_[None]; return P_ * (e * ((1.5 * Db - 1.5 * Da) + Db * (1 - t / 2))) @ (V * DR)
def extra(x, ob, co, z, foot, o, energy=False):
    """ob, co: Matter, ordinary and cold (excess over the mean). -> dict of extra inward pulls at x: t1, p1 (T1 and its push, on ordinary matter and light), c1 (T1's reaction on the cold part), t2, p2 (on everything)"""
    x = np.atleast_1d(np.asarray(x, float)); a0 = A0[foot]; f = (1 + z) ** 3 if o.mean == "z" else 1.; O = dict(t1=0 * x, p1=0 * x, c1=0 * x, t2=0 * x, p2=0 * x); T = 0.; U = a0 / GK * R_ ** 2                      # U: mass that has pull a0 at R_
    if o.t1:
        F = tab(1, 0., o.solved); Mb, C = np.maximum(ob.inside(R_), 0), np.maximum(co.inside(R_), 0); y, c = Mb / U, C / U; k = F.k(y); v, yo = F.beside(y, c); V = a0 * U * v; D, Db, Da = _D(ob, o.X1, RHOB0 * f, Mb if o.ballD else None)
        g = lambda v: np.interp(np.log(x), np.log(R_), v); O["t1"] = g(D * np.maximum(k - c, 0) * a0); O["c1"] = -g(D * yo * a0); O["p1"] = _push(x, V, Db, Da) if o.push else 0 * x; T += float((D * V * DR).sum())
    if o.sig or o.K2 is not None:
        F = o.K2 if o.K2 is not None else tab(2, o.sig, o.solved, o.signed); al = ob.plus(co) if co.n or co.p else ob; M = np.maximum(al.inside(R_) - (0 if o.sub is None else 4 * math.pi / 3 * (1 + X5) * RHOB0 * f * (R_ if o.sub == "empty" else np.minimum(R_, al.e[-1])) ** 3), 0); y = M / U; V = a0 * U * F.i(y); D, Db, Da = _D(al, o.X2, (1 + X5) * RHOB0 * f, M if o.ballD else None)
        g = lambda v: np.interp(np.log(x), np.log(R_), v); O["t2"] = g(D * F.k(y) * a0); O["p2"] = _push(x, V, Db, Da) if o.push else 0 * x; T += float((D * V * DR).sum()); O["D2"] = g(D)
    if energy: return T
    return O
def on_light(O, o): a, b = O["t1"] + O["p1"], O["t2"] + O["p2"]; return np.maximum(a, b) if o.larger else a + b
def on_cold(O, o): return O["c1"] + O["t2"] + O["p2"]
def answered(co, R2, f_r, f):
    """the cold part with its enclosed mass changed by f(r) inside R2; matter beyond R2 stays as it is"""
    i = co.e <= R2 * (1 + 1e-9); C = co.C.copy(); k = int(i.sum()) - 1; new = np.maximum.accumulate(C[i] * np.interp(np.log(co.e[i]), np.log(f_r), f)); C[~i] += new[-1] - C[k]; C[i] = new; return Matter(0., co.e, C)
def system(x, ob, co, z, foot, o, R2=None, react=True, far_in_answer=True, more=False):
    """effective mass inside x (Msun) read by light and gas: Newton of everything after the halo's answer, plus T1 and T2. react False: the halo as given. o None: no law"""
    x = np.atleast_1d(np.asarray(x, float))
    if co.n and react:
        R2 = co.e[-1] if R2 is None else R2; rg = np.geomspace(.01, 1, 14) * R2; c0 = GK * co.inside(rg) / rg ** 2; y = GK * ob.inside(rg) / rg ** 2 + c0
        if o is not None: O = extra(rg, ob, co, z, foot, o); y = y + (on_cold(O, o) if far_in_answer else O["c1"])
        co = answered(co, R2, rg, answer(y, c0))
    M = ob.inside(x) + co.inside(x)
    if o is None: return (M, co, None) if more else M
    O = extra(x, ob, co, z, foot, o); M = M + on_light(O, o) * x ** 2 / GK; return (M, co, O) if more else M
NONE = Matter()
def halo(M200, z, n=200):
    """BLW6's counted halo (its coldin), cut at R200"""
    R2 = float(par(M200, z)[1]); e = np.geomspace(1e-3 * R2, R2, n); return Matter(0., e, coldin(M200, e, z))
def cluster(RM, Mb, M200, c, R200, z, foot, arm):
    """for G13a's harness (SI in, SI out): everything beside the ordinary matter inside RM. arm as in brc4_g13a.py. The harness has its own concentration c and R200"""
    MS, KP = 1.98847e30, 3.0856775814913673e19; e, cf, lw = arm.split("_"); r = np.maximum(RM / KP, 1e-3); B = np.maximum.accumulate(np.maximum(Mb, 0.)) / MS; u, i = np.unique(r, return_index=True); ob = Matter(0., u, B[i]); M, R2 = M200 / MS, R200 / KP; c = c * float(cf); mn_ = lambda x: np.log1p(x) - x / (1 + x); a0 = A0[foot]
    if lw == "lawalone": q = GK * B / r ** 2; T = B * law(q / a0) / np.maximum(q / a0, 1e-300)
    else:
        top = dict(cut=1., long=4.)[e]; ed = np.r_[np.geomspace(1e-3 * R2, R2, 200), R2 * np.geomspace(1, top, 100)[1:] if top > 1 else []]; co = Matter(0., ed, X5 / (1 + X5) * M * mn_(ed * c / R2) / mn_(c)); X2 = 10. if lw.startswith("x10") else 1.; lw = lw.replace("x10", "")
        o = None if lw == "none" else Opt(sig=0.) if lw == "T1o" else Opt(sig=float(lw[4:]), X2=X2) if lw.startswith("both") else Opt(sig=float(lw[3:]), t1=False, X2=X2); T = system(r, ob, co, z, foot, o, R2=R2)
    return np.maximum.accumulate(np.maximum(T - B, 0.)) * MS
