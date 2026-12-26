"""HBM5: the first program with the referee's repair, nothing else touched. Each turbulence-and-rise node has its own line width in the chance to be found."""
import both, ctypes, math, numpy as np
C = ctypes.CDLL(both.W + "/repair.dylib").own; C.restype = None; p_ = lambda a: a.ctypes.data_as(ctypes.c_void_p)
THIN = 2
class P1R(both.P1):
    def __init__(m, s, ft, X=None, fix=None, opt=None, sigp=(7.5, 1.5)):
        super().__init__(s, ft, X); m.opt.update(opt or {}); m.fix = fix or {}; m.sigp = sigp; m.wt = {}
        m.names = [n for n in m.names if n not in m.fix and (m.opt["det"] or n not in ("tA", "dA", "wA"))]; k = [both.names(s).index(n) for n in m.names]; m.lo, m.hi = m.lo[k], m.hi[k]; m.fast = [i for i, n in enumerate(m.names) if n in ("D", "s", "f", "q0", "ggA", "ggC", "eA", "eC")]
        L = m.h.L
        for k, x in m.X.items(): W = np.array(m.h.FW[x.S.kind]); q = (len(m.h.SG) - 1) // (len(x.sg) - 1); W = W[:, ::q, ::q].reshape(len(L.LU), -1).T; ns, nt = len(x.sg), len(x.tg); q2 = THIN if len(x.sg) == 17 else 1; m.th = np.arange(ns * nt).reshape(ns, nt)[::q2, ::q2].ravel(); m.tw = (_thin(ns, q2)[:, None] * _thin(nt, q2)[None]); m.wt[k] = np.ascontiguousarray((1 / np.sqrt(W) if x.S.kind == "A" else .5 * np.log10(W))[m.th])
    def prior(m, p):
        if (p <= m.lo).any() or (p >= m.hi).any(): return -np.inf
        d = dict(zip(m.names, p)); return -.5 * ((d["s"] / .2) ** 2 + ((d["sig0"] - m.sigp[0]) / m.sigp[1]) ** 2 + d["ts"] ** 2 + (d["tr"] / .2) ** 2)
    def start(m, r): lo = dict(zip(both.names("AC"), range(99))); x = both.P1.start(_N(both.names("AC")), r); return np.array([x[lo[n]] for n in m.names])
    def like(m, p): d = {**dict(zip(m.names, p)), **m.fix}; return float(sum(m.gal(k, d).sum() for k in m.X))
    def gal(m, k, d, parts=False):
        h, L, X = m.h, m.h.L, m.X[k]; S = X.S; D, s, f, g, sig, rt, q0, eq, ts, tr = (d[n] for n in ("D", "s", "f", "gg" + k, "sig0", "rt0", "q0", "e" + k, "ts", "tr"))
        w = np.exp(-.5 * ((X.sf - sig) / ts) ** 2 - .5 * ((X.tf - rt) / tr) ** 2); w /= w.sum(); V2 = 10 ** (2 * S.V[m.ft] + D)[:, None] * X.rise - (L.KP * X.sf ** 2 if m.opt["adc"] else 0); LV = np.ascontiguousarray(.5 * np.log10(np.maximum(V2, 1.)))
        sk = max(s / 2, .4 * L.DLU); G = np.exp(-.5 * ((h.DG[None] - L.LSI[:, None]) / sk) ** 2) * L.DLU / (sk * math.sqrt(2 * math.pi)); q = np.sqrt(L.CI ** 2 * (1 - q0 ** 2) + q0 ** 2); wq = q ** g; wq /= wq.sum()
        a = wq * np.exp(L.rice(S.e[:, None], 1 - q[None], eq)); a = f * a + (1 - f) * a.sum(1, keepdims=True) / L.NCI; kap = np.ascontiguousarray(a @ G); num, den = np.empty(S.n), np.ones(S.n); one = np.ones((S.n, len(h.MG)))
        h.F(S.n, len(w), len(L.LU), len(h.DG), X.E, X.r0, X.r1, LV, w, kap, h.DG[0], h.HH, L.LU[0], L.DLU, one, len(h.MG), h.MG[0], h.MG[1] - h.MG[0], num, den); Po = 1.
        if m.opt["det"]:
            k0 = np.ascontiguousarray((f * wq + (1 - f) / L.NCI) @ G)
            if k == "A": A, B, Po = np.full(S.n, -d["tA"]), S.snc.astype(float).copy(), L.phi(S.own - d["tA"])
            else: A, B, Po = (S.lS + 1.207 + d["dA"]) / d["wA"], np.full(S.n, -1 / d["wA"]), L.phi((S.own + d["dA"]) / d["wA"])
            den = np.empty(S.n); D_ = ctypes.c_double; wt = w[m.th] * m.tw.ravel(); wt = np.ascontiguousarray(wt / wt.sum()); LT = np.ascontiguousarray(LV[:, m.th]); C(S.n, len(wt), len(L.LU), len(h.DG), p_(LT), p_(wt), p_(k0), D_(h.DG[0]), D_(h.HH), D_(L.LU[0]), p_(np.ascontiguousarray(A)), p_(np.ascontiguousarray(B)), p_(m.wt[k]), p_(den))
        else: den = np.ones(S.n)
        r = np.log(np.maximum(num * Po, 1e-300)) - np.log(np.maximum(den, 1e-12)); return (r, np.log(np.maximum(num, 1e-300)), np.log(den)) if parts else r
def _thin(n, q):
    """weights of the kept nodes so that a full-weight sum over all n nodes is matched: ends 1/q + (1 - 1/q)/2"""
    k = len(range(0, n, q)); w = np.ones(k); w[[0, -1]] = (1 + q) / (2 * q); return w
class _N(both.Base):
    def __init__(m, n): m.names = n
