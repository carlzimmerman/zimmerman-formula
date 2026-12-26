"""HBM5: both programs' own likelihoods, unedited, behind one door. P1(sample, footing).lnp(p), P2(...).lnp(p), same parameter names and order."""
import os, sys, json
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(k, "1")
import warnings; warnings.filterwarnings("ignore")
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); R = os.path.abspath(H + "/../.."); D1 = R + "/closure_2026_12_24/HBM3_turbulence_and_rise_vary"; D2 = R + "/closure_2026_12_24/HBM4_second_program"; W = R + "/_external_data/hbm5"; os.makedirs(W, exist_ok=True)
sys.path[:0] = [D1, D2]
BOX = dict(D=(-1.6, .8), s=(.02, .8), f=(0, 1), sig0=(4, 12), rt0=(.02, 1.4), ts=(.3, 3), tr=(.06, .6), q0=(.15, .5), ggA=(-1, 3), eA=(.02, .2), ggC=(-1, 3), eC=(.02, .2), tA=(3, 7), dA=(-.2, .8), wA=(.03, .3))
def names(s): return ["D", "s", "f", "sig0", "rt0", "ts", "tr", "q0"] + (["ggA", "eA"] if "A" in s else []) + (["ggC", "eC"] if "C" in s else []) + (["tA"] if "A" in s else []) + (["dA", "wA"] if "C" in s else [])
class Base:
    def setup(m, s):
        m.names = names(s); m.lo = np.array([BOX[n][0] for n in m.names], float); m.hi = np.array([BOX[n][1] for n in m.names], float); m.fast = [i for i, n in enumerate(m.names) if n in ("D", "s", "f", "q0", "ggA", "ggC", "eA", "eC")]
    def prior(m, p):
        if (p <= m.lo).any() or (p >= m.hi).any(): return -np.inf
        d = dict(zip(m.names, p)); return -.5 * ((d["s"] / .2) ** 2 + ((d["sig0"] - 7.5) / 1.5) ** 2 + d["ts"] ** 2 + (d["tr"] / .2) ** 2)
    def lnp(m, p): q = m.prior(p); return q + m.like(p) if np.isfinite(q) else q
    def start(m, r):
        lo = dict(D=-.6, s=.1, f=.1, sig0=6.5, rt0=.2, ts=.4, tr=.1, q0=.25, ggA=0, ggC=0, eA=.05, eC=.05, tA=4, dA=0, wA=.08); hi = dict(D=.1, s=.3, f=.9, sig0=10, rt0=1.2, ts=1.8, tr=.5, q0=.47, ggA=2, ggC=2, eA=.15, eC=.15, tA=6.8, dA=.5, wA=.25)
        return np.array([r.uniform(lo[n], hi[n]) for n in m.names])
class P1(Base):
    """first program (HBM3): its samples, its tables, its loglike"""
    def __init__(m, s, ft, X=None):
        import hbm3; m.h = hbm3; m.setup(s); m.ft = ft; hbm3.setFW()
        if X is None: A, C = hbm3.samples(3, 1); X = dict(A=A, C=C)
        m.X = {k: X[k] for k in s}; m.opt = dict(adc=True, det=True)
    def one(m, k, d): return m.h.loglike(m.X[k], m.ft, d["D"], d["s"], d["f"], d["gg" + k], d["sig0"], d["rt0"], d["q0"], d["e" + k], d["ts"], d["tr"], np.array([d.get("tA", 5.), 0., d.get("dA", 0.), d.get("wA", .1)]), m.opt)
    def like(m, p): d = dict(zip(m.names, p)); return sum(m.one(k, d) for k in m.X)
    def each(m, p):
        """galaxy by galaxy, by catching the sums the program makes"""
        d = dict(zip(m.names, p)); o = {}
        for k in m.X:
            got = []; F0 = m.h.F
            def F(*a): F0(*a); got.append((a[-2].copy(), a[-1].copy()))
            m.h.F = F
            try: m.one(k, d)
            finally: m.h.F = F0
            S = m.X[k].S; Po = m.h.L.phi(S.own - d["tA"]) if k == "A" else m.h.L.phi((S.own + d["dA"]) / d["wA"])
            o[k] = np.log(np.maximum(got[0][0] * Po, 1e-300)) - np.log(np.maximum(got[0][1], 1e-12)); o[k + "num"], o[k + "Z"], o[k + "own"] = np.log(np.maximum(got[0][0], 1e-300)), np.log(got[0][1]), np.log(Po)
        return o
class P2(Base):
    """second program (HBM4): its data, its tables, its Model"""
    def __init__(m, s, ft, tab="main"):
        cwd = os.getcwd(); os.chdir(D2)
        import load as ld, lines as ln, model as md
        os.chdir(cwd); m.ld, m.ln, m.md = ld, ln, md; m.setup(s); data = ld.load(); G = md.Grid("fine" if tab == "fine" else "std"); T = {}
        for k in s: T[k] = (data[k], np.ascontiguousarray(np.load(f"{ld.WORK}/K_{tab}_{k}.npy")), np.ascontiguousarray(np.load(f"{ld.WORK}/X_{tab}_{k}.npy")))
        m.M = md.Model(G, T, ld.A0[ft]); m.perm = [m.names.index(n) for n in m.M.names]; m.data = data; m.G = G
    def like(m, p): return m.M.like(np.asarray(p)[m.perm])
    def each(m, p):
        q = np.asarray(p)[m.perm]; o = m.M.like(q, each=True); d = m.M.full(q); r = {}
        for k in m.M.sm: own = np.log(m.M.chance_tab(k, d, m.M.d[k]["g"]["W50"])); r[k] = o[k]; r[k + "Z"] = np.log(o[k + "Z"]); r[k + "own"] = own; r[k + "num"] = o[k] - own + r[k + "Z"]
        return r
