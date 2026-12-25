"""HBM3 (FROZEN_CRITERIA.md). usage: hbm3.py tables | plant K... | run FOOTING:SAMPLE:ROW...   Physics, samples and line fit are HBM1's / HBM2's, imported unedited."""
import os, sys, json, math, time, pickle, ctypes, warnings; warnings.filterwarnings("ignore")
import numpy as np
from numpy.ctypeslib import ndpointer as P_
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H + "/../HBM2_zhou_arecibo_lines_refit")
import hbm2; L = hbm2.L
W = os.path.join(L.REPO, "_external_data", "hbm3"); os.makedirs(W, exist_ok=True)
SG, TG = np.linspace(4, 12, 17), np.linspace(.02, 1.46, 25)
d_, f_, i_ = P_(np.float64, flags="C"), P_(np.float32, flags="C"), P_(np.int32, flags="C"); D_, I_ = ctypes.c_double, ctypes.c_int
F = ctypes.CDLL(H + "/core.dylib").hbm3; F.restype = None; F.argtypes = [I_, I_, I_, I_, f_, i_, i_, d_, d_, d_, D_, D_, D_, D_, d_, I_, D_, D_, d_, d_]
def load_templates(step=1):
    z = {k: np.load(f"{W}/{k}.npy", mmap_mode="r") for k in ("TA0", "TA1", "W50A", "W50B")}
    L.SG, L.TG = SG[::step], TG[::step]; L.TA0, L.TA1 = (np.ascontiguousarray(z[k][:, ::step, ::step]) for k in ("TA0", "TA1")); return z
def errn(r, x): return math.hypot(r["rms"], x * 1000 * r["S"] / r["W"])
class S3:
    """one sample: E[j, node, u] = exp(log L), nodes flattened"""
    def __init__(s, S, LL, sg, tg):
        s.S = S; s.n = S.n; s.sg, s.tg = sg, tg; E = np.exp(np.moveaxis(LL, 1, -1)); s.E = np.ascontiguousarray(E.reshape(S.n, -1, len(L.LU)).astype(np.float32)); m = s.E > 1.2e-26
        s.r0 = np.ascontiguousarray(np.where(m.any(2), m.argmax(2), 0).astype(np.int32)); s.r1 = np.ascontiguousarray(np.where(m.any(2), m.shape[2] - m[:, :, ::-1].argmax(2), 0).astype(np.int32))
        g, t = np.meshgrid(sg, tg, indexing="ij"); s.sf, s.tf = g.ravel(), t.ravel(); s.rise = 1 / (1 - np.exp(-S.xR[:, None] / s.tf[None])) ** 2
    def take(s, m):
        o = object.__new__(S3); o.__dict__.update(s.__dict__); q = s.S; q2 = object.__new__(L.Sample); q2.__dict__.update(q.__dict__); q2.n = int(m.sum()); q2.V = {k: v[m] for k, v in q.V.items()}
        for k in ("R", "Mb", "e", "xR", "snc", "own", "lS", "fast"):
            if hasattr(q, k): setattr(q2, k, getattr(q, k)[m])
        o.S = q2; o.n = q2.n; o.E, o.r0, o.r1, o.rise = (np.ascontiguousarray(getattr(s, k)[m]) for k in ("E", "r0", "r1", "rise")); return o
NK = 8; HH = L.DLU / NK; DG = np.arange(-(NK * 62), NK * 50 + 1) * HH                    # offsets log u - log V: sin i below 1, spread above
MG = np.linspace(-.5, 3.2, 150); FW = {}
def widths(kind, sg, tg, sig, rt):
    T = FW[kind]; a, fa = L._w(sig, SG); b, fb = L._w(rt, TG); return (1 - fa) * ((1 - fb) * T[:, a, b] + fb * T[:, a, b + 1]) + fa * ((1 - fb) * T[:, a + 1, b] + fb * T[:, a + 1, b + 1])
def loglike(X, key, D, s, f, g, sig, rt, q0, eq, ts, tr, lim, opt):
    S = X.S; w = np.exp(-.5 * ((X.sf - sig) / ts) ** 2 - .5 * ((X.tf - rt) / tr) ** 2); w /= w.sum()
    V2 = 10 ** (2 * S.V[key] + D)[:, None] * X.rise - (L.KP * X.sf ** 2 if opt["adc"] else 0); LV = np.ascontiguousarray(.5 * np.log10(np.maximum(V2, 1.)))
    sk = max(s / 2, .4 * L.DLU); G = np.exp(-.5 * ((DG[None] - L.LSI[:, None]) / sk) ** 2) * L.DLU / (sk * math.sqrt(2 * math.pi))
    q = np.sqrt(L.CI ** 2 * (1 - q0 ** 2) + q0 ** 2); wq = q ** g; wq /= wq.sum(); a = wq * np.exp(L.rice(S.e[:, None], 1 - q[None], eq)); a = f * a + (1 - f) * a.sum(1, keepdims=True) / L.NCI
    kap = np.ascontiguousarray(a @ G); num, den = np.empty(S.n), np.empty(S.n)
    if opt["det"]:
        W5 = widths(S.kind, X.sg, X.tg, sig, rt)
        if S.kind == "A": Pu = L.phi(S.snc[:, None] / np.sqrt(W5)[None] - lim[0]); Po = L.phi(S.own - lim[0])
        else: Pu = L.phi((S.lS[:, None] - .5 * np.log10(W5)[None] + 1.207 + lim[2]) / lim[3]); Po = L.phi((S.own + lim[2]) / lim[3])
        b = f * wq + (1 - f) / L.NCI; k0 = b @ G; K = np.interp((L.LU[None] - MG[:, None]).ravel(), DG, k0, left=0, right=0).reshape(len(MG), -1); nn = np.maximum(K.sum(1), 1e-9); Dt = np.ascontiguousarray((Pu @ K.T) / nn[None])
    else: Dt = np.ones((S.n, len(MG))); Po = 1.
    F(S.n, len(w), len(L.LU), len(DG), X.E, X.r0, X.r1, LV, w, kap, DG[0], HH, L.LU[0], L.DLU, Dt, len(MG), MG[0], MG[1] - MG[0], num, den)
    return float(np.sum(np.log(np.maximum(num * Po, 1e-300)) - np.log(np.maximum(den, 1e-12))))
NM = ["D", "s", "f", "sig", "rt", "q0", "gA", "eA", "gB", "eB", "tA", "dF", "dA", "wB", "ts", "tr"]
LO = np.array([-1.6, .02, 0, 4, .02, .15, -1, .02, -1, .02, 3., -.2, -.2, .03, .3, .06]); HI = np.array([.8, .8, 1, 12, 1.4, .5, 3, .2, 3, .2, 7., .8, .8, .3, 3., .6]); MID = np.array([-.4, .25, .5, 7.5, .5, .3, 1, .1, 1, .1, 5.5, 0, .2, .08, 1., .2])
def fit(A, C, key, fix=None, sigp=(7.5, 1.5), opt=None, seed=1, nw=48, nstep=2500, burn=900):
    opt = {"adc": True, "det": True, **(opt or {})}; fix = {**(fix or {}), "dF": 0.}; no = set(fix) | (set() if A is not None else {"gA", "eA", "tA"}) | (set() if C is not None else {"gB", "eB", "dA", "wB"}) | (set() if opt["det"] else {"tA", "dA", "wB"})
    fr = [k for k in range(len(NM)) if NM[k] not in no]; base = MID.copy()
    for k, v in fix.items(): base[NM.index(k)] = v
    def lp(p):
        if np.any(p < LO[fr]) or np.any(p > HI[fr]): return -np.inf
        t = base.copy(); t[fr] = p; l = -.5 * (t[1] / .2) ** 2 - .5 * ((t[3] - sigp[0]) / sigp[1]) ** 2 - .5 * t[14] ** 2 - .5 * (t[15] / .2) ** 2
        if A is not None: l += loglike(A, key, t[0], t[1], t[2], t[6], t[3], t[4], t[5], t[7], t[14], t[15], t[10:14], opt)
        if C is not None: l += loglike(C, key, t[0], t[1], t[2], t[8], t[3], t[4], t[5], t[9], t[14], t[15], t[10:14], opt)
        return l
    L.LO, L.HI, L.MID, L.NM = LO, HI, MID, NM; c, g = L.sample(lp, fr, nw=nw, nstep=nstep, burn=burn, seed=seed); return dict(post=L.summ(c, fr), diag=g, sd=float(c[:, 0].std()), corr={NM[k]: round(float(np.corrcoef(c[:, 0], c[:, i])[0, 1]), 2) for i, k in enumerate(fr)}), c, lp, fr
def tables():
    from concurrent.futures import ThreadPoolExecutor
    if not os.path.exists(W + "/W50B.npy"):
        L.SG, L.TG = SG, TG; T0, T1 = L.templates(L.INST); b0, _ = L.templates(0.)
        for k, v in dict(TA0=T0, TA1=T1, W50A=L.width_table(T0, .5), W50B=L.width_table(b0, .5)).items(): np.save(f"{W}/{k}.npy", v)
    load_templates(); rows = dict(A=L.sample_A(), C=hbm2.rows_C()); print("templates", flush=True)
    for x in (.03, 0., .06):
        for n, R in rows.items():
            with ThreadPoolExecutor(8) as ex: LL = list(ex.map(lambda r: L.line_like(r["v"], r["f"], errn(r, x), r["cz"]).astype(np.float32), R))
            np.save(f"{W}/LL_{n}_{int(100*x+.5)}.npy", np.maximum(np.array(LL), -60)); print(n, x, flush=True)
def samples(err=3, step=1):
    d = pickle.load(open(hbm2.W + "/samples.pkl", "rb")); return tuple(S3(d[k], np.load(f"{W}/LL_{n}_{err}.npy")[:, :, ::step, ::step], SG[::step], TG[::step]) for k, n in (("SA", "A"), ("C", "C")))
def setFW():
    for k in "AB": FW[k] = np.load(f"{W}/W50{k}.npy")
ROW = dict(base={}, f1=dict(fix=dict(f=1.)), q02=dict(fix=dict(q0=.2)), q05=dict(fix=dict(q0=.5)), nodet=dict(opt=dict(det=False)), sig10=dict(sigp=(10, 1.5)), noadc=dict(opt=dict(adc=False)), err0=dict(err=0), err6=dict(err=6), half=dict(step=2), nobright=dict(cut=True), seed2=dict(seed=2))
def run(labs):
    setFW()
    for lab in labs:
        key, s, row = lab.split(":"); o = ROW[row]; t = time.time(); A, C = samples(o.get("err", 3), o.get("step", 1))
        if key.endswith("x10"):
            for X in (A, C): X.S.setV(key, L.lawg(X.S.Mb, X.S.R, 10 * L.A0[key[:-3]]))
        if o.get("cut"): b = np.array([r["snc"] / r["W"] ** .5 < 40 for r in hbm2.rows_C()]); C = C.take(b)
        big = row in ("base", "nobright", "seed2"); r, *_ = fit(A if "A" in s else None, C if "C" in s else None, key, o.get("fix"), o.get("sigp", (7.5, 1.5)), o.get("opt"), o.get("seed", 1), nstep=2800 if big else 1600, burn=1000 if big else 600)
        r["lab"] = lab; json.dump(r, open(f"{W}/run_{key}_{s}_{row}.json", "w")); print(lab, r["post"]["D"], r["diag"], f"{time.time()-t:.0f} s", flush=True)
def bilv(T, s, t): a, fa = L._w(s, L.SG); b, fb = L._w(t, L.TG); return (1 - fa) * ((1 - fb) * T[a, b] + fb * T[a, b + 1]) + fa * ((1 - fb) * T[a + 1, b] + fb * T[a + 1, b + 1])
def plant(k):
    """control 1: one made-up sky"""
    from scipy.special import ndtr
    g = dict(__name__="c", __file__=hbm2.P + "/hbm1_controls.py"); sys.argv = ["x", "none"]; exec(open(hbm2.P + "/hbm1_controls.py").read().split('if sys.argv[1] == "plant":')[0], g); stretch = g["stretch"]
    t0 = time.time(); rg = np.random.default_rng(31000 + k); Dt = 0. if k % 2 == 0 else -.5; setFW(); load_templates(1); T0f, T1f = L.TA0, L.TA1; U = rg.uniform; tn = lambda m, s, a, b: next(x for x in iter(lambda: rg.normal(m, s), None) if a <= x <= b)
    p = dict(D=Dt, s=min(abs(rg.normal(0, .2)) + .02, .8), f=rg.random(), sig=tn(7.5, 1.5, 4.5, 11.5), rt=U(.1, 1.2), ts=U(.3, 2.), tr=U(.06, .4), q0=U(.15, .5), gA=U(-1, 3), eA=U(.02, .2), gB=U(-1, 3), eB=U(.02, .2)); q = lambda c: np.sqrt(c * c * (1 - p["q0"] ** 2) + p["q0"] ** 2); out = {}
    for n, kind, rows in (("A", "A", L.sample_A()), ("C", "B", hbm2.rows_C())):
        S = L.Sample(rows, None, kind); lv = .5 * (L.lawg(S.Mb, S.R, L.A0["canonical"]) + np.log10(S.R * L.KPC)) - 3; wq = q(L.CI) ** p["g" + kind]; wq /= wq.sum(); R = []; todo = []
        for j, r in enumerate(rows):
            own = r["snc"] / math.sqrt(r["W"]); st = None
            for _ in range(20):
                st = stretch(r, rg)
                if st is None or (st[1].sum() >= 100 and np.diff(r["v"][st[1]]).max() < 8): break
                st = None
            if st is None: continue
            for _ in range(5000):
                sg, rt = tn(p["sig"], p["ts"], 4, 12), tn(p["rt"], p["tr"], .02, 1.46); co = rg.choice(L.CI, p=wq) + U(-.5, .5) / L.NCI; ch = co if rg.random() < p["f"] else rg.random()
                V2 = 10 ** (2 * lv[j] + Dt + p["s"] * rg.standard_normal()) / (1 - math.exp(-S.xR[j] / rt)) ** 2 - L.KP * sg ** 2; x = math.log10(float(np.clip(math.sqrt(max(V2, 1)) * math.sqrt(1 - ch * ch), L.UG[0], L.UG[-1]))); W5 = float(np.interp(x, L.LU, widths(kind, 0, 0, sg, rt)))
                ok = r["snc"] / math.sqrt(W5) + rg.standard_normal() > (6.5 if own >= 6.5 else 4.5) if kind == "A" else rg.random() < ndtr((math.log10(r["S"]) - .5 * math.log10(W5) + 1.207 + .08) / .052)
                if ok: break
            else: continue
            e0 = 1 - q(co); e = math.hypot(e0 + p["e" + kind] * rg.standard_normal(), p["e" + kind] * rg.standard_normal()); m = dict(r); m["q"] = max(1 - e, .05); m["W"] = W5 * math.exp(rg.normal(0, .1)); m["Wmax"] = m["W"]
            c0, kk = st; v = r["v"][kk]; i = min(int((x - L.LU[0]) / L.DLU), len(L.LU) - 2); fi = (x - L.LU[i]) / L.DLU; a = float(np.clip(rg.normal(0, .25), -.6, .6)); T = sum(wi * (bilv(T0f[ii], sg, rt) + a * bilv(T1f[ii], sg, rt)) for ii, wi in ((i, 1 - fi), (i + 1, fi)))
            y = r["f"][kk] + r["S"] * 1e3 * np.interp(v - c0 - rg.normal(0, 8), L.VG, T / T.sum()); R.append(m); todo.append((v, y, errn(m, .03), c0))
        out[n] = (kind, R, todo)
    L.TA0 = L.TA1 = None; del T0f, T1f; load_templates(2); X = {}
    for n, (kind, R, todo) in out.items():
        LL = np.maximum(np.array([L.line_like(*z) for z in todo]), -60); S = L.Sample(R, None, kind); S.setV("canonical", L.lawg(S.Mb, S.R, L.A0["canonical"])); X[n] = S3(S, LL, SG[::2], TG[::2])
    t1 = time.time(); r, *_ = fit(X["A"], X["C"], "canonical", seed=k, nstep=2000, burn=800); r.update(k=k, truth=p, n=[X["A"].n, X["C"].n]); json.dump(r, open(f"{W}/plant_{k:02d}.json", "w")); print(k, Dt, r["n"], r["post"]["D"], r["diag"], f"make {t1-t0:.0f} fit {time.time()-t1:.0f} s", flush=True)
if __name__ == "__main__":
    m = sys.argv[1]
    if m == "tables": tables()
    elif m == "plant": [plant(int(k)) for k in sys.argv[2:]]
    elif m == "run": run(sys.argv[2:])
