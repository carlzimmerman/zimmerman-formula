"""LHL1B: widths of the lone pairs in the mended skies, on a grid of t and for each q. OPR12's functions, own store. python3 -B lhl1b_pairs.py prep | sky | move | time. Speeds of the pairs are not printed. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, time, inspect; sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); REPO = os.path.dirname(UP); OWN = os.path.join(REPO, "_external_data", "lhl1b"); os.makedirs(OWN + "/mv", exist_ok=True)
A_ = sys.argv[1:]; sys.argv = ["x"]; sys.path.insert(0, os.path.join(UP, "OPR12_what_the_clock_verdicts_assume")); import opr12_pairs as O; sys.argv = ["x"] + A_
from opr12_pairs import ML, WS, KP, X, T8, FT, CL, SIMR, ALPHA, RAT; import numpy as np; from concurrent.futures import ProcessPoolExecutor
SRC = O.ST; TG = (0., .4, .8, 1.2, 1.6, 2.); QN = ("one", "main", "half", "none")
def qd(d, name):
    m = np.array([.32, .55, .75, .92, 1.])[np.searchsorted([60, 100, 150, 250.], d, "right")]
    return dict(one=np.ones_like(m), main=m, half=.5 * m, none=0. * m)[name]
SET = [(q, t) for q in QN[:3] for t in TG] + [("none", 0.), ("twin", 1.)]
def prep():
    """velocities: V(t) = V0 + t (V1 - V0), V1 = OPR12's own. Twin: the same factors on as many other satellites, taken at random among non-orphans of halos with a host in the table"""
    z = np.load(SRC + "/prep.npz"); b = ML.simbase(); n = len(z["o"]); d = np.memmap(os.path.join(REPO, "_external_data", "universemachine_dr1_bolshoip", "sfr_catalog_0.842842.bin"), ML.W2.DT, "r"); g = []
    for i in range(0, len(d), 2000000): x = d[i:i + 2000000]; g.append(np.array(x[(x["obs_sm"] > 10 ** 9.5) & ((x["flags"] & 16) == 0)][["id", "upid", "pos", "flags", "m", "v", "r"]]))
    from scipy.spatial import cKDTree
    g = np.concatenate(g); q, j = cKDTree(g["pos"][:, :3]).query(b["P"], k=1); assert q.max() < 1e-6; g = g[j]; orp = (g["flags"] & 8) > 0; assert (orp == z["orp"]).all()
    so = np.argsort(g["id"]); k = np.clip(np.searchsorted(g["id"][so], g["upid"]), 0, len(so) - 1); host = np.where(g["id"][so[k]] == g["upid"], so[k], -1)
    ok = (host >= 0); D = b["P"].astype(float) - b["P"][host]; D -= ML.BOX * np.round(D / ML.BOX); D *= 1.; r = np.sqrt((D ** 2).sum(1)) * ML.K2; x = r / b["Rv"][host]; lM = np.log10(b["M"][host]); f = RAT[np.clip(np.searchsorted((12, 12.7, 13.2, 14.), lM) - 1, 0, 2), np.clip(np.searchsorted([0, .15, .3, .5, .75, 1.], x) - 1, 0, 4)]
    dV = (b["V"].astype(float) - b["V"][host] + ML.HZ * ML.K2 * D) * (f - 1)[:, None]; V1 = b["V"] + dV * (ok & orp)[:, None]; print("own V at t = 1 against OPR12's, largest difference km/s:", np.abs(V1 - z["V"]).max())
    c = np.flatnonzero(ok & ~orp); rg = np.random.default_rng(77); p = rg.choice(c, (ok & orp).sum(), False); VT = b["V"].astype(float).copy(); VT[p] += dV[p]; T0 = np.load(SRC + "/truepairs.npz"); a, e = T0["a"], T0["b"]
    np.savez(OWN + "/prep.npz", V1=V1, VT=VT, orp=orp, host=host, m=g["m"], v=g["v"], rh=g["r"], a=a, b=e, o=z["o"], dv1=(V1 - b["V"])[e] - (V1 - b["V"])[a], dvT=(VT - b["V"])[e] - (VT - b["V"])[a])
_s = {}
def sim_(V, **kw):
    if "f" not in _s: ns = dict(vars(ML)); exec(inspect.getsource(ML.sim).replace("def sim", "def sm").replace("workers=4", "workers=1"), ns); _s["ns"] = ns; _s["f"] = ns["sm"]; _s["b"] = ML.simbase()
    _s["ns"]["simbase"] = lambda: dict(_s["b"], V=V); return _s["f"](**kw)
def wts(S, D, w):
    """MGP1's weights for pairs that already carry a weight"""
    f = lambda T: np.clip(((np.log10(10 ** T["l1"] + 10 ** T["l2"]) - 10.8) / .2).astype(int), 0, 5) + 6 * np.digitize(T["R"], ML.RG[1:-1]); a, b = np.bincount(f(D), minlength=24), np.bincount(f(S), w, 24); return w * np.divide(a, b, out=np.zeros(24), where=b > 0)[f(S)]
def sky(j):
    nm, k = j; p = f"{OWN}/sky_{list(WS.DR).index(nm)}_{k}.json"
    if os.path.exists(p): return
    z = np.load(OWN + "/prep.npz"); D = dict(np.load(f"{SRC}/desi_{list(WS.DR).index(nm)}.npz").items()); D["W"] = float(D["W"]); V0 = ML.simbase()["V"].astype(float); out = {}
    for t in TG + ("twin",):
        S = sim_(z["VT"] if t == "twin" else V0 + t * (z["V1"] - V0) if t else ML.simbase()["V"], seed=max(k, 1), **SIMR[nm]); o = z["orp"][S["a"]] | z["orp"][S["b"]]
        for q in (("one",) if t == "twin" else QN if t == 0 else QN[:3]): w = np.where(o, qd(S["d"], q), 1.); w = wts(S, D, w); out["twin|1" if t == "twin" else f"{q}|{t:g}"] = ML.widths(S, w)[0][0].tolist()
    json.dump(out, open(p + ".t", "w")); os.replace(p + ".t", p)
def move(j):
    f, nm, (kd, m), al = j; p = f"{OWN}/mv/{f}_{nm.replace(' ', '-')}_{kd}_{m:g}_{al:g}.json"
    if os.path.exists(p): return
    z = np.load(OWN + "/prep.npz"); T0 = ML.truepairs(); n = len(T0["l1"]); io = np.flatnonzero(z["o"]); it = np.flatnonzero(np.abs(z["dvT"]).sum(1) > 0); ix = np.concatenate([np.arange(n)] + [io] * (len(TG) - 1) + [it]); lab = np.concatenate([np.zeros(n, int)] + [np.full(len(io), i) for i in range(1, len(TG))] + [np.full(len(it), 99)])
    T = {k: T0[k][ix] for k in T0}; T["v"] = T["v"] + np.where(lab == 99, 0., np.array(TG)[np.where(lab == 99, 0, lab)])[:, None] * z["dv1"][ix]; T["v"][lab == 99] = T0["v"][it] + z["dvT"][it]; d0 = np.sqrt((T0["r"] ** 2).sum(1))
    T = dict(T, M1=T["M1"] * al, M2=T["M2"] * al, Rv1=T["Rv1"] * al ** (1 / 3), Rv2=T["Rv2"] * al ** (1 / 3)); o = dict(WS.FR[nm]); b = o.pop("back", False); T = ML.run(T, T8, dt=.004, back=True) if b else T
    q = ML.run(T, T8, mu=None, foot=f, dt=.004) if kd == "none" else ML.run(T, T8, mu=m, foot=f, dt=.004, **o) if kd == "one" else KP.runW(T, T8, m, f, .5, **o) if kd == "kwh" else X.runX(T, T8, f, "own", m, **o)
    R3, V3 = q["r"], q["v"]; oo = z["o"]; hit = np.zeros(n, bool); hit[it] = True; sel = {}
    for i, t in enumerate(TG): s = np.arange(n); s[io] = io if i == 0 else n + (i - 1) * len(io) + np.arange(len(io)); sel[t] = s
    s = np.arange(n); s[it] = n + (len(TG) - 1) * len(io) + np.arange(len(it)); sel["twin"] = s; out = {f"{a}|{b:g}": [] for a, b in SET}
    for k in WS.SD:
        rng = np.random.default_rng(5 if k == 0 else 4 + k); U = []
        for _ in range(6): u = rng.normal(size=(n, 3)); u /= np.sqrt((u * u).sum(1))[:, None]; U.append((u, rng.normal(0, 15, n)))
        for tk, s in sel.items():
            r, v = R3[s], V3[s]; d2 = (r ** 2).sum(1); L = []
            for u, e in U: zz = (r * u).sum(1); vz = (v * u).sum(1) + e; R = np.sqrt(np.maximum(d2 - zz * zz, 0)); c = np.flatnonzero((R >= ML.RG[0]) & (R < ML.RG[-1]) & (np.abs(vz) < 1000)); L.append((R[c], vz[c], T0["l1"][c], T0["l2"][c], c))
            P = dict(zip(("R", "dv", "l1", "l2", "c"), map(np.concatenate, zip(*L))), W=1000.); c = P["c"]
            for a in (("one",) if tk == "twin" else QN if tk == 0 else QN[:3]): w = np.where(oo[c], qd(d0[c], a), 1.); out["twin|1" if tk == "twin" else f"{a}|{tk:g}"].append(ML.widths(P, w)[0][0].tolist())
    json.dump(out, open(p + ".t", "w")); os.replace(p + ".t", p)
if __name__ == "__main__":
    NP = int(os.environ.get("NPROC", 2)); m = A_[0]; t0 = time.time()
    if m == "prep": prep()
    if m == "time": sky(("main", 0)); print("one sky job", time.time() - t0); t0 = time.time(); move(("canonical", "main", ("kwh", 5.), 1.)); print("one move job", time.time() - t0)
    if m == "sky":
        with ProcessPoolExecutor(NP) as ex: list(ex.map(sky, [(n, k) for n in WS.DR for k in WS.SD]))
        print("sky done", time.time() - t0)
    if m == "skyback":
        with ProcessPoolExecutor(NP) as ex: list(ex.map(sky, [(n, k) for n in WS.DR for k in WS.SD][::-1]))
        print("skyback done", time.time() - t0)
    if m == "move":
        with ProcessPoolExecutor(NP) as ex: J = [j for c in (("none", 0), ("kwh", 5.), ("one", 2.), ("kwh", 3.5), ("own", .13), ("own", .10), ("one", 0.), ("one", 3.5), ("kwh", 6.3), ("own", .08), ("kwh", 8.), ("kwh", 10.)) for j in O.JM if j[2] == c]; assert len(J) == len(O.JM); list(ex.map(move, J))      # the voting clocks first
        print("move done", time.time() - t0)
