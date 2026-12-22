"""NWT33: fast copy of the rows for keep = share(lump) puffed by one of six p. SPARC, lenses, groups, X-COP and the Milky Way are the library's own numbers on stored arrays; G13a is a parabola per cluster
through three harness runs (share 0, 1/2, 1). Used by nwt33_map.py and nwt33_search.py; every quoted best setting is rerun with rows(). Information only; footings never pooled."""
import os, json, math, numpy as np
import nwt33_lib as L
from nwt33_g13a import PUFF
CJ = os.path.join(L.HERE, "cache"); HH = ("h0672", "h0686"); J = lambda n: json.load(open(os.path.join(CJ, f"g13a_{n}.json"))); FEET = L.FEET
class Shear:
    def __init__(s, basis="basis", law0="law_law"):
        s.B = {}; b0, n0 = J(law0), J("newton0_newton"); V = lambda O, k: np.array(O["V"][k]["vB"])[:, 2]
        for f in FEET:
            for h in HH:
                k = f"{f}|{h}"; T = np.array(b0["V"][k]["T3M"]); vC = np.array(b0["V"][k]["vC"])[:, 2]; v0, w0 = V(b0, k), V(n0, k); a = {}
                for p in L.np.array(PUFF): v1, vh = V(J(f"{basis}_s1.0_p{p}_law"), k), V(J(f"{basis}_s0.5_p{p}_law"), k); c2 = 2 * (v1 - 2 * vh + v0); a[float(p)] = (v1 - v0 - c2, c2)
                q = np.array(J(f"{basis}_s1.0_p1.0_law")["lM"][k]); lM = np.zeros(len(T)); lM[q[:, 0].astype(int)] = q[:, 1]; s.B[f, h] = dict(T=T, vC=vC, v={True: v0, False: w0}, a=a, lM=lM, key=[b0["keys"][f][h][f"G-OUT-M{t}"] for t in (1, 2, 3)])
    def Z(s, f, sh, p, law=True, t=2, mult=1.0):
        o = []
        for h in HH: b = s.B[f, h]; i = b["T"] == t; x = sh(10 ** b["lM"][i]) if callable(sh) else sh; a1, a2 = b["a"][p]; pr = (b["v"][law][i] + a1[i] * x + a2[i] * x * x).sum() / b["vC"][i].sum(); k = b["key"][t]; o.append((k["meas"] * mult - pr) / (k["s"] * mult))
        return o
f32 = lambda a: np.asarray(a, np.float32); D32 = dict(GO=f32(L.S_["GO"])[:, None], W=f32(L.S_["W"]), ok=L.S_["W"] > 0, A0=f32(np.maximum(L.S_["A0"], 1e-30)))
_ix = np.random.default_rng(5).integers(0, 20, (4000, 20)); _ct = np.array([(_ix == j).sum(1) for j in range(20)], np.int8)
def med20(v):
    """NWT27's med for 20 values, by counting ranks in the same 4000 resamples"""
    o = np.argsort(v); w = v[o]; c = np.cumsum(_ct[o], 0, dtype=np.int8); return float(np.median(v)), float(np.std(.5 * (w[(c >= 10).argmax(0)] + w[(c >= 11).argmax(0)])))
_v = np.random.default_rng(1).normal(size=20); assert len(L.GRP) == 20 and np.allclose(med20(_v), L.T27.med(_v), rtol=1e-12, atol=0)
class Fast:
    """rows for one footing, law on or off, hydrostatic bias b; mult = MUTATE's factor on observed cluster and group masses"""
    def __init__(s, f, law, SH, b=0.0, mult=1.0, cnt=None):
        s.f, s.law, s.SH, s.b, s.mult = f, law, SH, b, mult; s.g32 = f32(L.LAWG[f, law]); s.m0 = L.RESP[f + "0"][law]; s.gc, s.lv = {}, {}; s.XM = np.array([L.lump_hot(L.XS[p["name"]]["g5"], cnt) for p in L.XC]); s.GMs = np.array([L.lump_hot(q["g5"], cnt) for q in L.GRP]); s.xl, s.gl = {}, {}
        s.xb = np.array([float(L.base(p["M_b"], p["r_kpc"], f, law)) for p in L.XC]); s.xo = np.array([p["M_obs"] for p in L.XC]) * mult / (1 - b)
        for p in PUFF:
            K = L.puffed(lambda M, k: 1.0, p); s.gc[p] = f32(L.ev(K, L.S_["L"], L.S_["R"][:, None], "disc") * L.GC1); a = L.ev(K, L.LL[:, None], np.maximum(L.RG, 1e-9)[None] * 1e3, "lens") * L.COLDF * L.LUMPL
            s.lv[p] = np.einsum("aik,ak->ai", L.RESP[f], np.diff(a, prepend=0.0, axis=1)); s.xl[p] = np.array([float(L.ev(K, M, q["r_kpc"], "cluster") * L.lump(M, q["r_kpc"], L.XS[q["name"]]["z"])) for M, q in zip(s.XM, L.XC)])
            s.gl[p] = {a_: np.array([float(L.ev(K, M, q[r_], "group") * L.lump(M, q[r_], q["z"])) for M, q in zip(s.GMs, L.GRP)]) for a_, r_ in ((True, "R25"), (False, "R5"))}
        s.gb, s.go = {}, {}
        for a_ in (True, False):
            for ss in (.5, .75, 1.0, 1.5): s.gb[a_, ss] = np.array([L.grp_model(q, a_, ss, lambda M, r, k: 0.0, f, law, cnt)[0] for q in L.GRP])
            s.go[a_] = np.array([q["M25"] if a_ else q["M5"] for q in L.GRP]) * mult / (1 - b)
        s.LMW = L.lump_gal(L.mw()["Mb"]); s.mwf = os.path.join(CJ, f"mw_{f}_{'law' if law else 'nolaw'}.json"); s.mwt = {(a, b_): ok for a, b_, ok in json.load(open(s.mwf))} if os.path.exists(s.mwf) else {}
        x = .5 * np.ones(L.S_["L"].shape); assert abs(s.disc(x, 2.0) - L.rms_disc(x * L.ev(L.puffed(lambda M, k: 1.0, 2.0), L.S_["L"], L.S_["R"][:, None], "disc") * L.GC1, f, law)) < 2e-6
    def save(s): json.dump([[a, b, ok] for (a, b), ok in s.mwt.items()], open(s.mwf + f".{os.getpid()}", "w")); os.replace(s.mwf + f".{os.getpid()}", s.mwf)
    def disc(s, x, p):
        """L.rms_disc in single precision (checked against it when the object is made)"""
        r = D32["GO"] - np.log10(np.maximum(s.g32 + x.astype(np.float32) * s.gc[p], np.float32(1e-30))); r[~D32["ok"]] = 0; w = D32["W"] * r; w *= r; a2 = np.add.reduceat(w, L.S_["i0"], 0); k = np.argmin(a2 / D32["A0"], 1); i = np.arange(len(k)); return float(math.sqrt(a2[i, k].astype(float).sum() / L.S_["A0"][i, k].sum()))
    def groups(s, x, p, r25):
        def st(E): m, e = med20(E); return m, math.hypot(e, .05)
        E = lambda ss=.75, low=0.0: np.log10(s.go[r25] * (1 - low) / (s.gb[r25, ss] + x * s.gl[p][r25])); m, e = st(E()); fo = lambda q: abs(q[0]) <= .10 or abs(q[0]) <= 2 * q[1]; return m, e, fo((m, e)) and fo(st(E(1.0)))
    def mw_ok(s, x, p):
        """the G12 word on a grid of shares (one lump, three baryon variants of nearly equal lumps), filled as needed"""
        k = (round(float(x) * 100), p)
        if k not in s.mwt: s.mwt[k] = L.milkyway(L.puffed(lambda M, kd, v=k[0] / 100: v, p), s.f, s.law)["ok"]
        return s.mwt[k]
    def __call__(s, sh, p, mw=True, r5=False):
        """sh(M200, type) -> share; returns values, pass flags, excess"""
        g = s.disc(sh(L.S_["L"], "disc"), p); k = L.krr(s.m0 + sh(L.LL, "lens") @ s.lv[p]); x = float(np.log10(s.xo / (s.xb + sh(s.XM, "cluster") * s.xl[p])).mean())
        gm, ge, go = s.groups(sh(s.GMs, "group"), p, True); z = s.SH.Z(s.f, lambda M: sh(M, "cluster_shear"), p, s.law, 2, s.mult); zm = max(map(abs, z)); w = s.mw_ok(float(np.mean(sh(s.LMW, "milkyway"))), p) if mw else True
        ex = [max(0, g / .066 - 1), max(0, k / 73.68 - 1), max(0, abs(x) / .05 - 1), 0.0 if go else max(1e-3, (abs(gm) - max(.10, 2 * ge)) / .10), max(0, zm / 2 - 1), 0.0 if w else 1.0]
        o = dict(v=[g, k, x, gm, z[0], z[1]], fail=[e > 0 for e in ex], ex=ex, n=sum(e > 0 for e in ex), sum=sum(ex))
        if r5: o["r5"] = s.groups(sh(s.GMs, "group"), p, False)
        return o
ROWS = ("G10a", "G11a", "X-COP", "groups", "G13a", "MW")
