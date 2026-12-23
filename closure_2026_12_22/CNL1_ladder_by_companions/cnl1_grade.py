#!/usr/bin/env python3
"""CNL1 grading (FROZEN_CRITERIA.md): need by number of companions at equal star mass, against what each rung holds and against ordinary halos. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing.
mock <world: halos | canonical | alt> <n> [seed]: skies drawn from the worlds with the real numbers of pairs, words graded; real: the sky; needs FROZEN_CRITERIA.md committed"""
from cnl1_plant import *
from scipy.stats import chi2
CL = (2, 1); GC = json.load(open(os.path.join(HC, "cnl1_gas.json"))) if os.path.exists(os.path.join(HC, "cnl1_gas.json")) else None
GUESS = dict(f=[.5, 1.1, 1.2, 1.5, 2., 2.5], lo=[.1, .6, .6, .8, 1., 1.], hi=[.9, 1.5, 1.8, 2.3, 3., 4.])      # only for the mocks and the power
def held(i, C, foot, gas=None):
    """what a rung holds, in host star masses: best, its error in ln, and the most it could hold. C: companions' stars as counted, background taken off"""
    g = gas or GUESS; g = [np.asarray(g[k], float)[:len(C)] for k in ("f", "lo", "hi")]; W = {"canonical": {1: 2.17, 2: 2.12}, "alt": {1: 2.08, 2: 2.03}}[foot][i]; C = np.asarray(C, float); lo_ = np.maximum(g[1], 0); H = W + .05 + 1.3 * 1.5 * C + .2 + g[0]
    e = np.sqrt((.12 * W) ** 2 + (.4 * 1.3 * 1.5 * C) ** 2 + .1 ** 2 + ((g[2] - lo_) / 4) ** 2) / H; return H, e, np.maximum(1.25 * W + .05 + 1.6 * 1.6 * C + .6 + g[2], 4.7)
def grade(L, foot, i, PL, HL, gas=None):
    """L: ladder measured; PL: the same measurement with the law planted; HL: with ordinary halos. Rung words and ladder numbers for class i"""
    n = [x for x in CN if x in L and L[x]["pairs"] >= 60 and x in PL and x in HL]; q, e = np.array([L[x]["q"][foot] for x in n]), np.array([L[x]["eq"] for x in n]); e = np.hypot(e, .05); C = [L[x]["sN"] for x in n]; k = [CN.index(x) for x in n]; H, eH, G = held(i, C, foot, None if gas is None else {a: np.asarray(b)[k] for a, b in gas.items()} if gas else None) if gas else held(i, C, foot, {a: np.asarray(b)[k] for a, b in GUESS.items()})
    pr = np.array([PL[x]["q"][foot] - np.log(PL[x]["held"]) for x in n]); ep = np.array([np.hypot(PL[x]["eq"], .05) for x in n]); hq = np.array([HL[x]["q"][foot] for x in n]); eh = np.array([np.hypot(HL[x]["eq"], .10) for x in n]); R = []
    for a in range(len(n)):
        c = q[a] - max(pr[a], 0.); s = np.hypot(e[a], ep[a]); R.append("SHORT" if c - 2 * s > np.log(G[a]) else "HELD" if c - 2 * np.hypot(s, eH[a]) < np.log(H[a]) and c + 2 * s < np.log(2 * G[a]) else "OPEN")
    def chi(mu, var, lev): V = np.diag(var) + lev[1] ** 2; d = q - mu - lev[0]; return float(d @ np.linalg.solve(V, d))
    law, hal = chi(np.log(H) + pr, e ** 2 + ep ** 2 + eH ** 2, (0., .1)), chi(hq, e ** 2 + eh ** 2, (np.log(.8), .3)); return dict(n=n, q=q.tolist(), e=e.tolist(), H=H.tolist(), eH=eH.tolist(), G=G.tolist(), pr=pr.tolist(), hq=hq.tolist(), R=R, law=law, hal=hal, dof=len(n), y=(q - pr).tolist())
def word1(R, e, names):
    """from which number of companions on every rung is short; a single short rung at the top is not enough. An OPEN rung known no better than 0.3 in ln does not count"""
    k = [a for a in range(len(R)) if not (R[a] == "OPEN" and e[a] > .3)]; R, CN = [R[a] for a in k], [names[a] for a in k]; n = len(R); s = [x == "SHORT" for x in R]; m = n
    while m > 0 and s[m - 1]: m -= 1
    if m == 0: return "SHORT ON EVERY RUNG"
    if n - m >= 2: return f"THE LAW STOPS BY {CN[m]} COMPANIONS"
    return "THE LAW HOLDS TO THE GROUPS" if not any(s) and R.count("HELD") >= n - 1 else "CANNOT TELL"
def word2(g): d, p, h = g["law"] - g["hal"], chi2.sf(g["law"], g["dof"]), chi2.sf(g["hal"], g["dof"]); return "CANNOT TELL" if abs(d) < 9 else ("LAW'S LADDER" if p > .01 else "NEITHER") if d < 0 else ("ORDINARY HALOS' LADDER" if h > .01 else "NEITHER")
def curve(gs, lms):
    """ln need (method's own bias taken off) against ln held, both in solar masses, classes 1 and 2 together: slope b, and c, the part that goes with the share of matter outside the host"""
    A, y, w = [], [], []
    for g, lm in zip(gs, lms):
        for a in range(len(g["n"])): m = lm[a] * math.log(10); A.append([1., np.log(g["H"][a]) + m, np.log(g["H"][a] / g["H"][0])]); y.append(g["y"][a] + m); w.append(1 / (g["e"][a] ** 2 + g["eH"][a] ** 2 + .1 ** 2))
    A, y, w = np.array(A), np.array(y), np.array(w); x0 = A[:, 1].mean(); A[:, 1] -= x0; o = {}
    for nm, B in (("b", A[:, :2]), ("bc", A)): V = np.linalg.inv(B.T @ (B * w[:, None])); f = V @ (B.T @ (w * y)); o[nm] = (f.tolist(), np.sqrt(np.diag(V)).tolist(), float((w * (y - B @ f) ** 2).sum()), len(y) - B.shape[1])
    o["x0"] = float(x0); return o
def word3(c): b, s = c["b"][0][1], max(c["b"][1][1], .12); return "CLIMBS FASTER THAN THE LAW" if b - 1 > 3 * s else "KEEPS THE LAW'S SLOPE" if abs(b - 1) < 2 * s and 3 * s < .9 else "CANNOT TELL"
def world(i, arm, wd): return json.load(open(os.path.join(XC, f"world_{i}_{arm}_{wd}.json")))
def allwords(LS, arm, foot, gas=None):
    gs = {i: grade(LS[i], foot, i, world(i, arm, foot), world(i, arm, "halos"), gas and gas[str(i)]) for i in CL}; c = curve([gs[i] for i in CL], [[LS[i][n]["lm"] for n in gs[i]["n"]] for i in CL]); return dict(w1=word1(gs[2]["R"], gs[2]["e"], gs[2]["n"]), w2=word2(gs[2]), w3=word3(c), g=gs, c=c)
def real(arm, c=None, q_=50, zr=(.03, .17), drop=True, moved=""):
    """the sky in boxset's form"""
    c = cat() if c is None else c; H = np.load(os.path.join(XC, "hosts_all.npz")); n = len(H["z"]); lim = depth(c, q_); I, J, R, V = realpairs(c, H, lim); N, B = count(I, R, V, n); m = np.where(np.abs(V) < W0, 10. ** c["lm"][J], 0.); a, b = (R > R0) & (R < R1), (R > BG[0]) & (R < BG[1]); sN = (np.bincount(I[a], m[a], n) - np.bincount(I[b], m[b], n) * (R1 ** 2 - R0 ** 2) / (BG[1] ** 2 - BG[0] ** 2)) / 10 ** H["lm"]
    L = np.load(os.path.join(RP_, "_external_data", "lgx1", "hosts.npz")); s = np.isin(L["cl"], (0, 1, 2)); old = cKDTree(uv(L["ra"][s], L["dec"][s])).query(uv(H["ra"], H["de"]))[0] < np.radians(3 / 3600); use = (H["z"] > zr[0]) & (H["z"] < zr[1]) & (~old if drop else True)
    if arm == "cat": k = (R > 30) & (R < 450); i, r, v = I[k], R[k], V[k]
    else: F = np.load(os.path.join(XC, "fresh.npz")); i, r, v = F["i" + moved], F["R" + moved].astype(float), F["dv" + moved].astype(float)
    S = dict(i=i, R=r, dv=v, N=N, B=B, lm=H["lm"], z=H["z"], w=use.astype(float), sN=sN, M=np.ones(n), ss=np.where(H["red"], -12., -10.), reach=reach(H["z"], H["lm"], depth(c, 90)), ra=H["ra"], de=H["de"], old=old); S["Np"] = N[i] - (arm == "cat") * ((np.abs(v) < W0) & (r > R0) & (r < R1)); return S
def cls(S, i, extra=None): k = (S["lm"] >= EB[i]) & (S["lm"] < EB[i + 1]); k = k if extra is None else k & extra; return dict(S, w=S["w"] * k)
def numbers(S, W=1500.):
    """real pairs in each rung, class by class: counts only"""
    o = {}
    for i in CL:
        T = cls(S, i); u = T["w"] > 0; k = (np.abs(S["dv"]) < W) & (S["R"] > 30) & (S["R"] < 300); o[i] = [int((k & (u & (~S["reach"] if a == 0 else True))[S["i"]] & (S["Np"] >= a) & (S["Np"] <= b)).sum()) for a, b in CELL]
    return o
if __name__ == "__main__":
    if sys.argv[1] == "count":
        c = cat(); o = {}
        for arm in ("fresh", "cat"): S = real(arm, c); o[arm] = numbers(S); print(arm, "pairs per rung, class 2 / class 1:", o[arm][2], o[arm][1], flush=True)
        json.dump(o, open(os.path.join(HC, "cnl1_counts.json"), "w"))
    if sys.argv[1] == "mock":
        wd, ns = sys.argv[2], int(sys.argv[3]); NN = json.load(open(os.path.join(HC, "cnl1_counts.json"))); out = []
        for arm in ("fresh", "cat"):
            D = {i: boxset(i, arm=arm) if wd == "halos" else plantset(i, wd, GUESS["f"], arm=arm) for i in CL}; foot = "canonical" if wd == "halos" else wd
            for s in range(ns):
                LS = {}; g = np.random.default_rng(4000 + s)
                for i in CL:
                    S = D[i]; keep = np.zeros(len(S["i"]), bool); ok = (S["w"] > 0)[S["i"]]
                    for (a, b), m in zip(CELL, NN[arm][str(i)]):
                        h = np.flatnonzero((S["w"] > 0) & (~S["reach"] if a == 0 else True)); k = ok & (S["Np"] >= a) & (S["Np"] <= b) & (S["R"] < 300) & (S["R"] > 30) & (~S["reach"][S["i"]] if a == 0 else True); u = np.unique(S["i"][k]); p = np.bincount(S["i"][k], minlength=len(S["lm"])); u = g.permutation(u); j = np.searchsorted(np.cumsum(p[u]), m) + 1; hh = np.zeros(len(S["lm"]), bool); hh[u[:j]] = True; keep |= k & hh[S["i"]]
                    LS[i] = ladder(dict({x: y for x, y in S.items() if x not in ("held", "sat")}, i=S["i"][keep], R=S["R"][keep], dv=S["dv"][keep], Np=S["Np"][keep], w=(S["w"] > 0) * 1.), foot=(foot,), nb=12)
                r = allwords(LS, arm, foot); out.append((arm, r["w1"], r["w2"], r["w3"])); print(wd, arm, s, r["w1"], "|", r["w2"], f"law {r['g'][2]['law']:.0f} halos {r['g'][2]['hal']:.0f}", "|", r["w3"], f"b {r['c']['b'][0][1]:.2f} +- {r['c']['b'][1][1]:.2f}, c {r['c']['bc'][0][2]:.2f} +- {r['c']['bc'][1][2]:.2f}", flush=True)
