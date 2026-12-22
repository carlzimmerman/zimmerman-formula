"""LDR2 core (FROZEN_CRITERIA.md 4a626f33aa): need over held, q, by central speed and star mass. The speed fit and the law's step are LDR1's. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import os, sys; sys.dont_write_bytecode = True; H2 = os.path.dirname(os.path.abspath(__file__)); R2 = os.path.dirname(os.path.dirname(H2)); sys.path.insert(0, os.path.join(R2, "closure_2026_12_22", "LDR1_weighed_ladder")); from ldr1_flip import *; H2 = os.path.dirname(os.path.abspath(__file__)); X2 = os.path.join(R2, "_external_data", "ldr2"); T2 = os.path.join(H2, "tmp"); os.makedirs(T2, exist_ok=True); CL = ("slow", "middle", "fast"); MB = np.array([10.6, 10.9, 11.1, 11.3, 11.8]); NW = 200
def sky(nm):
    if nm == "desi": c, p, h = data(); S = pick(c, p, h); S["es"] = np.full(len(S["ok"]), .01); S["ok"] = S["ok"] & S["red"] & (S["lm"] >= 10.6)
    else: S = dict(np.load(os.path.join(X2, nm + ".npz"))); S["R"] = S["R"].astype(float); S["dv"] = S["dv"].astype(float)
    k = S["ok"][S["i"]]; [S.__setitem__(n, S[n][k]) for n in ("i", "R", "dv", "dl")]; S["has"] = np.zeros(len(S["ok"]), bool); S["has"][S["i"]] = True; S["sg"] = 10 ** np.nan_to_num(S["S"], nan=0.); return S
_W = {}
def lnH(S, foot, gas_=(.9, .9, .9), wc=None, lines=(190., 225.)):
    """ln of the held baryons per host, and the redraws of W (rows)"""
    f = _W.setdefault(foot, wfun(foot, NW)); s, m = np.log10(np.clip(S["sg"], 80, 400)), S["lm"]; g = np.where(S["sg"] < lines[0], gas_[0], np.where(S["sg"] < lines[1], gas_[1], gas_[2])); W = [np.full(len(m), np.log(wc)) if wc else f(s, m, b) for b in range(NW + 1)]; return np.array([np.log(np.exp(w) + .05 + g) for w in W]).astype(np.float32)
def q_of(S, sel, LH, foot, infl=1., hw=None, nb=NW, dv=None, seed=11, **a):
    """ln q: first number and its redraws"""
    g = FT.index(foot); T = dict(S, lm=S["lm"] + LH[0] / LN10); r = need(T, sel & S["ok"], nb=nb, full=False, hw=hw, dv=dv, seed=seed, **a); q = np.log(r["N"][:, g]); h = r["H"]; ww = np.ones(len(h)) if hw is None else hw[h]; sh = (LH[:nb + 1, h] - LH[0, h]) @ ww / ww.sum(); q = q[0] + (q - q[0]) * infl - np.r_[0, sh[1:]]; return q, r
def classes(S, lines=(190., 225.)): return dict(slow=S["sg"] < lines[0], middle=(S["sg"] >= lines[0]) & (S["sg"] < lines[1]), fast=S["sg"] >= lines[1])
def match(S, a, b, lo=10.9):
    """host weights that give the two classes one mixture of star mass (0.1 dex): the smaller share of the two in each cell"""
    c = np.floor((S["lm"] - lo) / .1 + 1e-9).astype(int); u = S["has"] & S["ok"] & (c >= 0) & (c < 9); na, nb = (np.bincount(c[u & x], minlength=9).astype(float) for x in (a, b)); t = np.minimum(na / na.sum(), nb / nb.sum()); w = np.zeros(len(S["ok"])); w[u & a] = (t / np.maximum(na, 1))[c[u & a]]; w[u & b] = (t / np.maximum(nb, 1))[c[u & b]]; return w * u.sum()
def abc(S, foot, infl=(1., 1., 1.), lines=(190., 225.), gas_=(.9, .9, .9), wc=None, keep=None, nb=NW, **a):
    k = S["has"] & (S["lm"] >= 10.9) & (S["lm"] < 11.8); k = k if keep is None else k & keep; LH = lnH(S, foot, gas_, wc, lines); C = classes(S, lines); out = {}
    for n, f in zip(CL, infl): q, r = q_of(S, k & C[n], LH, foot, f, nb=nb, **a); out[n] = dict(q=q, hosts=r["hosts"], pairs=r["pairs"], kms=float(r["kms"][0]))
    w = match(dict(S, has=k), C["slow"], C["fast"]); x = [q_of(S, k & C[n] & (w > 0), LH, foot, f, hw=w, nb=nb, seed=sd, **a)[0] for n, f, sd in (("slow", infl[0], 11), ("fast", infl[2], 12))]; out["C"] = x[1] - x[0]; return out
def word(o):
    e = lambda q: (float(np.exp(q[0])), float(np.exp(q[0] - 2 * q[1:].std())), float(np.exp(q[0] + 2 * q[1:].std()))); s, f = e(o["slow"]["q"]), e(o["fast"]["q"]); A = "KEEP THE LAW" if s[2] < 1.5 else "LEAVE IT" if s[1] > 1.5 else "OPEN"; B = "LEAVE THE LAW" if f[1] > 1.5 else "KEEP IT" if f[2] < 1.5 else "OPEN"; c = float(o["C"][0] / o["C"][1:].std()); return ("THE CENTRE SORTS THEM" if A == "KEEP THE LAW" and B == "LEAVE THE LAW" and c > 3 else "NOT CONFIRMED" if A == "LEAVE IT" or B == "KEEP IT" or c < 2 else "NOT SETTLED"), A, B, c
def shape(S7, y, e):
    """chi-square of a level with a power law above s0, and of one power law"""
    x = np.log(S7 / 200.); w = 1 / e ** 2; A = np.c_[np.ones(7), x]; f = np.linalg.solve(A.T @ (A * w[:, None]), A.T @ (w * y)); p = float((w * (y - A @ f) ** 2).sum()); best = (9e9,)
    for s0 in np.arange(150, 251, 2.):
        A = np.c_[np.ones(7), np.maximum(x - np.log(s0 / 200.), 0)]; g = np.linalg.solve(A.T @ (A * w[:, None]) + 1e-9 * np.eye(2), A.T @ (w * y)); c = float((w * (y - A @ g) ** 2).sum()); best = min(best, (c, s0, float(np.exp(g[0])), float(g[1])))
    from scipy.stats import chi2; pk, pp = chi2.sf(best[0], 4), chi2.sf(p, 5); return ("KINK" if p - best[0] >= 10 and pk > .01 else "SMOOTH" if p - best[0] < 4 and pp > .01 else "CANNOT TELL"), best, p, float(f[1]), float(pk), float(pp)
