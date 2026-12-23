"""Review of KWH2: own jackknife, Hartlap factor and minimiser; only the halo models (wmodel, model) and the company table are shared. Information only."""
import os, sys, math; sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v, "2")
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(os.path.dirname(HERE)); EXT = os.path.dirname(UP) + "/_external_data"
sys.argv = ["x"]; sys.path.insert(0, UP + "/KWH1_whole_halo_of_the_soft_clock")
import numpy as np; import kwh1_light as K; import clf5_fit as F5
CO = np.array(F5.CP["CO"]); NG, YF, BE, ED = F5.NG, F5.YF, F5.BE, np.array(F5.ED); NR = 12
LM0, DN, NM = F5.LM0, F5.DN, F5.NM
class Sky:
    def __init__(s, name):
        d = f"{EXT}/{name}"; z = np.load(d + "/lenses.npz"); s.c = {k: z[k] for k in z.files}; s.q = np.load(d + "/sums.npz"); s.pt = s.q["pt"]; s.name = name; s.m = {}
        if name == "clf5": c = np.load(EXT + "/lvm1/light.npz"); s.gr, s.cal = c["GR"], {"0.2": c["cal"], "0.3": c["cal3"]}
    def arr(s, tag):
        if tag not in s.m: s.m[tag] = s.q[tag]
        return s.m[tag]
    def bin(s, b, comp=0, sel=None, src="0.2", scat=.15):
        k = s.c["b"] == b
        if sel is not None: k = k & sel
        O = s.arr("O" + src)[k]; R = s.arr("R" + src)[:, k].sum(0); pt = s.pt[k]; f = float(np.interp(np.median(s.c["z"][k]), s.gr, s.cal[src])) if s.name == "clf5" else 1.
        ids, inv = np.unique(pt, return_inverse=True); n = len(ids); P = np.zeros((n, 4, NR))
        for j, a in enumerate((O[:, comp], O[:, 2], R[:, comp], R[:, 2])): np.add.at(P[:, j], inv, a)
        T = P.sum(0); g = lambda t: f * (t[..., 0, :] / t[..., 1, :] - t[..., 2, :] / t[..., 3, :]); y = g(T); L = g(T[None] - P); d = L - L.mean(0); C = (n - 1) / n * d.T @ d
        i = np.clip(np.rint((s.c["lm"][k] - LM0) / DN).astype(int), 0, NM - 1); h = np.array([np.bincount(i, O[:, 2, r], NM) for r in range(NR)]); h = F5.spread(h / h.sum(1)[:, None], scat)
        return dict(y=y, C=C, n=n, N=int(k.sum()), h=h, loo=L, ids=ids)
def icov(C, n, r): return np.linalg.inv(C[np.ix_(r, r)]) * (n - len(r) - 2) / (n - 1)
def mods(B, keys): return {k: [K.model("ORD", None, None, x["h"]) if k == "ORD" else K.wmodel(*k, x["h"]) for x in B] for k in keys}
def fit(parts, key, co=CO[0], sA=.15, extra=None, full=False, tie=True):
    """parts: list over skies of (bins, models, rings, y or None). Shared N, X per mass bin and one A. extra: [bin, ring] added to the model"""
    q = []; sh = None
    for b in range(4):
        q0 = q1 = q2 = 0.
        for B, M, r, Y in parts:
            r = np.array(r); x = B[b]; W = icov(x["C"], x["n"], r); y = (x["y"] if Y is None else Y[b])[r]; m = M[key][b][:, :, r]; sh = m.shape[:2]; d = (y - m - (0 if extra is None else extra[b][r])).reshape(-1, len(r)); k = co[b][r]; q0 = q0 + np.einsum("ij,jk,ik->i", d, W, d); q1 = q1 + d @ W @ k; q2 = q2 + k @ W @ k
        q.append((q0, q1, q2, sh))
    f = lambda A: sum((a - 2 * A * b + A * A * c).min() for a, b, c, _ in q) + ((A - 1) / sA) ** 2
    AA = np.linspace(.2, 1.8, 161); v = [f(A) for A in AA]; j = int(np.argmin(v))
    if not full: return v[j]
    A = AA[j]; ij = [np.unravel_index(int((a - 2 * A * b + A * A * c).argmin()), s) for a, b, c, s in q]; return dict(chi2=v[j], A=A, ij=ij)
def S(parts, sets, **kw):
    o = fit(parts, "ORD", **kw); c = {k: fit(parts, k, **kw) for k in sets}; ref = min(o, min(c.values())); return o, {k: math.sqrt(max(v - ref, 0)) for k, v in c.items()}
