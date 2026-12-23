"""Light bending round the made lenses. Own terms from tables, surroundings from env_*; a lens at the wrong (photometric) distance is read at the wrong radius and with the wrong strength, as in the sky."""
from b3lib import *
NR = 28; EE = np.geomspace(.018, 5.2, NR + 1); RG = np.sqrt(EE[1:] * EE[:-1]); LR0 = np.log(RG[0]); DLR = np.log(RG[1] / RG[0]); MUT = os.environ.get("ENV3B_MUTATE") == "1"
LMH = np.arange(9.6, 15.61, .1); FQ = np.arange(-2.4, .01, .1)
def tab_host(cf=1.): return np.array([esd3(halo_m3(10 ** x, cf), RG) / 10 ** x for x in LMH])
def tab_sub(cf=1.):
    """halo of the largest mass mp the satellite ever had, cut where the mass inside equals its present mass m; per unit m"""
    o = np.zeros((len(LMH), len(FQ), NR))
    for i, x in enumerate(LMH):
        m = halo_m3(10 ** x, cf, soft=False)
        for j, f in enumerate(FQ): o[i, j] = esd3(np.minimum(m, 10 ** (x + f)), RG) / 10 ** (x + f)
    return o
def lin(x, a, d, n): u = np.clip((x - a) / d, 0, n - 1.0001); i = u.astype(int); return i, u - i
def shift(prof, lnR):
    """prof (N, NR) on RG -> values at lnR (N, 15), cubic (Catmull-Rom) in ln R on R x prof, which is flatter"""
    p = prof * RG; p = np.concatenate([2 * p[:, :1] - p[:, 1:2], p, 2 * p[:, -1:] - p[:, -2:-1]], 1); i, f = lin(lnR, LR0, DLR, NR); r = np.arange(len(p))[:, None]; a, b, c, d = (p[r, i + k] for k in range(4))
    return (b + .5 * f * (c - a + f * (2 * a - 5 * b + 4 * c - d + f * (3 * (b - c) + d - a)))) / np.exp(lnR)
class Made:
    COMP = ["star", "own c", "own s", "other", "host", "light", "own c .8", "own s .8", "env .8", "own c 1.2", "own s 1.2", "env 1.2", "own s uncut"]
    def __init__(s, axes=(0, 1, 2)):
        B = np.load(os.path.join(W, "box.npz")); s.kap = float(B["kap"]); C = np.load(os.path.join(W, "counts.npz")); s.C = C; L = np.concatenate([np.load(os.path.join(W, f"cone_{a}.npy")) for a in axes]); s.j = L[:, 0].astype(int); s.zs, s.zp, s.lm = L[:, 1], L[:, 2], L[:, 3]; s.iso = L[:, 4] > 0; s.cone = L[:, 5].astype(int); s.ax = s.cone // 8
        s.sat = B["sat"][s.j]; s.m = np.maximum(B["m"][s.j], 10 ** B["lm"][s.j]); s.mp = np.maximum(B["mp"][s.j], s.m); s.ms = 10 ** B["lm"][s.j]; s.d3 = B["d3"][s.j]; s.mh = B["mh"][s.j]; s.b = mbin(s.lm)
        if MUT: s.sat = np.zeros_like(s.sat)
        i, k = np.digitize(s.lm, C["M2"]) - 1, np.digitize(s.zp, C["Z2"]) - 1; n2 = (len(C["M2"]) - 1, len(C["Z2"]) - 1); f = i * n2[1] + k; ha = np.bincount(f, minlength=n2[0] * n2[1]).reshape(n2); hl = np.bincount(f[s.iso], minlength=n2[0] * n2[1]).reshape(n2)
        s.wA = (C["HA"] / np.maximum(ha, 1))[i, k]; s.wL = (C["HL"] / np.maximum(hl, 1))[i, k] * s.iso; s.wl = np.interp(s.zp, C["GP"], C["WL"]); s.fr = DA(s.zs) / DA(s.zp); ip, fp = lin(s.zp, C["GP"][0], C["GP"][1] - C["GP"][0], len(C["GP"])); iz, fz = lin(s.zs, C["GZ"][0], C["GZ"][1] - C["GZ"][0], len(C["GZ"])); K = C["KR"]
        s.kr = (K[ip, iz] * (1 - fz) + K[ip, iz + 1] * fz) * (1 - fp) + (K[ip + 1, iz] * (1 - fz) + K[ip + 1, iz + 1] * fz) * fp
    def terms(s, q, E):
        """q lens numbers (one axis), E that axis' surroundings; (len(q), comp, 15), already as the sky would read them"""
        lnR = np.log(RR)[None] + np.log(s.fr[q])[:, None]; o = np.zeros((len(q), len(s.COMP), 15)); st = s.sat[q]; mh = s.m[q] - s.ms[q]; i, f = lin(np.log10(s.m[q]), LMH[0], .1, len(LMH)); ip, g = lin(np.log10(s.mp[q]), LMH[0], .1, len(LMH)); jq, h = lin(np.log10(s.m[q] / s.mp[q]), FQ[0], .1, len(FQ))
        o[:, 0] = s.ms[q][:, None] / (np.pi * np.exp(2 * lnR)) / 1e12
        for n, cf in ((1, 1.), (6, .8), (9, 1.2)):
            H, S = s.tabs(cf); c = shift((H[i] * (1 - f)[:, None] + H[i + 1] * f[:, None]) * mh[:, None], lnR); o[:, n] = c * ~st[:, None]
            v = (S[ip, jq] * (1 - h)[:, None] + S[ip, jq + 1] * h[:, None]) * (1 - g)[:, None] + (S[ip + 1, jq] * (1 - h)[:, None] + S[ip + 1, jq + 1] * h[:, None]) * g[:, None]; o[:, n + 1] = shift(v * mh[:, None], lnR) * st[:, None]
            if n == 1: o[:, 12] = c * st[:, None]
        e = np.asarray(E[s.j[q]], float)
        if MUT: e[:, 3] -= e[:, 1]; e[:, 4] -= e[:, 1]; e[:, 1] = 0
        for n, k in ((3, 0), (4, 1), (5, 2), (8, 3), (11, 4)): o[:, n] = shift(e[:, k], lnR)
        o[:, 5] *= s.kap; return o * s.kr[q][:, None, None]
    _t = {}
    def tabs(s, cf):
        if cf not in s._t: s._t[cf] = (tab_host(cf), tab_sub(cf))
        return s._t[cf]
    @staticmethod
    def env(a):
        n = len(np.load(os.path.join(W, "box.npz"))["lm"]); E = np.zeros((n, 5, NR), "f4")
        for k in (0, 1): z = np.load(os.path.join(W, f"env_{a}_{k}.npz")); E[z["q"]] = z["out"]
        return E - np.load(os.path.join(W, "zero.npy"))[None].astype("f4")
    def sums(s):
        """per cone, set (ALL, list), bin: weighted sums of the terms, and the weights; plus satellites' share"""
        nc = s.cone.max() + 1; T = np.zeros((nc, 2, 4, len(s.COMP), 15)); w = np.zeros((nc, 2, 4)); sa = np.zeros((nc, 2, 4, 2)); s.per = np.zeros((len(s.j), len(s.COMP), 15), "f4")
        for a in np.unique(s.ax):
            E = s.env(a); ia = np.where(s.ax == a)[0]
            for i in range(0, len(ia), 50000): q = ia[i:i + 50000]; s.per[q] = s.terms(q, E)
        for k, wt in enumerate((s.wA, s.wL)):
            for c in range(nc):
                for b in range(4): q = (s.cone == c) & (s.b == b) & (wt > 0); v = wt[q] * s.wl[q]; T[c, k, b] = np.tensordot(v, s.per[q].astype(float), 1); w[c, k, b] = v.sum(); sa[c, k, b] = (v * s.sat[q]).sum(), (wt[q] * s.sat[q]).sum() / max(wt[q].sum(), 1e-9) * v.sum()
        return T, w, sa
