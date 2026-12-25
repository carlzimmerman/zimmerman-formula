"""Second program of WBM14: what middle and close pairs teach. My own way: every property is cut at 7 knots (equal numbers of pairs) and gets a broken line; all broken lines are found together by squares on ln(speed / the pair's middle speed in Newton skies),
clipped at +-CLIP and stretched back by the share of pairs inside; a mild pull to zero keeps thin corners quiet. One level for each pool and list. The same matrix serves the real pairs and all skies. No speed is read here; callers hand them in."""
from lib import *
CLIP, KN, SD = .5, 7, .1
GROUPS = ("brightness and colour", "distance", "error and image", "place in the sky", "angle apart", "mass ratio", "motion", "clash of distances"); _F = {}


def feats(l):
    if l in _F: return _F[l]
    p = get(l); st = p["st"]; b = p["b"]; at = np.arange(len(b)); pick = lambda q: (q[b, at], q[1 - b, at]); two = lambda k: pick(np.stack([st[k + "1"], st[k + "2"]])); Z = np.load(os.path.join(EXT, "wbm11", "stars.npz")); S = lambda k: (Z["%s|%s1" % (l, k)] + Z["%s|%s2" % (l, k)]) / 2
    ra, de = np.radians(st["ra1"]), np.radians(st["dec1"]); n = np.stack([np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)]); gp = np.array([-.8676661, -.1980764, .4559838]); gc = np.array([-.0548756, -.8734371, -.4838350]); gy = np.cross(gp, gc); e = np.radians(23.4393); sb = gp @ n; lo = np.arctan2(gy @ n, gc @ n); el = n[2] * np.cos(e) - n[1] * np.sin(e)
    M, x, R, im = pick(p["MG"]), pick(SG[l + "|x"]), pick(p["R"]), two("ipd_frac_multi_peak"); pm = np.hypot(S("pmra"), S("pmdec")); er = np.stack([np.hypot(st["pmra_error" + k], st["pmdec_error" + k]) for k in "12"]); G = p["G"]
    ex = np.log(er) - np.interp(G, *ERR()); ex = pick(ex); dp = st["parallax1"] - st["parallax2"]; sp = np.hypot(st["parallax_error1"], st["parallax_error2"]); m = 10 ** (-.0725 * p["MG"]); q = m.min(0) / m.max(0)
    F = {GROUPS[0]: [M[0], M[1], x[0], x[1], abs(x[0] - x[1])], GROUPS[1]: [np.log(p["d"])], GROUPS[2]: [np.log(p["err"]), ex[0], ex[1], R[0], R[1], im[0], im[1], p["short"] / p["long"]], GROUPS[3]: [el, sb, np.sin(lo), np.cos(lo), n[2]], GROUPS[4]: [np.log(p["ang"])], GROUPS[5]: [q, M[1] - M[0]], GROUPS[6]: [np.log(pm), np.log(pm * p["d"])], GROUPS[7]: [dp / sp * np.where(b == 0, 1, -1), abs(dp) / sp]}
    _F[l] = {g: np.stack([np.where(np.isfinite(v), v, np.nan) for v in F[g]], 1) for g in GROUPS}; return _F[l]


_E = {}
def ERR():
    """middle error of motion at each apparent brightness, wide lists"""
    if not _E:
        G, E = [], []
        for l in WIDE: st = get(l)["st"]; G += [get(l)["G"].ravel()]; E += [np.r_[tuple(np.hypot(st["pmra_error" + k], st["pmdec_error" + k]) for k in "12")]]
        G, E = np.concatenate(G), np.concatenate(E); c = np.arange(4, 20, .25); y = [np.log(np.median(E[abs(G - m) < .25])) if (abs(G - m) < .25).sum() > 20 else np.nan for m in c]; k = np.isfinite(y); _E["x"] = (c[k], np.array(y)[k])
    return _E["x"]


NF = None
def basis(x, kn):
    """broken line: value of each hat; first knot left out"""
    x = np.where(np.isfinite(x), x, kn[len(kn) // 2]); x = np.clip(x, kn[0], kn[-1]); return np.stack([np.interp(x, kn, np.eye(len(kn))[j]) for j in range(len(kn))], 1)


class Teach:
    def __init__(s, f, row="main", pools=("mid", "close")):
        s.f = f; s.parts = [(q, l) for q in pools for l in WIDE]; s.K = {}; X = {}
        for l in WIDE: y = get(l)["gN"] / A0[f]; c = get(CL[l]); s.K["mid", l] = np.flatnonzero(keep(l, row) & (y >= 1) & (y <= 4)); s.K["close", l] = np.flatnonzero(keep(CL[l], row) & (c["sep"] >= .3) & (c["sep"] <= 2))
        FF = {(q, l): np.concatenate([feats(l if q == "mid" else CL[l])[g] for g in GROUPS], 1)[s.K[q, l]] for q, l in s.parts}; H = np.concatenate(list(FF.values())); s.which = np.concatenate([[i] * feats("U")[g].shape[1] for i, g in enumerate(GROUPS)]); s.kn = []
        for j in range(H.shape[1]): k = np.unique(np.nanquantile(H[:, j], np.linspace(.01, .99, KN))); s.kn.append(k)
        s.col = np.concatenate([[s.which[j]] * len(k) for j, k in enumerate(s.kn)]); lev = np.concatenate([np.full(len(FF[a]), i) for i, a in enumerate(FF)]); s.lev = lev; s.D = s.design(H); s.nl = len(FF); s.mu = np.stack([s.D[lev == i].mean(0) for i in range(s.nl)]); s.D = s.D - s.mu[lev]
        s.W = {}; p = np.concatenate([get(l)["ok"][:0] for l in WIDE]); s.wide = {l: s.design(np.concatenate([feats(l)[g] for g in GROUPS], 1)) for l in WIDE}

    def design(s, H): return np.concatenate([basis(H[:, j], k) for j, k in enumerate(s.kn)], 1).astype(np.float32)

    def ys(s, V):
        """V[pool, list] = ln speeds, one row for each data set -> clipped leftovers, one row for each data set"""
        o = []
        for q, l in s.parts:
            i = s.K[q, l]; S = sky(l if q == "mid" else CL[l])[:, i]; m = np.median(S, 0); r = S - m; r = r - np.median(r, 1)[:, None]; inside = (abs(r) < CLIP).mean(); r = np.atleast_2d(V[q, l])[:, i] - m; r = r - np.median(r, 1)[:, None]; r = np.clip(r, -CLIP, CLIP) / inside; o.append(r - r.mean(1)[:, None])
        return np.concatenate(o, 1)

    def fit(s, V, groups=None, boot=None):
        """coefficients, one row for each data set (0 for groups not asked)"""
        c = np.flatnonzero(np.isin(s.col, range(8) if groups is None else groups)); D = s.D[:, c].astype(float); y = s.ys(V); w = np.ones(len(D)) if boot is None else boot
        if boot is not None: s_ = np.stack([(D * w[:, None])[s.lev == i].sum(0) / w[s.lev == i].sum() for i in range(s.nl)]); D = D - s_[s.lev]
        A = (D.T * w) @ D + np.eye(len(c)) * (.45 / SD) ** 2; B = np.zeros((len(y), len(s.col))); B[:, c] = np.linalg.solve(A, (D.T * w) @ y.T).T; return B

    def pred(s, l, B, groups=None):
        """taught ln speed of every pair of a wide list; 0 on average over the strong pairs"""
        c = np.flatnonzero(np.isin(s.col, range(8) if groups is None else groups)); P = B[:, c] @ s.wide[l][:, c].T.astype(float); return P - P[:, get(l)["gN"] / A0[s.f] > 4].mean(1)[:, None]


def data(g="N", rows=None):
    """skies as data sets; the close pairs move by Newton in all of them"""
    r = slice(None) if rows is None else rows; return {**{("mid", l): sky(l, g)[r] for l in WIDE}, **{("close", l): sky(CL[l])[r] for l in WIDE}}
