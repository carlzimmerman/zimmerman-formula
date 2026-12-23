"""LGL1 the measure: excess surface density round the loneliest reds in 5 steps of star mass x rings (60 to 100, 100 to 160, 160 to 250, 250 to 400 kpc; a fifth, 400 to 630, is only shown), against the law on what each galaxy holds times exp(a + b (log star mass - 11)) and against simulated halos carried by the same lenses. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
from lgl1_core import *; from gap1_lib import table, LMG; from scipy.stats import chi2 as C2
GA, GB = np.arange(-3., 2.0001, .05), np.arange(-5., 6.501, .1); XM = 11.; NT, NR_ = 11, 5; RGS = [0, 3, 6, 9, 10]; ring = lambda a: np.add.reduceat(a[..., :NT], RGS, axis=-1); CAL = np.load(os.path.join(RP, "_external_data", "lvm1", "light.npz"))
DRY = os.environ.get("LGL1_DRY", ""); _T = {}; NN_ = 4; RN = np.concatenate([ED[k] + (np.arange(NN_) + .5) / NN_ * (ED[k + 1] - ED[k]) for k in range(NT)]); WN = RN.reshape(NT, NN_) / RN.reshape(NT, NN_).sum(1)[:, None]      # four places in each thin ring, weighted by the area there: the mean over a wide ring is not the value at its mean radius (check K3)
over = lambda T: (T.reshape(T.shape[:-1] + (NT, NN_)) * WN).sum(-1)
def tab(foot, rcut=1000.): return _T.setdefault((foot, rcut), over(table(RN, A0[foot], rcut)))
class Set:
    """lenses with their sums. keep: index into the stored main lenses"""
    def __init__(s, keep=None, src="0.2", cal=True, mode="main", nset=None):
        F = np.load(os.path.join(XG, f"sums_{mode}.npz")); L = lenses(); i = F["idx"]; k = np.ones(len(i), bool) if keep is None else keep(  {n: L[n][i] for n in ("z", "lm", "red", "lone", "lone7", "top", "S", "fresh", "miss1", "visr", "flag", "at", "ra", "dec", "com", "raw", "mag", "h")} ); s.k = np.flatnonzero(k); s.L = {n: L[n][i][k] for n in ("z", "lm", "red", "lone", "S", "fresh", "miss1", "visr", "flag", "at", "ra", "dec", "com", "raw", "h")}; s.O = F["O" + src][k].copy(); R = F["R" + src]; R = R if nset is None else R[nset]; s.NR = 5 * len(R); s.R = R[:, k].sum(0); s.pt = F["patch"][k]; f = np.interp(s.L["z"], CAL["GR"], CAL["cal" if src == "0.2" else "cal3"]) if cal else np.ones(len(s.k)); s.O[:, :2] *= f[:, None, None]; s.R[:, :2] *= f[:, None, None]; s.n = len(s.k); s.lm = s.L["lm"]; s.b = np.clip(np.searchsorted(EB, s.lm, side="right") - 1, 0, NB_ - 1); s.B = np.eye(NB_)[s.b]; s.W = ring(s.O[:, 2]); s.WR = ring(s.R[:, 2]); s.y = {c: ring(s.O[:, c]) for c in (0, 1)}; s.yR = {c: ring(s.R[:, c]) for c in (0, 1)}
        if DRY:      # twins: the real cross shear with a planted signal in place of the tangential shear
            if DRY == "law": T = tab("canonical"); g = np.clip((s.lm + (held(s.lm, "canonical")[0] + np.log(.76)) / LN10 - LMG[0]) / (LMG[1] - LMG[0]), 0, len(LMG) - 1.001); i = g.astype(int); g = (g - i)[:, None]; F = (1 - g) * T[i] + g * T[i + 1]
            else: F = halotab(s.lm)
            s.y[0] = s.y[1] + ring(s.O[:, 2, :NT] * F); s.yR[0] = s.yR[1]
    def signal(s, m=None, comp=0, boost=False, own=None):
        """[bins, rings]; m: multiplicities of the lenses. No boost correction unless asked (WGH1's A1)"""
        B = s.B if m is None else s.B * m[:, None]; y = s.y[comp] if own is None else own; W, WR = B.T @ s.W, B.T @ s.WR; d = B.T @ y / (WR / s.NR if boost else W); return d if own is not None else d - B.T @ s.yR[comp] / WR
    def noise(s):
        """shape noise per number, from the cross shear lens by lens"""
        x = s.y[1] - s.W * 0; return np.sqrt(s.B.T @ x ** 2) / (s.B.T @ s.W)
    def mean(s, F, m=None):
        """a model given per lens at the thin rings -> what the measure would show"""
        B = s.B if m is None else s.B * m[:, None]; return B.T @ ring(s.O[:, 2, :NT] * F) / (B.T @ s.W)
    def law(s, foot, lnH, rcut=1000.):
        """the grid of the law's predictions [a, b, bins, rings]"""
        T = tab(foot, rcut); u = s.lm - XM; o = np.zeros((len(GA), len(GB), NB_, NR_)); W9 = s.O[:, 2, :NT]; D = s.B.T @ s.W; dg = LMG[1] - LMG[0]
        # masses enter only through lm: cells of 0.02 dex
        g = np.clip(((s.lm - EB[0]) / .02).astype(int), 0, 74); key = g; C_ = np.zeros((75, NT)); np.add.at(C_, key, W9); m0 = np.bincount(g, (s.lm * LN10 + lnH), 75) / np.maximum(np.bincount(g, minlength=75), 1); u0 = np.bincount(g, u, 75) / np.maximum(np.bincount(g, minlength=75), 1); kb = np.clip(np.searchsorted(EB, EB[0] + .02 * (np.arange(75) + .5), side="right") - 1, 0, NB_ - 1)
        for i, a in enumerate(GA):
            q = np.clip(((m0[None] + a + GB[:, None] * u0[None]) / LN10 - LMG[0]) / dg, 0, len(LMG) - 1.001); j = q.astype(int); q = (q - j)[..., None]; v = (1 - q) * T[j] + q * T[j + 1]; v = np.add.reduceat(v * C_[None], RGS, axis=2)
            for b in range(NB_): o[i, :, b] = v[:, kb == b].sum(1) / D[b]
        return o
def fit(y, e, G, r=slice(None)):
    """a, b at the least chi-square (paraboloid through the grid's neighbours), and the chi-square there. y: [..., bins, rings]"""
    x = (((y[None, None] - G) / e) ** 2)[..., r].sum((2, 3)); i, j = np.unravel_index(x.argmin(), x.shape); i, j = np.clip(i, 1, len(GA) - 2), np.clip(j, 1, len(GB) - 2); p = x[i - 1:i + 2, j - 1:j + 2]; gx, gy = (p[2, 1] - p[0, 1]) / 2, (p[1, 2] - p[1, 0]) / 2; hx, hy, hz = p[2, 1] - 2 * p[1, 1] + p[0, 1], p[1, 2] - 2 * p[1, 1] + p[1, 0], (p[2, 2] - p[2, 0] - p[0, 2] + p[0, 0]) / 4; H = np.array([[hx, hz], [hz, hy]]); d = -np.linalg.solve(H, [gx, gy]) if np.linalg.det(H) > 0 and hx > 0 else np.zeros(2); d = np.clip(d, -1, 1); return GA[i] + d[0] * (GA[1] - GA[0]), GB[j] + d[1] * (GB[1] - GB[0]), float(x.min())
_S = {}
def simhalo(no="0", area="2650", cut="-11", stars=1.7, top=False, part=("own", "host", "nbr"), tag=""):
    """mean light bending of simulated loneliest hosts as a table in log star mass (0.05 dex, running mean) and radius; stars: weight of the stars in DESI star masses, inside the halo's total mass unless top"""
    key = (no, area, cut, stars, top, part, tag)
    if key not in _S:
        D = [dict(np.load(os.path.join(XG, f"sim_{x}_{no}_{area}_{cut}{tag}.npz"))) for x in range(3)]; lm, w, mv = (np.concatenate([d[k] for d in D]) for k in ("lm", "lone", "mv")); RC = D[0]["RC"]; ms = stars * 10 ** lm; F = sum(np.concatenate([d[k].astype(float) for d in D]) * ((1 - ms / 10 ** mv)[:, None] if k == "own" and not top else 1) for k in part) + ms[:, None] / (np.pi * RC ** 2) / 1e6; g = np.arange(10.3, 11.801, .05); T = []
        for x in g:
            q = w * np.exp(-.5 * ((lm - x) / .04) ** 2); q = q / q.sum(); xm = q @ lm; sl = (q * (lm - xm)) @ F / ((q * (lm - xm)) @ (lm - xm)); T.append(q @ F + sl * (x - xm))
        _S[key] = (g, np.log(RC), np.array(T))
    return _S[key]
def halotab(lm, **k):
    """simulated halos at the thin rings, for galaxies of these star masses"""
    g, lr, T = simhalo(**k); t = over(np.array([np.interp(np.log(RN), lr, x) for x in T])); return np.array([np.interp(lm, g, t[:, r]) for r in range(NT)]).T
def halos(s, **k):
    """the simulated halos carried by the real lenses: [bins, rings]"""
    return s.mean(halotab(s.lm, **k))
