"""LDR3 halo-line check: companions that simply trace NFW halos. Widths by the lane's own Jeans step (its companion profile, its radius grid) with the NFW pull in place of the law's. No real companion speed is read. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
from hl_lib import *
from scipy.interpolate import RegularGridInterpolator
MG, CG = np.linspace(10.8, 15.4, 24), np.exp(np.linspace(np.log(2.), np.log(40.), 14))
def conc(mv, vmax, z=ZS):
    """virial concentration from vmax and mass (peak of an NFW curve at 2.163 scale radii)"""
    M = 10 ** mv * MS; rv = (3 * M / (4 * np.pi * over("vir", z) * rhoc(z))) ** (1 / 3); vv = np.sqrt(GN * M / rv) / 1e3; g = np.exp(np.linspace(np.log(2.2), np.log(60), 400)); return np.interp(vmax / vv, np.sqrt(mu(2.163) / 2.163 * g / mu(g)), g)
def sigma(npf, beta=0., star=None):
    """function (log M, c, log star mass, R) -> speed width, km/s"""
    T = np.array([[slos(acc_nfw(m, c), npf, beta) for c in CG] for m in MG]); f = RegularGridInterpolator((MG, np.log(CG), np.log(SX)), np.log(T), bounds_error=False, fill_value=None)
    if star: U = np.array([slos(GN * 10 ** m * MS / (LR3 * KPC) ** 2, npf, beta) for m in LBM]); s = RegularGridInterpolator((LBM, np.log(SX)), np.log(U), bounds_error=False, fill_value=None)
    def g(mv, c, lm, R):
        q = np.clip(np.log(R), np.log(SX[0]), np.log(SX[-1])); v = np.exp(f(np.c_[np.clip(mv, MG[0], MG[-1]), np.log(np.clip(c, CG[0], CG[-1])), q])) ** 2
        if star: v = v + star * np.exp(s(np.c_[np.clip(lm, LBM[0], LBM[-1]), q])) ** 2
        return np.sqrt(v)
    return g
def slos_n(acc, n, beta):
    """the lane's Jeans step with any companion profile n on the radius grid"""
    from rbs1_shape import DL, LR, T_; y = n * LR3 ** (2 * beta) * acc * LR3 * KPC; I = np.r_[np.cumsum((.5 * (y[1:] + y[:-1]) * DL)[::-1])[::-1], 0]; sr = np.divide(I, n * LR3 ** (2 * beta), out=np.zeros_like(I), where=n > 1e-30); r0 = np.cosh(T_)[None] * SX[:, None]; rr = np.minimum(r0, LR3[-1]); nn = np.interp(np.log(rr), LR, n) * rr * (r0 <= LR3[-1]); return np.sqrt((nn * np.interp(np.log(rr), LR, sr) * (1 - beta * (SX[:, None] / rr) ** 2)).sum(1) / np.maximum(nn.sum(1), 1e-300)) / 1e3
def sigma_own(ratio=1.6, edge=2., beta=0.):
    """widths when the companions of each halo follow their own NFW profile, scale radius 'ratio' times the halo's, fading beyond 'edge' virial radii"""
    T = np.zeros((len(MG), len(CG), len(SX)))
    for i, m in enumerate(MG):
        rv = (3 * 10 ** m * MS / (4 * np.pi * over("vir", ZS) * rhoc(ZS))) ** (1 / 3) / KPC
        for j, c in enumerate(CG): x = LR3 / (rv / c * ratio); n = 1 / x / (1 + x) ** 2 * (np.exp(-(LR3 / rv / edge) ** 4) if edge else 1.); T[i, j] = slos_n(acc_nfw(m, c), np.maximum(n, 1e-60), beta)
    f = RegularGridInterpolator((MG, np.log(CG), np.log(SX)), np.maximum(T, 5.), bounds_error=False, fill_value=None); return lambda mv, c, lm, R: f(np.c_[np.clip(mv, MG[0], MG[-1]), np.log(np.clip(c, CG[0], CG[-1])), np.clip(np.log(R), np.log(SX[0]), np.log(SX[-1]))])
def floorshare(nm, S):
    """share of chance pairs per ring and star mass, from real pairs moved by 6000 km/s (counts only)"""
    R_, Mv = real(nm), real(nm + "_moved"); bn = lambda S: np.clip(np.searchsorted(MC, S["lm"][S["i"]], side="right"), 0, 2) * 10 + np.clip(np.searchsorted(ED, S["R"], side="right") - 1, 0, 9); return np.clip(np.bincount(bn(Mv), minlength=30) / np.maximum(np.bincount(bn(R_), minlength=30), 1), 0, .9)[bn(S)]
def profile_left(nm, S):
    """the companion profile once the real floor's share is planted: used for the widths too, as in LDR3's own mocks"""
    r = np.clip(np.searchsorted(ED, S["R"], side="right") - 1, 0, 9); return nprof(np.bincount(r, weights(S) * (1 - floorshare(nm, S)), 10), ED)
def planted(S, nm, sig, mv=None, c=None, seed=1, foot="canonical"):
    """the line when every pair's speed is drawn from its host's NFW width over the real floor"""
    rng = np.random.default_rng(seed); i = S["i"]; mv = S["mv"] if mv is None else mv; c = (conc(S["mv"], S["v"]) if c is None else c); s = np.hypot(sig(mv[i], c[i], S["lm"][i], S["R"]), ZERR[nm]); fl = floorshare(nm, S); X = dict(S); X["dv"] = np.where(rng.random(len(i)) < fl, rng.uniform(-WW, WW, len(i)), rng.standard_normal(len(i)) * s); return fitline(X, nm, foot)[0]
