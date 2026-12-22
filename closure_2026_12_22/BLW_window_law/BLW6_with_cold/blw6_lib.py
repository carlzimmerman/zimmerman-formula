"""BLW6 library: the joined window energies A, B, C of CANDIDATES.md, with the switch T(D), for round systems.
Units: kpc, Msun, pulls in m/s^2. In a ball of radius R a mass M has strength u = G M / (a0 R^2); a pull is (a0/pi) Int dR/R Int dOmega n X(u_b, u_c), X = what is added to Newton's n = u_b + u_c.
MUTATE: the deep constant 3/4 of H becomes 1/2. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
np.seterr(all="ignore")
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..")); NWT = os.path.join(REPO, "closure_2026_12_21", "NWT_new_ways_to_a_theory")
MUT = "MUTATE" in sys.argv[1:]; A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; FEET = tuple(A0); G, MSUN, KPC = 6.6743e-11, 1.98847e30, 3.0856775814913673e19; GK = G * MSUN / KPC ** 2; X5 = 5.41
RHOB0 = 0.0493 * 3 * (67.4e3 / (1e3 * KPC)) ** 2 / (8 * math.pi * G) / MSUN * KPC ** 3            # cosmic mean of ordinary matter today, Msun/kpc^3 (the coordinator's numbers)
FORMS = ("A", "B", "C"); DS = (0, 6, 20, 60, 200)                                                    # D = 0: no switch
law = lambda b, a0: 0.5 * b + np.sqrt(0.25 * b * b + a0 * b)
nu = lambda y: 0.5 + np.sqrt(0.25 + 1 / y)
def H1(u):
    """H - 1"""
    u = np.asarray(u, float); q = np.sqrt(u + 16); s = np.sqrt(u); h = np.where(u > 3e3, (1 - 2.5 * 16 / np.maximum(u, 1)) * 128 / np.maximum(u, 1e-30) ** 3, -.5 + q / (2 * s) - 4 / (s * q) - 16 / (s * q ** 3)); return h * (2 / 3 if MUT else 1)
_lu = np.linspace(-14, 8, 8801); _u = 10 ** _lu; _e = _u * H1(_u); _E = np.concatenate([[0], np.cumsum(.5 * (_e[1:] + _e[:-1]) * np.diff(_u))]) + _e[0] * _u[0] * 2 / 3
J = int(np.argmax(_e)); UTOP, ETOP = float(_u[J]), float(_e[J])                                      # the extra's top
def _look(t, u): x = (np.log10(np.maximum(u, 1e-14)) + 14) / (_lu[1] - _lu[0]); i = np.minimum(x.astype(int), len(_lu) - 2); f = x - i; return t[i] * (1 - f) + t[i + 1] * f
_le, _lE = np.log(_e), np.log(_E)
e = lambda u: np.where(u > 0, np.exp(_look(_le, u)), 0.); E = lambda u: np.where(u > 0, np.exp(_look(_lE, u)), 0.)
_lc = np.linspace(math.log(_e[0]), math.log(ETOP), 6000); _r1 = np.interp(_lc, _le[:J + 1], _lu[:J + 1]); _r2 = np.interp(_lc, _le[J:][::-1], _lu[J:][::-1])
def roots(c):
    """where e(m) = c on the way up and on the way down; both at the top if c is above it"""
    lc = np.log(np.maximum(c, 1e-300)); x = np.clip((lc - _lc[0]) / (_lc[1] - _lc[0]), 0, len(_lc) - 1.0001); i = x.astype(int); f = x - i; m1 = np.where(lc < _lc[0], (c / .75) ** 2, 10 ** (_r1[i] * (1 - f) + _r1[i + 1] * f)); return m1, 10 ** (_r2[i] * (1 - f) + _r2[i + 1] * f)
def ex(form, ub, uc, ud):
    """(X_b, X_c): added pull on ordinary matter and on cold dark energy; ud = strength at the switch"""
    on = ub > ud; eb = e(ub)
    if form == "A": return np.where(on, eb, 0.), np.zeros(np.broadcast(ub, uc).shape)
    if form == "B":
        m1, m2 = roots(uc); lo, hi = np.maximum(ud, m1), np.minimum(ub, m2); return np.where(on, np.maximum(eb - uc, 0), 0.), -np.where(uc < ETOP, np.maximum(hi - lo, 0), 0.)
    n = ub + uc; L = on & (ub * ub / 2 + E(ub) - E(np.minimum(ud, ub)) > n * n / 2); return np.where(L, eb - uc, 0.), np.where(L, -n, 0.)
def wx(form, ub, uc, ud):
    """w - n^2/2, in strengths squared"""
    if form == "A": return np.where(ub > ud, E(ub) - E(np.minimum(ud, ub)), 0.)
    if form == "B": m1, m2 = roots(uc); lo, hi = np.maximum(ud, m1), np.minimum(ub, m2); return np.where((uc < ETOP) & (hi > lo), E(hi) - E(lo) - uc * (hi - lo), 0.)
    n = ub + uc; return np.where(ub > ud, np.maximum(ub * ub / 2 + E(ub) - E(np.minimum(ud, ub)) - n * n / 2, 0), 0.)
gl = {n: np.polynomial.legendre.leggauss(n) for n in (10, 14, 16, 24, 32, 48)}
def cut(rs, c, R): return np.clip((R * R - (rs - c) ** 2) / (4 * rs * np.maximum(c, 1e-12)), 0, 1)       # part of a thin shell rs that lies in a ball at distance c
class Round:
    """r: field radii [n]. point: point mass of ordinary matter; bs, bm / cs, cm: shells (radius, mass) of extended ordinary matter / cold dark energy. mean: the cosmic mean counted, at redshift z."""
    def __init__(s, r, point=0., bs=None, bm=None, cs=None, cm=None, z=0., mean=True, nR=110, nm=16):
        r = np.atleast_1d(np.asarray(r, float)); t, w = gl[nm]; T, W = [], []
        for lo, hi, k in ((.02, .5, nR // 4), (.5, 5., nR // 2 - 5), (5., 600., nR // 2)): d = math.log(hi / lo) / k; T.append(np.log(lo) + d * (np.arange(k) + .5)); W.append(np.full(k, d))
        lR, wR = np.concatenate(T), np.concatenate(W); R = r[:, None] * np.exp(lR); h = np.minimum(r[:, None] / (2 * R), 1.)                 # inside the ball: mu < -h
        mu = np.concatenate([(-1 - h)[..., None] / 2 + (1 - h)[..., None] / 2 * t, (1 - h)[..., None] / 2 + (1 + h)[..., None] / 2 * t], -1); wm = np.concatenate([(1 - h)[..., None] / 2 * w, (1 + h)[..., None] / 2 * w], -1); R3 = R[..., None]; c = np.sqrt(np.maximum(r[:, None, None] ** 2 + R3 ** 2 + 2 * r[:, None, None] * R3 * mu, 1e-20))
        mb = np.zeros_like(c); mb[..., :nm] = np.where((h < 1)[..., None], point, 0.); s.vol = 4 * math.pi / 3 * RHOB0 * (1 + z) ** 3 * R3 ** 3
        if bs is not None: mb = mb + s._sum(bs, bm, c, R3)
        s.mb, s.mc = mb + mean * s.vol, (s._sum(cs, cm, c, R3) if cs is not None else 0.) + mean * X5 * s.vol; s.k = GK / R3 ** 2; s.w = -2 * wR[None, :, None] * wm * mu; s.r = r
    @staticmethod
    def _sum(rs, m, c, R):
        o = np.zeros(c.shape)
        for i in range(0, len(rs), 24): o += (cut(rs[i:i + 24], c[..., None], R[..., None]) * m[i:i + 24]).sum(-1)
        return o
    def pull(s, form, D, foot):
        """inward pulls added to Newton's: (on ordinary matter and light, on cold dark energy)"""
        a0 = A0[foot]; k = s.k / a0; xb, xc = ex(form, k * s.mb, k * s.mc, k * D * s.vol); return a0 * (s.w * xb).sum((1, 2)), a0 * (s.w * xc).sum((1, 2))
# ---- counted halos (NWT28 / NWT33, normal concentration)
mn = lambda x: np.log1p(x) - x / (1 + x)
import json
_J = json.load(open(os.path.join(NWT, "NWT28_halo_budget", "nwt28_budget.json"))); _LB = np.array(_J["lgMb"]); _LR = np.array(_J["lgM200"]["a"]) - _LB
m200 = lambda Mb: Mb * 10 ** np.interp(np.log10(Mb), _LB, _LR); rhoc = lambda z: 3 * (70e3 / (1e3 * KPC)) ** 2 * (.315 * (1 + z) ** 3 + .685) / (8 * math.pi * G) / MSUN * KPC ** 3
def par(M, z): return 5.71 * (M / (2e12 / .7)) ** -.084 * (1 + z) ** -.47, (3 * M / (800 * math.pi * rhoc(z))) ** (1 / 3)
def coldin(M, r, z, cut_=1.): c, R = par(M, z); return X5 / (1 + X5) * M * mn(np.minimum(r, cut_ * R) * c / R) / mn(c)
def shells(M, z, n=90, cut_=1.): c, R = par(M, z); x = np.geomspace(1e-3 * R, cut_ * R, n + 1); x[0] = 1e-9; m = np.diff(coldin(M, x, z, cut_)); return np.sqrt(np.maximum(x[1:] * x[:-1], (x[1:] / 2) ** 2)), m
def answer(y, c):
    """OVL1's formula for how the halo answers to its galaxy: y = the cold part's own pull, c = Newton's pull of the unchanged halo"""
    h = X5 * np.maximum(y / np.maximum(c, 1e-300) - 1, 0); return .45 + .38 * (h + 1.16) ** .53
def answered(sh, r, f):
    """shells with the enclosed mass changed by the factor f(r)"""
    rs, m = sh; C = np.cumsum(m) - m / 2; C2 = np.maximum.accumulate(C * np.interp(np.log(rs), np.log(r), f)); d = np.diff(np.concatenate([[0], C2])); d[-1] += max(C2[-1] - d.sum(), 0); return rs, d
