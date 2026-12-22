"""GOC2 (FROZEN_CRITERIA.md 03c58b4b94): clusters on the SPT-3G pressure map, with one and the same scan filter on the map and on the model pictures. Physics and catalogue from GOC1's library. Adopts nothing; kappa = 1/2, 5.41 and L* FITTED; no a0 anywhere."""
import os, sys
_H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(_H)), "closure_2026_12_21", "GOC1_gas_outside_clusters")); sys.dont_write_bytecode = True
from goc1_lib import *
import goc2_extract as X2
HERE = _H; WORK = X2.WORK; MM = X2.MM; _m = np.arange(MM + 1); TWO = np.where(_m == 0, 1.0, 2.0)
def highpass(m0=230.0, m1=290.0): return np.where(_m <= m0, 0.0, np.where(_m >= m1, 1.0, np.sin(.5 * np.pi * np.clip((_m - m0) / (m1 - m0), 0, 1)) ** 2))        # squared-cosine rise
CUTS = {"own": 1 - highpass(), "300-360": 1 - highpass(300.0, 360.0)}; GL = np.array([TWO * v for v in CUTS.values()]).T                                             # what is taken off, per m
SB2 = math.hypot(1.4 / 2.3548, .43 / math.sqrt(12)); FG = np.arange(0, 12.001, .02)                                                                                     # beam and pixel (arcmin); fine radial grid in R500
E8 = [0, .15, .3, 1, 1.5, 2, 2.25, 4, 6]                                                                                                                                # elementary shells; every variation is a sum of them
class Field:
    def __init__(s):
        r = np.load(os.path.join(WORK, "rings.npz")); s.dec, s.n, s.phi0, s.dphi, s.off, s.len, s.am = (r[k] for k in ("dec", "n", "phi0", "dphi", "off", "len", "am")); s.y = np.memmap(os.path.join(WORK, "pix.f32"), "<f4", "r"); s.sd, s.cd = np.sin(np.radians(s.dec)), np.cos(np.radians(s.dec))
    def rows(s, ra, de, R):
        """pixels within R arcmin: per ring (ring, first column, azimuth relative to the centre, distance in arcmin, position north in arcmin)"""
        p0 = math.radians((ra + 180) % 360 - 180); sd, cd = math.sin(math.radians(de)), math.cos(math.radians(de)); a = R / 60; i0, i1 = np.searchsorted(-s.dec, [-(de + a), -(de - a)])
        for i in range(max(i0, 0), min(i1, len(s.dec))):
            h = (math.sin(math.radians(R / 120)) ** 2 - math.sin(math.radians(s.dec[i] - de) / 2) ** 2) / (cd * s.cd[i])
            if h <= 0: continue
            w = 2 * math.asin(min(1, math.sqrt(h))); j0, j1 = max(0, math.ceil((p0 - w - s.phi0[i]) / s.dphi[i])), min(s.len[i] - 1, math.floor((p0 + w - s.phi0[i]) / s.dphi[i]))
            if j1 < j0: continue
            f = s.phi0[i] + s.dphi[i] * np.arange(j0, j1 + 1) - p0; d = 2 * np.arcsin(np.sqrt(math.sin(math.radians(s.dec[i] - de) / 2) ** 2 + cd * s.cd[i] * np.sin(f / 2) ** 2)); yield i, j0, f, np.degrees(d) * 60, (s.dec[i] - de) * 60, p0
def bad_pixels(): return np.memmap(os.path.join(WORK, "bad.u1"), "u1", "r")
def powers(f): z = np.exp(1j * f); E = np.empty((len(f), MM + 1), complex); E[:, 0] = 1; E[:, 1:] = z[:, None]; return np.multiply.accumulate(E, axis=1)      # exp(i m f), m = 0 .. MM
def smooth(P, sig):
    """projected profile on XG (R500 units) smoothed by a round Gaussian of sig (R500 units), on FG"""
    K = np.exp(-(FG[:, None] - XG[None, :]) ** 2 / (2 * sig * sig)) * i0e(FG[:, None] * XG[None, :] / sig ** 2) * XG[None, :] * _wg0; K /= np.maximum(K.sum(1)[:, None], 1e-300); return K @ P
_wg0 = np.gradient(XG)[None, :]
EXTRA = None
def look(F, ra, de, th, prof=None, nbr=None, bad=None, add=None, noy=False, fade=None):
    """ring means round one place. prof: (len(FG), T) smoothed model profiles in R500 units; nbr: function of distance in arcmin; add: profile planted into the map before anything is done (test); noy: the map itself is not read out (model pictures only); fade: y beyond R500 is multiplied by this before the filter (test).
    returns y ring means per filter (2, NB), the same for the north-south and east-west halves (2, 2, NB), good fraction (NB), pixel scatter in x 5-8, and the model ring means (2, NB, T) with halves (2, 2, NB, T)"""
    T = 0 if prof is None else prof.shape[1]; Tn = 0 if nbr is None else nbr.K; TT = T + Tn; ym = np.zeros((2, 2, NB)); cnt = np.zeros((2, NB)); tot = np.zeros(NB); mod = np.zeros((2, 2, NB, TT)); s2 = s1 = s0 = 0.0
    wide = np.radians(np.arange(-14, 14.001, .1)); Ew = powers(wide) if Tn else None
    for i, j0, f, d, dy, p0 in F.rows(ra, de, 8 * th):
        x = d / th; k = np.minimum(np.searchsorted(XE, x, side="right") - 1, NB - 1); y = np.asarray(F.y[F.off[i] + j0: F.off[i] + j0 + len(f)], float); g = y != 0
        on = g.copy()
        if bad is not None: g &= np.asarray(bad[F.off[i] + j0: F.off[i] + j0 + len(f)]) == 0
        E = powers(f); ph = np.exp(1j * _m * p0); a = F.am[i] * ph
        if noy: y, a = np.zeros(len(y)), 0 * a
        if fade is not None: pa = (fade - 1) * y * (x > 1); y = y + pa; a = a + pa @ E.conj() / F.n[i]
        if add is not None: pa = np.interp(x, FG, add, right=0.0) * on; y = y + pa; a = a + pa @ E.conj() / F.n[i]
        yf = y[:, None] - (E @ (GL * a[:, None])).real; h = (abs(dy) < d * .70710678).astype(int); tot += np.bincount(k, minlength=NB); kk = h * NB + k; cnt += np.bincount(kk[g], minlength=2 * NB).reshape(2, NB)       # h = 1: east-west half
        for q in range(2): ym[q] += np.bincount(kk[g], yf[g, q], 2 * NB).reshape(2, NB)
        o = g & (k >= 11); s0 += o.sum(); s1 += yf[o, 0].sum(); s2 += (yf[o, 0] ** 2).sum()
        if TT:
            P = np.zeros((len(f), TT)); A = np.zeros((MM + 1, TT), complex)
            if T: P[:, :T] = prof_at(prof, x); A[:, :T] = E.conj().T @ (P[:, :T] * on[:, None]) / F.n[i]
            if Tn:
                P[:, T:] = nbr(d); cw = math.cos(math.radians(de)) * F.cd[i]; dw = np.degrees(2 * np.arcsin(np.sqrt(np.sin(np.radians(dy / 60) / 2) ** 2 + cw * np.sin(wide / 2) ** 2))) * 60; ins = (wide + p0 > F.phi0[i]) & (wide + p0 < F.phi0[i] + F.dphi[i] * F.len[i]); A[:, T:] = Ew.conj().T @ (nbr(dw) * ins[:, None]) * (wide[1] - wide[0]) / (2 * math.pi)
            for q in range(2):
                M = P - (E @ (GL[:, q, None] * A)).real
                for t in range(TT): mod[q, :, :, t] += np.bincount(kk[g], M[g, t], 2 * NB).reshape(2, NB)
    n = cnt.sum(0); N1 = np.maximum(n, 1); N2 = np.maximum(cnt, 1); rms = math.sqrt(max(s2 / s0 - (s1 / s0) ** 2, 0)) if s0 > 50 else np.nan
    return ym.sum(1) / N1, ym / N2, n / np.maximum(tot, 1), rms, mod.sum(1) / N1[None, :, None], mod / N2[None, :, :, None]
def prof_at(prof, x): u = np.clip(x / .02, 0, len(FG) - 1.001); k = u.astype(int); w = (u - k)[:, None]; return prof[k] * (1 - w) + prof[k + 1] * w
_rn = np.geomspace(.02, 60, 160)                                                                                                                                         # comoving Mpc
class Neighbours:
    """projected matter correlation per comoving Mpc of depth, with nothing inside rx R500 (rx = 2.4) and all the way in (rx = 0); in 1e-6"""
    K = 2
    def __init__(s, L, DA, z):
        l = np.r_[0, np.geomspace(.01, 100, 400)]; r = np.hypot(_rn[:, None], l[None, :]); x = XI(r); s.t = np.array([2 * np.trapz(x * (1 - np.exp(-(r / (2.4 * L)) ** 4)), l, axis=1), 2 * np.trapz(x, l, axis=1)]).T * 1e-6; s.c = DA * (1 + z) * math.pi / 180 / 60
    def __call__(s, d): u = np.log(np.clip(d * s.c, _rn[0], _rn[-1])); return np.stack([np.interp(u, np.log(_rn), s.t[:, q]) for q in range(2)], 1)
SETS = {"base": {}, "turbulence": dict(turb=True), "c x 0.7": dict(cf=.7), "c x 1.4": dict(cf=1.4), "mass 0.75": dict(m=.75), "mass 1.1": dict(m=1.1)}
def shells3d(c5, turb=False, m=1.0):
    """projected pressure (P500 R500 units of the catalogue) of each elementary shell holding one full cosmic share; m = true over catalogue mass"""
    k = m ** (1 / 3); S = []
    for a, b in zip(E8[:-1], E8[1:]): G = weight(lambda x: ((x >= a) & (x < b)).astype(float), c5); S.append(project(lambda x: m ** (2 / 3) * G(x / k) * (NELSON(x / k) if turb else 1.0)))
    return np.array(S).T
def allsets(c5): return np.concatenate([shells3d(k.get("cf", 1) * c5, k.get("turb", False), k.get("m", 1.0)) for k in SETS.values()], 1)
def sample(c):
    r = (c["ra"] + 180) % 360 - 180; return np.where((c["Mg"] > 0) & (c["M5"] > .5e14) & (c["pc"] < .1) & (c["z"] > .04) & (c["z"] < .35) & (c["th"] > 2.5) & (r > -50) & (r < 52.5) & (c["de"] > -70) & (c["de"] < -42))[0]
