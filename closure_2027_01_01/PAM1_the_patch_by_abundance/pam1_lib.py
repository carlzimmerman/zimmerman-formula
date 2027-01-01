"""PAM1 library (FROZEN_CRITERIA.md, aa0e7de354): patch count (colossus), galaxy counts (GAMA, SDSS), rank match with and without scatter.
Masses in Msun, densities per Mpc^3, h = 0.674 taken out everywhere.
PAM1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import math, sys
sys.dont_write_bytecode = True
import numpy as np
from colossus.cosmology import cosmology
from colossus.lss import mass_function

NAT, OM, H = 5.41, .315, .674; COLD = NAT / (1 + NAT)
# the record's background; sigma_8 and n_s borrowed from the same Planck fit (not part of the record)
cosmology.setCosmology("pam1", dict(flat=True, H0=100 * H, Om0=OM, Ob0=OM / (1 + NAT), sigma8=.811, ns=.965, relspecies=False))
CO = cosmology.getCurrent()
RHO_M = CO.rho_m(0) * 1e9 * H * H          # Msun / Mpc^3 (colossus gives Msun h^2 / kpc^3)

LGH = np.arange(4., 16.5, .005)             # log patch mass grid, Msun
HMF = dict(tinker08="200m", despali16="vir", press74="fof")
def dn_dlgM(model="tinker08", lg=LGH):
    """patches per Mpc^3 per dex of mass, z = 0"""
    Mh = 10 ** lg * H; q = mass_function.massFunction(Mh, 0., mdef=HMF[model], model=model, q_out="dndlnM")
    return q * H ** 3 * math.log(10)

# galaxy counts as printed (h = 0.7), carried to h = 0.674: phi x (h/0.7)^3, M* x (0.7/h)^2
SMF = dict(baldry12=(10.66, 3.96e-3, -.35, .79e-3, -1.47),     # arXiv 1111.5707, abstract and eq. 6, Chabrier
           baldry08=(10.648, 4.26e-3, -.46, .58e-3, -1.58))    # arXiv 0804.2892, eq. 3
def smf(name, lg):
    """galaxies per Mpc^3 per dex of stars"""
    lm, p1, a1, p2, a2 = SMF[name]; lm = lm + 2 * math.log10(.7 / H); c = (H / .7) ** 3; x = 10 ** (lg - lm)
    return math.log(10) * np.exp(-x) * c * (p1 * x ** (a1 + 1) + p2 * x ** (a2 + 1))

def cum_above(lg, dn):
    """N(> lg) for a count per dex on an even grid"""
    d = lg[1] - lg[0]; c = np.cumsum((dn * d)[::-1])[::-1]; return c - .5 * dn * d

LGS = np.arange(-1., 12.8, .005)            # log stars grid
def match(dnh, dns, lgh=LGH, lgs=LGS):
    """rank match without scatter: log stars for each patch on lgh"""
    Nh, Ns = cum_above(lgh, dnh), cum_above(lgs, dns); ok = (Nh > Ns[-1]) & (Nh < Ns[0])
    out = np.full(len(lgh), np.nan); out[ok] = np.interp(np.log(Nh[ok]), np.log(Ns[::-1]), lgs[::-1]); return out

def patch_of(lgstars, rel, lgh=LGH):
    """invert a rising relation: log patch for log stars"""
    k = np.isfinite(rel); return np.interp(lgstars, rel[k], lgh[k])

def convolve(dnh, rel, sig, lgh=LGH, lgs=LGS):
    """galaxy count from patches with log-normal scatter sig (dex; a number or one per patch) in stars at fixed patch"""
    k = np.isfinite(rel); s = np.broadcast_to(np.asarray(sig, float), lgh.shape)[k]; d = lgh[1] - lgh[0]
    out = np.zeros(len(lgs))
    for i in range(0, len(lgs), 400):
        g = lgs[i:i + 400, None]; out[i:i + 400] = (dnh[k] * d * np.exp(-.5 * ((g - rel[k]) / s) ** 2) / (s * math.sqrt(2 * math.pi))).sum(1)
    return out

def deconvolve(dnh, dns, sig, n=40, lgh=LGH, lgs=LGS):
    """middle relation such that the count made with scatter gives dns back; returns relation and the worst miss (ratio - 1) over 1e7 to 10^11.5"""
    true = dns.copy(); win = (lgs >= 7) & (lgs <= 11.5)
    for _ in range(n):
        rel = match(dnh, true); mod = convolve(dnh, rel, sig); true = true * np.where(mod > 0, dns / np.maximum(mod, 1e-300), 1.)
    rel = match(dnh, true); mod = convolve(dnh, rel, sig); return rel, float(np.max(np.abs(mod[win] / dns[win] - 1)))

def patch_at_stars(lgstars, dnh, rel, sig, q=(.5,), lgh=LGH):
    """log patch at fixed stars: quantiles of (count of patches) x (chance of those stars)"""
    k = np.isfinite(rel); s = np.broadcast_to(np.asarray(sig, float), lgh.shape)[k]; out = []
    for x in np.atleast_1d(lgstars):
        w = dnh[k] * np.exp(-.5 * ((x - rel[k]) / s) ** 2) / s; c = np.cumsum(w); c /= c[-1]; out.append([float(np.interp(qq, c, lgh[k])) for qq in q])
    return np.array(out)

def X_of(lgstars, lgpatch, ordinary):
    return COLD * 10 ** np.asarray(lgpatch) / np.asarray(ordinary)

# Garrison-Kimmel 2014 eq. 4 and 2017 eqs. 5, 7 (satellites), tied at M* 5e9, M_peak 10^11.5 (2017) or 3e6 at 1e10 (2014)
def gk14(lgh): return math.log10(3e6) + 1.92 * (lgh - 10.)
def gk17(lgh, alpha): return math.log10(5e9) + alpha * (lgh - 11.5)
