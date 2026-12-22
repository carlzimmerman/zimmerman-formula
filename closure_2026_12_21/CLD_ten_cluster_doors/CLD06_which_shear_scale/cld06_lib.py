"""CLD06 library: the eRASS1 catalogue, the count-rate relations, and the mean mass or lensing signal each relation gives at one count rate and redshift. kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import json, math, os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import warnings; warnings.filterwarnings("ignore")
import numpy as np
from astropy.io import fits
from colossus.cosmology import cosmology; from colossus.lss import mass_function; from colossus.halo import profile_nfw, concentration
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE))); LN = math.log(10); PAR = ["A", "B", "F", "G", "S"]
JOINT = dict(A=.64, B=1.38, F=-.30, G=.29, S=.98)        # the three-survey relation (arXiv 2402.08458), recalled; checked in KA2 against the catalogue's own masses
BWL = {"KiDS": ((.043, .031, -.029, .062), 1.040), "DES": ((-.066, -.075, -.101, -.092), 1.030), "HSC": ((-.007, -.023, -.078, -.145), 1.047)}; ZB = (.24, .42, .68, .95)      # papers' tables: ln(M_WL / M) at 2e14 and its mass slope
def bwl(n, lnM, z): b, s = BWL[n]; return np.interp(z, ZB, b) + (s - 1) * (lnM - math.log(2e14))
def catalogue():
    D = fits.open(os.path.join(REPO, "real_research", "data", "erass1cl_primary_v3.2.fits"))[1].data; f = lambda n: np.asarray(D[n], float); c = {k: f(n) for k, n in dict(z="BEST_Z", M="M500", cr="CR500", crl="CR500_L", crh="CR500_H", mg="MGAS500", r5="R500", ext="EXT_LIKE", dec="DEC", ra="RA", pc="PCONT", ml="M500_L", mh="M500_H").items()}; c["M"] *= 1e13; c["ml"] *= 1e13; c["mh"] *= 1e13; c["mg"] *= 1e11; c["name"] = np.array([str(x).strip() for x in D["NAME"]]); return c
LM = np.linspace(math.log(5e12), math.log(6e15), 140); ZG = np.linspace(.05, .85, 17)
class Engine:
    """mass function and halo signal on a grid of mass and redshift; reference cosmology flat, 0.3, h 0.7 (the papers' distances: 0.331, 68.06, in the relation itself)"""
    sh = math.log(.7 / .6806)                             # the relations' masses are in the papers' frame (H0 68.06); everything else here is in the h 0.7 frame, where the same halo has M x 0.6806 / 0.7
    def __init__(s, band=(.714, 3.05), cm="diemer15", Om=.3, s8=.81, base=None):
        c = cosmology.setCosmology("cld06rel", dict(flat=True, H0=68.06, Om0=.331, Ob0=.0486, sigma8=.81, ns=.9707)); s.dl = lambda z: np.interp(z, ZF, DL); ZF = np.linspace(.01, 1.5, 600); DL = np.array([c.luminosityDistance(z) for z in ZF]); s.E = lambda z: np.sqrt(.331 * (1 + np.asarray(z)) ** 3 + .669)
        c = cosmology.setCosmology("cld06ref", dict(flat=True, H0=70., Om0=Om, Ob0=.048, sigma8=s8, ns=.96)); M = np.exp(LM); s.lnn = base.lnn if base is not None else np.array([np.log(np.maximum(mass_function.massFunction(M * .7, z, mdef="500c", model="tinker08", q_in="M", q_out="dndlnM"), 1e-300)) for z in ZG]); R = np.logspace(math.log10(band[0]), math.log10(band[1]), 24); s.lnS = np.empty((len(ZG), len(LM)))
        for i, z in enumerate(ZG):
            t = [math.log(float(np.mean(profile_nfw.NFWProfile(M=m * .7, c=concentration.concentration(m * .7, "500c", z, model=cm), z=z, mdef="500c").deltaSigma(R * 700.) * .7e-6))) for m in M[::6]]; s.lnS[i] = np.interp(LM, LM[::6], t)
    def row(s, T, z): u = np.clip((z - ZG[0]) / (ZG[1] - ZG[0]), 0, len(ZG) - 1.001); i = u.astype(int); w = (u - i)[:, None]; return T[i] * (1 - w) + T[i + 1] * w
    def mean_lncr(s, p, z):
        x = np.log((1 + z) / 1.35); L = (LM - math.log(2e14))[None, :]; return math.log(.1) + math.log(p["A"]) + (p["B"] + p["F"] * x)[:, None] * L + (-2 * np.log(s.dl(z) / s.dl(.35)) + 2 * np.log(s.E(z) / s.E(.35)) + p["G"] * x)[:, None]
    def inverse(s, p, cr, z): x = np.log((1 + z) / 1.35); return math.log(2e14) + (np.log(cr / .1) - math.log(p["A"]) + 2 * np.log(s.dl(z) / s.dl(.35)) - 2 * np.log(s.E(z) / s.E(.35)) - p["G"] * x) / (p["B"] + p["F"] * x)
    def pdf(s, p, cr, z, ecr=0.): v = p["S"] ** 2 + ecr ** 2; q = s.row(s.lnn, z) - (np.log(cr)[:, None] - s.mean_lncr(p, z)) ** 2 / (2 * v[:, None] if np.ndim(v) else 2 * v); q -= q.max(1, keepdims=True); w = np.exp(q); return w / w.sum(1, keepdims=True)
    def moments(s, p, cr, z, ecr=0., bias=None):
        """per object: mean ln M, ln of the mean halo signal (of M, or of the shear mass M exp(b) when bias names a survey), and the mass whose signal equals that mean"""
        w = s.pdf(p, cr, z, ecr); S = s.row(s.lnS, z)
        if bias: b = np.array([bwl(bias, LM, a) for a in z]) if np.ptp(z) > 0 else bwl(bias, LM, z[0])[None, :]
        else: b = 0.
        Sb = np.array([np.interp(LM + q - s.sh, LM, y) for q, y in zip(np.broadcast_to(b, S.shape), S)])
        m = np.log((w * np.exp(Sb)).sum(1)); return (w * LM).sum(1), m, np.array([np.interp(a, y, LM) for a, y in zip(m, S)])
def draws(post, n, seed=1):
    """posterior draws: exact marginals, correlations from the contours (Gaussian copula)"""
    from scipy.stats import norm
    g = np.random.default_rng(seed); u = norm.cdf(g.standard_normal((n, 5)) @ np.linalg.cholesky(np.array(post["cor"])).T); q = np.linspace(.0005, .9995, 400); return [dict(zip(PAR, r)) for r in np.array([np.interp(u[:, j], q, post[p]["grid"]) for j, p in enumerate(PAR)]).T]
def central(post): return {p: post[p]["mean"] for p in PAR}
