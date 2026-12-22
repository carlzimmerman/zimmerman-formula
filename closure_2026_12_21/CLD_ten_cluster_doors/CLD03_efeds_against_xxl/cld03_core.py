"""CLD03: the comparison itself (imported by cld03.py). D = y(eFEDS) - y(XXL) at the same baryon mass and redshift, y = lg[M500 / M_pred(< R500)]. PLAN.md fixes the choices.
kappa = 1/2, 5.41 and L* FITTED; footings agree to machine precision here and are never pooled; adopts nothing."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cld03_lib import *
from scipy.interpolate import RegularGridInterpolator as RI
from scipy.optimize import minimize
from scipy.stats import norm
KT = json.load(open(os.path.join(HERE, "ktable.json"))); AX = [np.array(KT[k]) for k in ("LR", "Z", "LB", "LF")]; KI = {h: RI(AX, np.array(KT["K"][str(h)])) for h in HS}
SH = json.load(open(os.path.join(HERE, "shear.json"))); LMg = np.array(SH["LM"]); Sall = np.array(SH["S"]) / SH["ks"]; SIX = {n: i for i, n in enumerate(SH["ids"])}
lg = np.log10
def lgpred(mg, ms, R, z, model, h):
    """lg of the predicted total mass inside R from the gas and stars inside R"""
    mb = mg + ms
    if model == "lcdm": return lg(mb / FG)
    p = np.stack(np.broadcast_arrays(lg(R), z, lg(mb / m500_of(R, z)), lg(ms / mg)), -1); return lg(mb) + KI[h](np.clip(p, [a[0] for a in AX], [a[-1] for a in AX]))
def gshape(x):
    """gas inside x r500,MT over gas inside r500,MT, the record's shape (core 0.15, slope 2.777 beyond)"""
    a = 1 / .15; f = lambda u: u - np.arctan(u); s = .2225574; return np.where(x <= 1, f(np.minimum(x, 1) * a) / f(a), 1 + (a ** 3 / (1 + a * a)) * (np.maximum(x, 1) ** s - 1) / s / f(a))
c500 = lambda M, z: 10 ** (.478 - .085 * (lg(np.asarray(M)) - 14.3) - .30 * lg((1 + np.asarray(z)) / 1.35))      # fit to Diemer & Joyce 2019 over the range used (checked in cld03.py)
mshear = lambda M, z: 1e14 * .89 * (np.asarray(M) * np.sqrt(E2(z)) / 1e14) ** 1.09 / np.sqrt(E2(z))                # shear mass of a true mass (Umetsu's simulations, fitted by Akino et al. 2022)
munshear = lambda M, z: 1e14 * ((np.asarray(M) * np.sqrt(E2(z)) / 1e14) / .89) ** (1 / 1.09) / np.sqrt(E2(z))
# ---------------- eFEDS gas with upper limits
def fit_gas(E, nsig=2., mass="M500"):
    """lg gas = a + b (lg M500 - 14.301) + c lg((1+z)/1.35) + scatter; a limit is a limit: the measured value fell below it"""
    x, w = lg(E[mass]) - math.log10(2e14), lg((1 + E["z"]) / 1.35); y = lg(E["Mg"]); L = E["lim"]; em = np.where(L, 0, np.nan_to_num(E["eMg"] / E["Mg"])) / math.log(10); g = np.linspace(-4, 4, 81); gw = norm.pdf(g); gw /= gw.sum()
    def nll(p):
        m = p[0] + p[1] * x + p[2] * w; s = math.exp(p[3]); a = norm.logpdf(y[~L], m[~L], np.hypot(s, em[~L])).sum(); t = m[L][:, None] + s * g; return -(a + np.log((gw * norm.cdf(nsig * (1 - 10 ** (t - y[L][:, None])))).sum(1) + 1e-300).sum())
    r = minimize(nll, [13., 1.2, .1, -1.9], method="Nelder-Mead", options=dict(maxiter=4000, xatol=1e-4, fatol=1e-4)); return r.x
def draws(E, p, n=50, nsig=2., seed=1, mass="M500"):
    rng = np.random.default_rng(seed); G = np.repeat(E["Mg"][None], n, 0); L = np.flatnonzero(E["lim"]); t = np.linspace(-6, 6, 241)
    for i in L: m = p[0] + p[1] * (math.log10(E[mass][i] / 2e14)) + p[2] * math.log10((1 + E["z"][i]) / 1.35); v = m + math.exp(p[3]) * t; w = norm.pdf(t) * norm.cdf(nsig * (1 - 10 ** (v - math.log10(E["Mg"][i])))); G[:, i] = 10 ** rng.choice(v, n, p=w / w.sum())
    return G
# ---------------- the two sides
def efeds_side(E, G, model, h, starx=1., gasx=1., mass="M500"):
    M = E[mass]; ms = mstar(M, E["z"]) * starx; return lg(M) - lgpred(G * gasx, ms, E["R500"], E["z"], model, h), lg(G * gasx + ms)        # y, lg M_b (one row per draw)
def neighbours(xb, xz, eb, ez, K=5, usez=True):
    d2 = ((xb[:, None] - eb) / .15) ** 2 + (((xz[:, None] - ez) / .05) ** 2 if usez else 0); j = np.argsort(d2, 1)[:, :K]; d = np.sqrt(np.take_along_axis(d2, j, 1)); return j, d[:, min(2, K - 1)] <= 2
def xxl_state(X, M, model, h, starx=1., gasxx=1.):
    """XXL baryons and prediction inside the r500 of the mass M: lg M_pred, lg M_b"""
    R = r500_of(M, X["z"]); mg = X["Mg"] * gasxx * gshape(R / X["rMT"]); ms = mstar(M, X["z"]) * starx; return lgpred(mg, ms, R, X["z"], model, h), lg(mg + ms)
def solve_mass(X, off, model, h, it=40, **k):
    """M500 such that lg M500 = off + lg M_pred(< its own R500)"""
    M = np.full(len(X["z"]), 1e14)
    for _ in range(it): M = 10 ** (.5 * lg(M) + .5 * np.clip(off + xxl_state(X, M, model, h, **k)[0], 12.3, 15.9))
    return M
def expected_sn(X, M):
    """expected linear signal-to-noise of halos of true mass M"""
    x = np.clip(lg(mshear(M, X["z"])), LMg[0], LMg[-1] - 1e-6); i = ((x - LMg[0]) / .1).astype(int); f = (x - LMg[i]) / .1; S = Sall[X["row"]]; r = np.arange(len(x)); return S[r, i] * (1 - f) + S[r, i + 1] * f
MU = np.arange(-1., 1.0001, .05)
def mass_from_enc(Me, R, z):
    """M500 of the NFW halo that holds Me inside R"""
    M = np.array(Me, float)
    for _ in range(60): M = np.sqrt(M * Me / nfw_frac(R / r500_of(M, z), c500(M, z)))
    return M
def fit_level(X, massfn, boot=0, seed=0):
    """mu such that halos of true mass massfn(mu) return the measured signal-to-noise. Estimating equation with weights expected slope / variance (unbiased whatever the variance model):
    variance = shape (1) + structure along the line of sight (0.1) + (0.25 of the signal)^2"""
    s = np.array([expected_sn(X, massfn(m)) for m in MU]); v = 1.1 + (.25 * s) ** 2; e = np.gradient(s, MU, axis=0) * (X["SN"] - s) / v
    def root(ix): f = e[:, ix].sum(1); b = np.flatnonzero((f[:-1] > 0) & (f[1:] <= 0)); return np.nan if not len(b) else float(MU[b[0]] + .05 * f[b[0]] / (f[b[0]] - f[b[0] + 1]))
    n = len(X["z"]); rng = np.random.default_rng(seed); m = root(np.arange(n)); return (m, np.array([root(rng.choice(n, n)) for _ in range(boot)])) if boot else m
