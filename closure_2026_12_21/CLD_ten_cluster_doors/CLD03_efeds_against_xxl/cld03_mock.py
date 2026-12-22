#!/usr/bin/env python3
"""CLD03 mocks. (P) What the stored row's statistic, a ratio of sums of posterior-centre masses, returns for the XXL clusters when the true masses are known.
(S) What X-ray selection and the papers' mass estimators do to D when both surveys draw from ONE population (so the true D is zero).
    python3 -I -B cld03_mock.py -> mock.json      kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cld03_core import *
from colossus.cosmology import cosmology; from colossus.lss import mass_function
C = cosmology.setCosmology("cld03", dict(flat=True, H0=70., Om0=.3, Ob0=.048, sigma8=.81, ns=.96)); OUT = {}; rng = np.random.default_rng(12)
# ---------------- P: posterior centres
RC = np.sqrt((e := np.logspace(math.log10(.3), math.log10(3.), 9))[1:] * e[:-1]) / .7; X = load_xxl(); ok = np.isfinite(X["MT"]); K = np.array(SH["k"]) * SH["ks"]
def dsig(M200, c, z):
    """NFW excess density [M_sun / pc^2] at the 8 comoving radii"""
    r2 = (3 * M200 / (800 * math.pi * rhoc(z))) ** (1 / 3); rs = r2 / c; d = M200 / (4 * math.pi * rs ** 3 * (np.log(1 + c) - c / (1 + c))); x = (RC / (1 + z)) / rs[..., None]; x = np.where(abs(x - 1) < 1e-4, 1.0001, x)
    a = np.sqrt(np.abs((1 - x) / (1 + x))); t = np.where(x < 1, np.arctanh(np.minimum(a, 1 - 1e-12)), np.arctan(a)) / np.sqrt(np.abs(x * x - 1)); return 4 * rs[..., None] * d[..., None] * 1e-12 * ((np.where(x < 1, 2 * t, 2 * t) + np.log(x / 2)) / x ** 2 - .5 * np.where(x < 1, (1 - 2 * t) / (x * x - 1), (1 - 2 * t) / (x * x - 1)))
lm, lc = np.meshgrid(np.linspace(math.log(1e12 / .7), math.log(1e16 / .7), 90), np.linspace(0, math.log(20), 24), indexing="ij"); MG, CG = np.exp(lm), np.exp(lc)
def wmed(v, w): i = np.argsort(v); c = np.cumsum(w[i]); return v[i][np.searchsorted(c, .5 * c[-1])]
def biw(v, w):
    m = wmed(v, w); u = (v - m) / (6 * wmed(abs(v - m), w)); g = w * (1 - u * u) ** 2 * (abs(u) < 1); return m + (g * (v - m)).sum() / g.sum()
def biwc(v, w): return biw(v.ravel(), w.ravel())
rat, ratm, rat5 = [], [], []; NM = 40; data = {}
for i in np.flatnonzero(ok):
    z = X["z"][i]; mod = dsig(MG, CG, z); s = K[SIX[X["id"][i]]] / RC; M5 = X["MT"][i]; c5 = float(c500(M5, z)); rs = float(r500_of(M5, z)) / c5; u = np.linspace(1, 3, 400); r2u = u * float(r500_of(M5, z)); men = M5 * nfw_frac(u, c5) / (4 / 3 * math.pi * r2u ** 3) / rhoc(z); u2 = float(np.interp(-200, -men, u)); M2, c2 = M5 * float(nfw_frac(u2, c5)), u2 * c5
    o = []
    for j in range(NM):
        ct = c2 * math.exp(.3 * rng.standard_normal()); t = dsig(np.array(M2), np.array(ct), z) * math.exp(.2 * rng.standard_normal()); y = t + s * rng.standard_normal(8); v = s ** 2 + (.2 * mod) ** 2; lp = -.5 * ((y - mod) ** 2 / v + np.log(v)).sum(-1); w = np.exp(lp - lp.max()); mb, cb = biwc(MG, w), biwc(CG, w); r2 = (3 * mb / (800 * math.pi * rhoc(z))) ** (1 / 3); o.append((mb * float(nfw_frac(X["rMT"][i] / r2, cb)), wmed(MG.ravel(), w.ravel()) / M2, mb / M2))
    data[i] = (np.array(o), M5 * float(nfw_frac(X["rMT"][i] / float(r500_of(M5, z)), c5)))
S = np.array([sum(d[0][j, 0] for d in data.values()) for j in range(NM)]) / sum(d[1] for d in data.values()); mm = np.array([d[0][:, 1:] for d in data.values()])
OUT["P"] = dict(ratio_of_sums=float(lg(S).mean()), spread=float(lg(S).std()), median_of_ratio=float(lg(np.median(mm[..., 1]))), n=int(ok.sum())); print(f"P: the stored row's statistic returns {lg(S).mean():+.3f} dex (one realisation scatters by {lg(S).std():.3f}) when M500,MT are the true masses; typical cluster: centre / truth {np.median(mm[..., 1]):.2f}")
# ---------------- S: one population, two flux limits
zg = np.linspace(.05, 1., 20); LMh = np.linspace(math.log(1.5e13), math.log(1.6e15), 60); hmf = np.array([mass_function.massFunction(np.exp(LMh) * .7, z, mdef="500c", mass_def_in="500c", mass_def_out="500c", model="tinker08", q_out="dndlnM") if False else mass_function.massFunction(np.exp(LMh) * .7, z, mdef="500c", model="tinker08", q_out="dndlnM") for z in zg])
dv = np.array([C.comovingDistance(0., z) ** 2 / math.sqrt(float(E2(z))) for z in zg]); W = RI((zg, LMh), np.log(hmf * dv[:, None]))
def mock(sg, sL=.7, rL=.9, sE=.30, rE=.63, sT=.30, est=True, seed=1, N=3000000, sel="both"):
    r = np.random.default_rng(seed); z = r.uniform(.05, 1., N); x = r.uniform(LMh[0], LMh[-1], N); w = np.exp(W(np.c_[z, x])); k = r.random(N) * w.max() < w * 40; z, x = z[k], x[k]; ww = np.maximum(w[k] / w.max() * 40, 1.)              # most massive end complete, light end thinned by weight
    n = len(z); g0 = r.standard_normal(n); eg = sg * g0; eL = sL * (rL * g0 + math.sqrt(1 - rL ** 2) * r.standard_normal(n)); eE = sE * (rE * g0 + math.sqrt(1 - rE ** 2) * r.standard_normal(n)); ez = np.sqrt(E2(z)); q = x + np.log(ez / 1e14); L = np.exp(.29 + 1.38 * q + eL) * ez * 1e43; LE = np.exp(.29 + 1.38 * q + eE) * ez * 1e43
    dl = np.interp(z, zg, [C.luminosityDistance(t) / .7 for t in zg]) * 3.0857e24; F = 4 * math.pi * dl ** 2; sx = L > 3e-14 * F; se = (LE if est else L) > 1e-14 * F; mg = np.exp(1.95 + 1.29 * q + eg) / ez * 1e12; lb = lg(mg + mstar(np.exp(x), z))
    ix, ie = np.flatnonzero(sx), np.flatnonzero(se); ix = ix[(z[ix] < 1)]; px = r.choice(ix, 1500, p=ww[ix] / ww[ix].sum()); pe = r.choice(ie, 25000, p=ww[ie] / ww[ie].sum())
    def cond(obs, p): A = np.c_[np.ones(len(p)), obs, obs ** 2, np.log(1 + z[p]), np.log(1 + z[p]) ** 2, obs * np.log(1 + z[p])]; return A @ np.linalg.lstsq(A, x[p], rcond=None)[0]
    if est: tE = cond(np.log(LE[pe] / 1e43), pe); tX = cond(x[px] + sT * r.standard_normal(len(px)), px)
    else: tE, tX = x[pe], x[px]
    lx, le = lb[px], lb[pe]; yE, yX = tE / math.log(10) - le, tX / math.log(10) - lx; j, good = neighbours(lx, lg(1 + z[px]), le, lg(1 + z[pe])); d = yE[j].mean(1) - yX; return float(d[good].mean()), float(d[good].std() / math.sqrt(good.sum()))
OUT["S"] = {}
for nm, k in (("papers' estimators, gas scatter 0.20", dict(sg=.20)), ("papers' estimators, 0.074", dict(sg=.074)), ("papers' estimators, 0.39", dict(sg=.39)), ("true masses, 0.20", dict(sg=.20, est=False)), ("true masses, 0.074", dict(sg=.074, est=False)), ("true masses, 0.39", dict(sg=.39, est=False)), ("true masses, no scatter", dict(sg=1e-6, est=False, sL=1e-6))):
    v = [mock(seed=s, N=1200000, **k) for s in (1, 2)]; OUT["S"][nm] = [float(np.mean([a[0] for a in v])), float(np.mean([a[1] for a in v]) / math.sqrt(2))]; print(f"S: {nm:38s} lean of D {OUT['S'][nm][0]:+.3f} +- {OUT['S'][nm][1]:.3f}")
OUT["KA5b"] = bool(abs(OUT["S"]["true masses, no scatter"][0]) <= .005); print("KA5b (mock without scatter returns 0 within 0.005):", "PASS" if OUT["KA5b"] else "FAIL"); json.dump(OUT, open(os.path.join(HERE, "mock.json"), "w"), indent=1)
