#!/usr/bin/env python3
"""CGS1B step 2: what each model says the slope is, at the companions' own places. No companion speed enters.
The true star mass behind a listed one: mean and spread from the slope and bend of the sample's own density in the plane of stars and gas (Tweedie's formula), error 0.12 dex.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json; sys.dont_write_bytecode = True
import numpy as np, cgs1b_lib as L
from scipy.ndimage import gaussian_filter
sys.path.insert(0, os.path.join(L.REPO, "closure_2026_12_22", "DSC1_disc_ladder_fair_halos")); import dsc1 as DS
TAB = {k: DS.TAB[k] for k in ("lensing", "moster", "behroozi")}; GH = np.polynomial.hermite_e.hermegauss(7); GH = (GH[0], GH[1] / GH[1].sum())
def density(h, bw=.10, st=.02):
    """ln density of hosts over listed star mass and gas mass, smoothed"""
    es, eg = np.arange(6.5, 12.6, st), np.arange(7.5, 11.6, st); N = np.histogram2d(h["msS"], h["lgas"], [es, eg])[0]; return es, eg, N, bw / st, st
def truth(h, D, err):
    es, eg, N, b, st = D; P = gaussian_filter(N, b) + 1e-6; n = len(h["mb"])
    i = np.clip(((h["msS"] - es[0]) / st).astype(int), 5, len(es) - 7); j = np.clip(((h["lgas"] - eg[0]) / st).astype(int), 0, len(eg) - 2); l = np.log(P); q = int(round(.1 / st)); a, m, c = l[np.clip(i - q, 0, len(es) - 2), j], l[i, j], l[np.clip(i + q, 0, len(es) - 2), j]
    d1 = (c - a) / .2; d2 = (c + a - 2 * m) / .01; mean = err ** 2 * np.clip(d1, -12, 12); var = err ** 2 + err ** 4 * np.clip(d2, -40, 20); return mean, np.sqrt(np.clip(var, (.3 * err) ** 2, (1.4 * err) ** 2))
def model_s2(name, ms, lg, R, foot, dm=0., sm=0., sg=0., scatter=0.):
    ms, lg = ms + sm, lg + sg; mb = np.log10(10 ** ms + 10 ** lg)
    if name == "law": return L.law_s(mb, R, foot) ** 2
    if name == "bary":       # halo set by ORDINARY mass: the star mass usual at that ordinary mass, then Moster
        u = mb - np.log10(1 + 10 ** L.mid(mb)); return L.halo_s(mb, np.interp(u, *TAB["moster"]) + dm, R) ** 2
    return L.halo_s(mb, np.interp(ms, *TAB[name]) + dm, R) ** 2
def width(name, h, i, R, foot, T, **kw):
    """root of the mean speed squared over the true star masses this host can have"""
    m, s = T; o = 0.
    for x, w in zip(*GH): o = o + w * model_s2(name, h["msS"][i] + m[i] + s[i] * x, h["lgas"][i], R, foot, **kw)
    return np.sqrt(o)
MODELS = ("law", "lensing", "moster", "behroozi", "bary")
def table(h, c, foot, D, err=.12, w=None, models=MODELS, **kw):
    T = truth(h, D, err) if err > 0 else (np.zeros(len(h["mb"])), np.zeros(len(h["mb"]))); return {m: L.inner(h, c["h"], c["R"], np.log10(width(m, h, c["h"], c["R"], foot, T, **kw)), w=w) for m in models}
if __name__ == "__main__":
    out = []; say = lambda *a: (print(*a), out.append(" ".join(map(str, a)))); h, c = L.hosts(say); p, _ = L.hosts(lo=7.5, hi=12.5); D = density(p); T = truth(h, D, .12); i = c["h"]; J = {}
    say("mean shift of the true star mass, by x of host:", [(q, round(float(T[0][(h['x'] > q) & (h['x'] < q + .3)].mean()), 3)) for q in (-1.2, -.9, -.6, -.3, 0, .3, .6)], "spread", np.median(T[1]).round(3))
    say("slope of log s0 on x inside mass steps:", {f: round(L.inner(h, i, c["R"], np.log10(L.law_s(h["mb"][i], c["R"], f))), 4) for f in L.A0}); say("median forecast width, km/s:", {m: float(np.median(width(m, h, i, c["R"], "canonical", T)).round(0)) for m in MODELS})
    for f in L.A0:
        B = table(h, c, f, D); say(f, "true slopes:", {k: round(v, 4) for k, v in B.items()}); say("   read (0.91 t + 0.012):", {k: round(.91 * v + .012, 4) for k, v in B.items()}); J[f] = dict(base=B); say("   no star-mass error:", {k: round(v, 4) for k, v in table(h, c, f, D, 0.).items()}); E = {k: [] for k in B}
        for lab, q in (("err 0.08", dict(err=.08)), ("err 0.16", dict(err=.16)), ("star scale +0.10", dict(sm=.10)), ("star scale -0.10", dict(sm=-.10)), ("gas scale +0.06", dict(sg=.06)), ("gas scale -0.06", dict(sg=-.06)), ("halo mass +0.10", dict(dm=.10)), ("smoother density", dict(D2=.16)), ("sharper density", dict(D2=.07))):
            D2 = density(p, q.pop("D2")) if "D2" in q else D; V = table(h, c, f, D2, **q); say(f"   {lab:18s}", {k: round(v - B[k], 4) for k, v in V.items()}); [E[k].append((lab, v - B[k])) for k, v in V.items()]
        e = {k: float(np.sqrt(sum(max(abs(d) for l, d in v if l.startswith(g)) ** 2 for g in ("err", "star", "gas", "halo") ) + max(abs(d) for l, d in v if "density" in l) ** 2)) for k, v in E.items()}; J[f]["err"] = {k: float(np.hypot(np.hypot(.91 * v, .006), .005)) for k, v in e.items()}; say("   forecast error (true)", {k: round(v, 4) for k, v in e.items()}, "after the reading", {k: round(v, 4) for k, v in J[f]["err"].items()})
    json.dump(J, open(os.path.join(L.HERE, "cgs1b_forecast.json"), "w"), indent=1); open(os.path.join(L.HERE, "cgs1b_forecast.out"), "w").write("\n".join(out) + "\nInformation only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.\n")
