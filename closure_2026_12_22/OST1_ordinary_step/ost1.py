#!/usr/bin/env python3
"""OST1: do other galaxies step against form B's law as the Milky Way does near 12 kpc? Rules: FROZEN_CRITERIA.md.
  python3 -B ost1.py known   made-up samples and known answers (prints no step of a real galaxy)
  python3 -B ost1.py run     the steps, the variants, the mistakes on purpose
  python3 -B ost1.py refit   OMW1's combined fit with other galaxies' spread
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
import sys, json, math; sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import minimize, brentq
from scipy.stats import norm
HERE = os.path.dirname(os.path.abspath(__file__)); LANES = os.path.dirname(HERE); REPO = os.path.dirname(LANES); DATA = os.path.join(REPO, "real_research", "data")
sys.path.insert(0, os.path.join(LANES, "RNG1_is_there_a_ring")); sys.path.insert(0, os.path.join(LANES, "OMW1_one_field_for_the_milky_way"))
import omw1 as O, rng1 as X
FT = ("canonical", "alt"); A0 = O.A0; LN10 = math.log(10.0); SOFT = 0.04; XMW = 11.5; RD_MW = XMW / 4.5
SI, SO = (0.72, 0.93), (1.07, 1.52)
def save(R, say, name): json.dump(R, open(os.path.join(HERE, name + ".json"), "w"), indent=1, default=float); open(os.path.join(HERE, name + ".out"), "w").write("\n".join(say.L) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
def law(V2, R, a0): return V2 * O.nu(V2 / R / a0)          # V^2 of the law from the ordinary matter's V^2

def table():
    T = {}
    for l in open(os.path.join(DATA, "SPARC_Lelli2016c.mrt")):
        q = l.split(); f = os.path.join(DATA, "sparc_data", q[0] + "_rotmod.dat") if q else ""
        if len(q) < 18 or not os.path.exists(f): continue
        d = np.loadtxt(f, ndmin=2); d = d[(d[:, 1] > 0) & (d[:, 0] > 0)]; D, eD, inc, ei = float(q[2]), float(q[3]), float(q[5]), float(q[6])
        T[q[0]] = dict(name=q[0], Rd=float(q[11]), Vf=float(q[15]), Q=int(q[17]), inc=inc, r=d[:, 0], V=d[:, 1], eV=d[:, 2], st=0.5 * d[:, 4] * abs(d[:, 4]) + 0.7 * d[:, 5] * abs(d[:, 5]), gs=d[:, 3] * abs(d[:, 3]),
                       sq=math.hypot(math.radians(ei) / math.tan(math.radians(inc)) if inc < 89.9 else 0.0, 0.4 * eD / D), ss=0.11 * LN10)
    return T
def milky(rmv=None):
    R, V = O.D1["R"], O.D1["V"]; C = O.D1["C0"]; r = R
    st = X._c["thin"].v2(r) + X._c["thick"].v2(r) + O.G * X.MB * r / (r + X.AB) ** 2; gs = X._c["HI"].v2(r) + X._c["H2"].v2(r)
    return dict(name="Milky Way", Rd=RD_MW, r=R, V=V, eV=np.sqrt(np.diag(C)), Cl=C / np.outer(V, V), st=st, gs=gs, sq=0.0, ss=math.log(1 + O.ES), rmv=rmv)
def lnmod(g, s, a0, smooth=False):
    if g.get("rmv"): return 0.5 * np.log(O.plane(O.law_sph(g["rmv"], s, a0 / A0[g["rmv"]], r6=False), g["r"], s))
    b = s * g["st"] + g["gs"]; b = np.where(b > 0, b, np.nan); r = g["r"]
    if smooth: k = (r >= g["Rd"]) & np.isfinite(b); b = r * np.exp(np.polyval(np.polyfit(np.log(r[k]), np.log(b[k] / r[k]), 2), np.log(r)))
    return 0.5 * np.log(law(b, r, a0))
def step(g, a0, X0, fit=True, smooth=False, shared=False, extra=None):
    """S, its error, and the fitted star factor. extra: planted misfit in ln V (function of r / X0)"""
    x = g["r"] / X0; u = (x >= SI[0]) & (x <= SO[1]); a = (x >= SI[0]) & (x <= SI[1]); b = (x >= SO[0]) & (x <= SO[1])
    if a.sum() < 2 or b.sum() < 2: return None
    y = np.log(g["V"]) + (extra(x) if extra is not None else 0.0); el = g["eV"] / g["V"]; w = 1 / (el ** 2 + SOFT ** 2); m1 = lnmod(g, 1.0, a0, smooth)
    if not np.all(np.isfinite(m1[u])): return None
    s = 1.0
    if fit:
        def c(ls):
            e = (y - lnmod(g, math.exp(ls), a0, smooth))[u]
            if not np.all(np.isfinite(e)): return 1e6
            W = w[u]; q = (W * e).sum() / (W.sum() + 1 / g["sq"] ** 2) if g["sq"] > 0 else 0.0; return float((W * (e - q) ** 2).sum() + (ls / g["ss"]) ** 2 + ((q / g["sq"]) ** 2 if g["sq"] > 0 else 0.0))
        L = np.linspace(-3 * g["ss"], 3 * g["ss"], 25); k = int(np.argmin([c(l) for l in L])); q = minimize(lambda p: c(p[0]), [L[k]], method="Nelder-Mead", options=dict(initial_simplex=[[L[k]], [L[k] + 0.02]], xatol=1e-4, fatol=1e-5)); s = math.exp(q.x[0])
    e = y - lnmod(g, s, a0, smooth); S = float(e[b].mean() - e[a].mean()); v = b / b.sum() - a / a.sum()
    if "Cl" in g: err = math.sqrt(v @ g["Cl"] @ v)
    elif shared: err = math.hypot(el[a].mean(), el[b].mean())
    else: err = math.sqrt((v ** 2 * el ** 2).sum())
    return S, err, s
def spread(S, E):
    """highest likelihood mu, sigma and their errors"""
    def L(p): v = p[1] ** 2 + E ** 2; return 0.5 * float((np.log(v) + (S - p[0]) ** 2 / v).sum())
    sg = np.linspace(0.0, 0.4, 401); best = []
    for t in sg: v = t * t + E ** 2; mu = (S / v).sum() / (1 / v).sum(); best.append((L((mu, t)), mu, t))
    l0, mu, t = min(best); ok = [b[2] for b in best if b[0] <= l0 + 0.5]; return mu, t, 1 / math.sqrt((1 / (t * t + E ** 2)).sum()), (min(ok), max(ok))
def keep(T, vf=80.0, Q=2, inc=(30.0, 90.0)): return [g for g in T.values() if g["Q"] <= Q and inc[0] <= g["inc"] <= inc[1] and g["Vf"] >= vf]
def place(g, a0, how):
    if how != "pull": return how * g["Rd"]
    mw = milky(); i = np.argsort(mw["r"]); t = float(np.interp(XMW, mw["r"][i], ((mw["st"] + mw["gs"]) / mw["r"])[i])); b = (g["st"] + g["gs"]) / g["r"]; k = np.where((b[:-1] >= t) & (b[1:] < t))[0]
    if len(k) == 0: return None   # (above: the rings are listed by kind of star, not in order)
    k = k[-1]; return float(np.exp(np.interp(math.log(t), [math.log(b[k + 1]), math.log(b[k])], [math.log(g["r"][k + 1]), math.log(g["r"][k])])))
def sample(gs, a0, how=4.5, **kw):
    o = []
    for g in gs:
        x = place(g, a0, how); q = step(g, a0, x, **kw) if x else None
        if q: o.append((g["name"],) + q)
    return o
def word(p): return "ORDINARY" if p >= 0.05 else "UNUSUAL" if p >= 0.0027 else "UNSEEN"
def grade(o, mw, noerr=False, add=0.0):
    S = np.array([q[1] for q in o]); E = np.array([q[2] for q in o]); mu, sg, em, rg = spread(S, 0 * E + (1e-6 if noerr else 0) + (0 if noerr else 1) * E); z = (mw[0] - mu) / math.sqrt(sg ** 2 + mw[1] ** 2 + em ** 2 + add ** 2); p = 2 * norm.sf(abs(z)); k = E <= 0.03
    pr = (1 + int((abs(S[k] - mu) >= abs(mw[0] - mu)).sum())) / (1 + int(k.sum())); zm = abs(mu) / em
    return dict(n=len(S), mu=mu, e_mu=em, sigma=sg, sigma_range=rg, S_mw=mw[0], e_mw=mw[1], star_mw=mw[2], z=z, p=p, word=word(p), p_raw=pr, n_raw=int(k.sum()), contested=(p >= 0.05) != (pr >= 0.05), tilt="LEVEL" if zm <= 2 else "LEANS" if zm <= 3 else "TILTED", rms=float(np.std(S)), median=float(np.median(S)))
def line(g): return (f"{g['word']}{' CONTESTED' if g['contested'] else ''}: p {g['p']:.3f}, p_raw {g['p_raw']:.3f} ({g['n_raw']}); Milky Way {g['S_mw']:+.4f} +- {g['e_mw']:.4f} (star mass x{g['star_mw']:.2f}); {g['n']} galaxies: middle {g['mu']:+.4f} +- {g['e_mu']:.4f} {g['tilt']}, "
                     f"width {g['sigma']:.3f} ({g['sigma_range'][0]:.3f} to {g['sigma_range'][1]:.3f}), raw rms {g['rms']:.3f}")

# ---- size and length of the misfits along a curve (section 5)
def gp_parts(gs, a0):
    P = []
    for g in gs:
        k = g["r"] >= 2.5 * g["Rd"]; m = lnmod(g, 1.0, a0); d = (lnmod(g, 1.02, a0) - lnmod(g, 1 / 1.02, a0)) / (2 * math.log(1.02)); k &= np.isfinite(m) & np.isfinite(d)
        if k.sum() < 4: continue
        x = np.log(g["r"][k]); P.append((np.log(g["V"][k]) - m[k], np.abs(x[:, None] - x[None]), np.diag((g["eV"][k] / g["V"][k]) ** 2) + g["sq"] ** 2 + g["ss"] ** 2 * np.outer(d[k], d[k])))
    return P
def gp_like(p, P):
    sg, la = math.exp(p[0]), math.exp(p[1]); t = 0.0
    if not (1e-4 < sg < 1 and 0.01 < la < 20): return 1e9
    for y, D, N in P:
        c = np.linalg.cholesky(N + sg * sg * np.exp(-D / la) + 1e-8 * np.eye(len(y))); z = np.linalg.solve(c, y); t += float(0.5 * z @ z + np.log(np.diag(c)).sum())
    return t
def gp_fit(P):
    b = min((minimize(gp_like, x0, args=(P,), method="Nelder-Mead", options=dict(xatol=1e-3, fatol=1e-3)) for x0 in ([math.log(0.05), math.log(0.5)], [math.log(0.03), math.log(0.15)])), key=lambda q: q.fun); h = 0.05; H = np.zeros((2, 2)); f = lambda a, c: gp_like([b.x[0] + a, b.x[1] + c], P)
    H[0, 0] = (f(h, 0) + f(-h, 0) - 2 * b.fun) / h ** 2; H[1, 1] = (f(0, h) + f(0, -h) - 2 * b.fun) / h ** 2; H[0, 1] = H[1, 0] = (f(h, h) - f(h, -h) - f(-h, h) + f(-h, -h)) / (4 * h * h)
    e = np.sqrt(np.abs(np.diag(np.linalg.inv(H)))); return math.exp(b.x[0]), math.exp(b.x[1]), float(e[0]), float(e[1])

def known():
    say, R = O.Out(), {}; T = table(); G = keep(T); rng = np.random.default_rng(12); say("OST1 known answers (made-up speeds with the real galaxies' places, matter and errors; no real step is printed)")
    a0 = A0["canonical"]
    def made(sig):
        out = []
        for g in G:
            h = dict(g); s = math.exp(rng.normal(0, g["ss"])); j = rng.normal(0, sig); x = g["r"] / (4.5 * g["Rd"]); m = lnmod(g, s, a0)
            if not np.all(np.isfinite(m[(x >= SI[0]) & (x <= SO[1])])): continue
            h["V"] = np.exp(np.nan_to_num(m) + rng.normal(0, g["sq"]) + np.where(x > 1, j, 0.0)); h["V"] = h["V"] + rng.normal(0, 1, len(h["V"])) * g["eV"] * h["V"] / g["V"]; h["eV"] = g["eV"] * h["V"] / g["V"]; h["V"] = np.maximum(h["V"], 1.0); out.append(h)
        return out
    n = int(os.environ.get("OST1_N", "200")); A, B = [], []
    for i in range(n):
        for sig, L in ((0.04, A), (0.0, B)): q = sample(made(sig), a0); L.append(spread(np.array([t[1] for t in q]), np.array([t[2] for t in q]))[:3])
    A, B = np.array(A), np.array(B); pull = A[:, 0] / A[:, 2]
    R["K1"] = dict(n=n, galaxies=len(q), sigma=A[:, 1].mean(), sd=A[:, 1].std(), mu=A[:, 0].mean(), mu_pull_rms=float(np.sqrt((pull ** 2).mean())), ok=bool(abs(A[:, 1].mean() / 0.04 - 1) <= 0.10 and abs(A[:, 0].mean()) <= 0.5 * A[:, 2].mean() and 0.8 <= np.sqrt((pull ** 2).mean()) <= 1.2)); R["K2"] = dict(median=float(np.median(B[:, 1])), ok=bool(np.median(B[:, 1]) <= 0.012))
    say(f"  K1 {'PASS' if R['K1']['ok'] else 'FAIL'}: planted width 0.040, found {A[:, 1].mean():.4f} (single samples +- {A[:, 1].std():.4f}); middle {A[:, 0].mean():+.4f} for 0, its claimed error right to a factor {R['K1']['mu_pull_rms']:.2f}; {len(q)} galaxies, {n} samples\n  K2 {'PASS' if R['K2']['ok'] else 'FAIL'}: planted width 0, middle value found {np.median(B[:, 1]):.4f}")
    y = []
    for g in T.values():
        if g["Q"] <= 2 and g["inc"] >= 30: b = g["st"] + g["gs"]; k = (b > 0) & (g["eV"] / g["V"] <= 0.1); y += list(2 * (np.log10(g["V"][k]) - 0.5 * np.log10(law(b[k], g["r"][k], 1.2e-10 * O.UNIT))))
    R["K3"] = dict(points=len(y), rms=float(np.std(y)), middle=float(np.median(y)), ok=bool(0.11 <= np.std(y) <= 0.15)); say(f"  K3 {'PASS' if R['K3']['ok'] else 'FAIL'}: scatter of the whole relation {np.std(y):.3f} dex over {len(y)} points (middle {np.median(y):+.3f})")
    names = {t[0] for t in q}; P = gp_parts([h for h in G if h["name"] in names], a0); Z = []
    for i in range(30):
        Q = [(np.linalg.cholesky(N + 0.05 ** 2 * np.exp(-D / 0.5) + 1e-8 * np.eye(len(y0))) @ rng.normal(size=len(y0)), D, N) for y0, D, N in P]; a, b, ea, eb = gp_fit(Q); Z.append((math.log(a / 0.05) / ea, math.log(b / 0.5) / eb, a, b))
    Z = np.array(Z); R["K4"] = dict(galaxies=len(P), pull=[float(Z[:, 0].mean()), float(Z[:, 1].mean())], middle=[float(np.median(Z[:, 2])), float(np.median(Z[:, 3]))], ok=bool(np.all(np.abs(Z[:, :2].mean(0)) <= 2))); say(f"  K4 {'PASS' if R['K4']['ok'] else 'FAIL'}: planted size 0.05 and length 0.5, found (middle of 30) {np.median(Z[:, 2]):.3f} and {np.median(Z[:, 3]):.2f}; mean miss {Z[:, 0].mean():+.2f} and {Z[:, 1].mean():+.2f} errors; {len(P)} galaxies")
    for ft in FT: g = milky(); i = np.argsort(g["r"]); q = np.array([8.5, 11.5, 17.4]); v = [np.interp(q, g["r"][i], np.exp(lnmod(h, 1.0, A0[ft]))[i]).round(1) for h in (g, milky(ft))]; say(f"  the law's curve for the Milky Way [{ft}] at 8.5, 11.5, 17.4 kpc: {v[0]} km/s, with RM-v {v[1]}")
    save(R, say, "ost1_known")

def anywhere(g, a0):
    lo, b = 2.5 * g["Rd"], None
    if g["name"] == "Milky Way": lo = 9.0
    for x in np.geomspace(lo, max(lo * 1.01, g["r"].max() / 1.07), 25):
        q = step(g, a0, x)
        if q and q[1] <= 0.03 and (b is None or abs(q[0]) > abs(b[0])): b = (q[0], x)
    return b
def nfw_step(g):
    x = g["r"] / (4.5 * g["Rd"]); a = (x >= SI[0]) & (x <= SI[1]); b = (x >= SO[0]) & (x <= SO[1]); y = np.log(g["V"]); el = g["eV"] / g["V"]; w = 1 / (el ** 2 + SOFT ** 2)
    if a.sum() < 2 or b.sum() < 2: return None
    H0 = 0.06777; rc = 3 * H0 ** 2 / (8 * math.pi * O.G); f = lambda t: np.log1p(t) - t / (1 + t)
    def e(p):
        M, c = 10 ** p[1], 10 ** p[2]; r2 = (3 * M / (800 * math.pi * rc)) ** (1 / 3); V2 = math.exp(p[0]) * g["st"] + g["gs"] + O.G * M * f(g["r"] * c / r2) / f(c) / g["r"]; return y - 0.5 * np.log(np.maximum(V2, 1.0)) - p[3]
    def c2(p):
        if not (9 < p[1] < 14 and 0 < p[2] < 2): return 1e6
        return float((w * e(p) ** 2).sum() + (p[0] / g["ss"]) ** 2 + (p[3] / max(g["sq"], 1e-3)) ** 2)
    q = min((minimize(c2, x0, method="Nelder-Mead", options=dict(xatol=1e-3, fatol=1e-3, maxiter=3000)) for x0 in ([0, 11.5, 1.0, 0], [0, 12.0, 0.8, 0], [-0.2, 11.0, 1.2, 0])), key=lambda t: t.fun); z = e(q.x); v = b / b.sum() - a / a.sum(); return float(z[b].mean() - z[a].mean()), math.sqrt((v ** 2 * el ** 2).sum()), math.exp(q.x[0])

def run():
    K = json.load(open(os.path.join(HERE, "ost1_known.json"))); say, R = O.Out(), {}
    if not (K["K1"]["ok"] and K["K3"]["ok"]): say("K1 or K3 failed: no word"); return
    T = table(); G = keep(T); mw = milky(); say("OST1: steps against form B's law at 4.5 disc lengths, other galaxies and the Milky Way")
    for ft in FT:
        a0 = A0[ft]; m = step(mw, a0, XMW); o = sample(G, a0); g = grade(o, m); say(f"\n[{ft}] MAIN {line(g)}"); r = R[ft] = dict(main=g, galaxies=[dict(name=q[0], S=q[1], err=q[2], star=q[3]) for q in sorted(o, key=lambda q: q[1])]); V = r["variants"] = {}
        for k, t, (oo, mm, kw) in (("v1", "star masses not fitted", (sample(G, a0, fit=False), step(mw, a0, XMW, fit=False), {})), ("v2", "4.0 disc lengths", (sample(G, a0, 4.0), m, {})), ("v3", "5.0 disc lengths", (sample(G, a0, 5.0), m, {})),
                ("v4", "flat speed 150 or more", (sample(keep(T, 150.0), a0), m, {})), ("v5", "errors shared inside a window", (sample(G, a0, shared=True), m, {})), ("v6", "no errors subtracted", (o, m, dict(noerr=True))), ("v7", "quality 1", (sample(keep(T, Q=1), a0), m, {})),
                ("v8", "inclination 40 to 80", (sample(keep(T, inc=(40.0, 80.0)), a0), m, {})), ("v9", "ordinary matter smoothed", (sample(G, a0, smooth=True), m, {})), ("v10", "same pull as ours at 11.5 kpc", (sample(G, a0, "pull"), m, {})), ("v11", "Milky Way read with RM-v", (o, step(milky(ft), a0, XMW), {}))):
            V[k] = grade(oo, mm, **kw); say(f"  {k:3s} {t:30s} {line(V[k])}")
        mv = sorted(k for k in V if V[k]["word"] != g["word"]); r["word"] = g["word"] + (" CONTESTED" if g["contested"] else "") + (" FRAGILE" if mv else ""); r["moved_by"] = mv; say(f"  WORD [{ft}]: {r['word']}" + (f" (moved by {', '.join(mv)})" if mv else "") + f"; the law's own tilt: {g['tilt']}")
        w = anywhere(mw, a0); al = [(h["name"], anywhere(h, a0)) for h in G]; al = [(n, q) for n, q in al if q]; k = sum(abs(q[0]) >= abs(w[0]) for _, q in al); r["anywhere"] = dict(mw=w, n=len(al), larger=k, median=float(np.median([abs(q[0]) for _, q in al]))); say(f"  largest step at any place: Milky Way {w[0]:+.3f} at {w[1]:.1f} kpc; {k} of {len(al)} galaxies have one at least as large (middle size {r['anywhere']['median']:.3f})")
        ex = grade(o, m, add=0.036); r["one_line_of_sight"] = ex; say(f"  with 3.6 per cent for a single line of sight added: p {ex['p']:.3f}")
        big = sample(G, 4 * a0); g4 = grade(big, m); r["M1"] = dict(mu=g4["mu"], bites=bool(abs(g4["mu"] - g["mu"]) > 3 * g["e_mu"])); m2 = step(mw, a0, XMW, extra=lambda x: np.where(x > 1, 0.15, 0.0)); g2 = grade(o, m2); r["M2"] = dict(p=g2["p"], word=g2["word"], bites=g2["word"] != "ORDINARY")
        globals().update(SI=SO, SO=SI); 
        try: fl = [step_swapped(mw, a0, XMW)] ; so = [(h["name"],) + q for h in G for q in [step_swapped(h, a0, 4.5 * h["Rd"])] if q]
        finally: globals().update(SI=(0.72, 0.93), SO=(1.07, 1.52))
        g3 = grade(so, fl[0]); r["M3"] = dict(S=fl[0][0], p=g3["p"], bites=bool(fl[0][0] * m[0] < 0 and abs(g3["p"] - g["p"]) < 0.02)); say(f"  mistakes: M1 a0 x 4 moves the middle to {g4['mu']:+.3f} ({'BITES' if r['M1']['bites'] else 'does not bite'}); M2 planted step of 0.15 reads {g2['word']}, p {g2['p']:.4f} ({'BITES' if r['M2']['bites'] else 'does not bite'}); M3 windows exchanged S {fl[0][0]:+.4f}, p {g3['p']:.3f} ({'as it should' if r['M3']['bites'] else 'WRONG'})")
    n = [(h["name"],) + q for h in G for q in [nfw_step(h)] if q]; q = json.load(open(os.path.join(LANES, "OMW1_one_field_for_the_milky_way", "omw1_fit.json")))["NFW2"]; e = np.log(mw["V"]) - 0.5 * np.log(O.plane(O.nfw_sph(q["s"], q["lM"], q["lc"]), mw["r"], q["s"])); x = mw["r"] / XMW; v = ((x >= SO[0]) & (x <= SO[1])) * 1.0; u = ((x >= SI[0]) & (x <= SI[1])) * 1.0; v = v / v.sum() - u / u.sum()
    g = grade(n, (float(v @ e), math.sqrt(v @ mw["Cl"] @ v), q["s"])); R["halo"] = g; say(f"\nagainst an ordinary halo with two free numbers per galaxy (printed only): {line(g)}"); save(R, say, "ost1")
def step_swapped(g, a0, X0):
    lo, hi = SO[0], SI[1]; x = g["r"] / X0; q = None; a, b = SI, SO; globals().update(SI=(0.72, 0.93), SO=(1.07, 1.52))
    try: q = step(g, a0, X0)
    finally: globals().update(SI=a, SO=b)
    if q is None: return None
    s = q[2]; e = np.log(g["V"]) - lnmod(g, s, a0); w = ((x >= SO[0]) & (x <= SO[1])) * 1.0; u = ((x >= SI[0]) & (x <= SI[1])) * 1.0; return float((w * e)[w > 0].mean() - (u * e)[u > 0].mean()), q[1], s

def refit():
    say, R = O.Out(), {}; O.sag_load(); q = json.load(open(os.path.join(O.HERE, "omw1_fit.json"))); tau = q["errors"]["tau"]; G = keep(table()); say("OST1: OMW1's combined fit with other galaxies' spread on the disc rows (its frozen words do not change)")
    old = O.rows; R19 = np.concatenate([O.D1["R"], [20.0, 20.0]]); V19 = np.concatenate([O.D1["V"], [O.DISC["D2"][1], O.DISC["D3"][1]]]); N0 = np.zeros((19, 19)); N0[:17, :17] = O.D1["C0"]; N0[17, 17] = O.DISC["D2"][2] ** 2; N0[18, 18] = O.DISC["D3"][2] ** 2; N0 = N0 / np.outer(V19, V19); Dl = np.abs(np.log(R19)[:, None] - np.log(R19)[None])
    def use(sg, la):
        iC = np.linalg.inv(N0 + sg * sg * np.exp(-Dl / la))
        def rows(V2, s, use=O.ALL, tau=0.0, A=0.0, b=0.0, over={}, pd=None, parts=False, zone=None):
            c, P = old(V2, s, tuple(k for k in use if k not in ("D1", "D2", "D3")), tau, A, b, over, pd, True); d = np.log(V19) - 0.5 * np.log(O.plane(V2, R19, s)) - A - b * np.log(R19 / 30.0); P["D1"] = float(d @ iC @ d); c = sum(P.values()); return (c, P) if parts else c
        O.rows = rows
    for ft in FT:
        names = {t[0] for t in sample(G, A0[ft])}; w = gp_fit(gp_parts(G, A0[ft])); P = gp_parts([h for h in G if h["name"] in names], A0[ft]); sg, la, es, el = gp_fit(P); R.setdefault("wider", {})[ft] = w; say(f"\n[{ft}] (all galaxies of the same cuts with four points out there: size {w[0]:.4f}, length {w[1]:.2f}; printed only)"); say(f"[{ft}] misfits along other galaxies' curves beyond 2.5 disc lengths ({len(P)} galaxies): size {sg:.4f} (+- {100 * es:.0f} per cent), length {la:.2f} in ln r (+- {100 * el:.0f} per cent)"); R[ft] = dict(size=sg, length=la, e_size=es, e_length=el, galaxies=len(P))
        for lab, a, b in (("as found", sg, la), ("size one error smaller", sg * math.exp(-es), la), ("half the size", 0.5 * sg, la)):
            use(a, b); nq, nc = O.fit_nfw(tau)[:2]; g = O.grade(ft, tau, rival=nc); R[ft][lab] = dict(g, rival_chi2=nc); say(f"  {lab:22s} {g['word']}: chi^2 {g['chi2']:.1f} for {g['n']} (p {g['p']:.2g}, {g['overall']}), star mass x{g['star']:.2f}; level {100 * (math.exp(g['A']) - 1):+.1f} per cent, {g['zA']:+.1f} errors {g['level']}; shape {g['b']:+.3f}, {g['zb']:+.1f} errors {g['shape']}; ordinary halo {nc:.1f}, form B {g['rival']} ({g['against_rival']:+.1f})")
    O.rows = old; save(R, say, "ost1_refit")
if __name__ == "__main__": dict(known=known, run=run, refit=refit)[sys.argv[1]]()
