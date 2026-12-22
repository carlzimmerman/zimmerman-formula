#!/usr/bin/env python3
"""RIP1: do the ripples of the visible matter show up in the EXTRA pull, or only in the matter's own pull?
  python3 -B rip1.py power   made-up speeds on the real galaxies' matter, places and errors (no real speed is used)
  python3 -B rip1.py rehearse local|smooth DAMPING   the whole run on made-up speeds
  python3 -B rip1.py run     the measurement (refuses unless FROZEN_CRITERIA.md is committed)
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed.

Every galaxy: ln V = q (ripples of the smooth-cloud curve) + q t (what the local law adds to them) + a parabola in ln r + noise.
  local law     V^2 = R g, g^2/(a0+g) = g_N at every place: extra pull C = law - ordinary matter, with all its ripples: t = 1
  smooth cloud  the same extra pull with ln C replaced by its own parabola in ln r: t = 0. The parabola in ln V, free for every galaxy, takes out all smooth differences between laws and halos.
q is the damping both share (blur, streaming, lamps that are not mass)."""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
import sys, json, math, pickle, csv, subprocess; sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import minimize
np.seterr(all="ignore"); HERE = os.path.dirname(os.path.abspath(__file__)); LANES = os.path.dirname(HERE); REPO = os.path.dirname(LANES); S41 = os.path.join(REPO, "closure_2026_12_21", "SHO_shutoff_swing", "SHO41_probes")
DATA = os.path.join(REPO, "real_research", "data"); UNIT = 3.0856775814913673e19 / 1e6; A0 = dict(canonical=9.36e-11 * UNIT, alt=1.13e-10 * UNIT); G = 4.30091e-6; LN10 = math.log(10.0); NU = 7.0
def law(b, r, a0): return 0.5 * (b + np.sqrt(b * b + 4 * a0 * r * b))      # V^2 of the law from the matter's V^2 = b
class Opt:   # everything a variant may change
    def __init__(s, **k): s.xmin, s.deg, s.ups, s.sst, s.sgas, s.nmin = 0.5, 2, 1.0, 0.11, 0.10, 6; s.__dict__.update(k)

def sparc():
    T = []
    for l in open(os.path.join(DATA, "SPARC_Lelli2016c.mrt")):
        q = l.split(); f = os.path.join(DATA, "sparc_data", q[0] + "_rotmod.dat") if q else ""
        if len(q) < 18 or not os.path.exists(f): continue
        d = np.loadtxt(f, ndmin=2); d = d[(d[:, 1] > 0) & (d[:, 0] > 0)]; Rd, inc, Q = float(q[11]), float(q[5]), int(q[17])
        if Q > 2 or inc < 30: continue
        T.append(dict(n=q[0], set="SPARC", x=d[:, 0] / Rd, r=d[:, 0], V=d[:, 1], e=d[:, 2] / d[:, 1], st=0.5 * d[:, 4] * abs(d[:, 4]) + 0.7 * d[:, 5] * abs(d[:, 5]), gs=d[:, 3] * abs(d[:, 3]), sg=None, B=None))
    return T
def probes():
    sys.path.insert(0, S41); import p41_fit as F
    X = {x["n"]: x for x in pickle.load(open(os.path.join(S41, "cache", "sample.pkl"), "rb"))}; C = pickle.load(open(os.path.join(S41, "cache", "curves.pkl"), "rb")); M = {r["name"]: r for r in csv.DictReader(open(os.path.join(S41, "SAMPLE.tsv")), delimiter="\t")}; T = []
    for n, c in C.items():
        x, m = X[n], M[n]; z = np.load(os.path.join(S41, "cache", "fields", n.replace("/", "_") + ".npz")); R = F.XE * float(z["rd"]); h = max(2.0 / x["Rd"], 0.25); k = (c["x"] < 5.8) & (c["x"] > 0.3); k &= (c["x"] >= 2) | (x["inc"] <= 70)
        if k.sum() < 5: continue
        B = F.blur(x, c["as_"][k], F.FWHM); u = np.linspace(-0.4, 0.4, 5) * h; B = sum(F.blur(x, np.clip(c["as_"][k] + v * x["Rd"], 0.3 * x["Rd"], 5.85 * x["Rd"]), F.FWHM) for v in u) / 5
        T.append(dict(n=n, set="PROBES", x=c["x"][k], r=c["R"][k], V=c["V"][k], e=c["e"][k] / np.maximum(c["V"][k], 1.0), st=0.5 * z["gs"] * R, gs=z["gg"] * R, ms=0.5 * z["ms"], mg=z["mg"], rg=R, xg=F.XE, B=B, sg=0.12 if m["HI_measured"] == "True" else 0.27, group=m["group"]))
    return T
def curves(g, a0, o, s=1.0, f=1.0, cloud="law"):
    """ln V at the measured places: with the smooth cloud, and what the rippled cloud adds"""
    grid = g["B"] is not None; r = g["rg"] if grid else g["r"]; b = o.ups * s * g["st"] + f * g["gs"]; b = np.maximum(b, 1e-3 * np.nanmax(b)); xx = g["xg"] if grid else g["x"]
    if cloud == "law": C = law(b, r, a0) - b
    else: m = G * (o.ups * s * g["ms"] + f * g["mg"]) / r; C = law(m, r, a0) - m
    top = min(max(g["x"].max(), 2.0), 5.9) if grid else 99; k = (xx >= o.xmin * 0.9) & (xx <= top * 1.02); P = np.polyfit(np.log(r[k]), np.log(C[k]), o.deg); lc = np.polyval(P, np.log(r)); Cs = np.where(k, np.exp(lc), C)
    A, Z = np.sqrt(b + C), np.sqrt(b + Cs)
    if grid: A, Z = g["B"] @ A, g["B"] @ Z
    return np.log(Z), np.log(A) - np.log(Z)
def prepare(T, a0, o, cloud="law"):
    P = []
    for g in T:
        k = g["x"] >= o.xmin
        if k.sum() < o.nmin: continue
        h = 0.05; s0, x0 = curves(g, a0, o, cloud=cloud); d = [(np.array(curves(g, a0, o, s=math.exp(h), cloud=cloud)) - np.array(curves(g, a0, o, s=math.exp(-h), cloud=cloud))) / (2 * h), (np.array(curves(g, a0, o, f=math.exp(h), cloud=cloud)) - np.array(curves(g, a0, o, f=math.exp(-h), cloud=cloud))) / (2 * h)]
        if not (np.all(np.isfinite(s0[k])) and np.all(np.isfinite(x0[k]))): continue
        l = np.log(g["r"][k]); l = (l - l.mean()) / max(np.ptp(l), 0.1); x = g["x"][k]; sg = o.sgas if g["sg"] is None else g["sg"]
        P.append(dict(n=g["n"], S=s0[k] - s0[k].mean(), E=x0[k], dS=(d[0][0][k] - d[0][0][k].mean()) * o.sst * LN10, dE=d[0][1][k] * o.sst * LN10, gS=(d[1][0][k] - d[1][0][k].mean()) * sg * LN10, gE=d[1][1][k] * sg * LN10, N=np.stack([l ** j for j in range(o.deg + 1)], 1), D=np.abs(x[:, None] - x[None]), e=np.minimum(g["e"][k], 0.5), y=np.log(np.maximum(g["V"][k], 1.0)), k=k))
    return P
def one(p, b, f, w, a, la, y=None):
    """-2 ln L of one galaxy (Student's t: each galaxy its own unknown noise scale), parabola and star and gas mass integrated out"""
    y = p["y"] if y is None else y; C = np.diag(p["e"] ** 2 + w * w) + a * a * np.exp(-p["D"] / la); M = np.column_stack([p["N"] * 3.0, b * p["dS"] + f * p["dE"], b * p["gS"] + f * p["gE"]]); L = np.linalg.cholesky(C + M @ M.T); z = np.linalg.solve(L, y - y.mean() - b * p["S"] - f * p["E"]); n = len(y) - p["N"].shape[1]
    return 2 * np.log(np.diag(L)).sum() + (NU + n) * math.log1p(float(z @ z) / NU)
def total(p, P, Y=None): b, f, w, a, la = p[0], p[1], math.exp(p[2]), math.exp(p[3]), math.exp(p[4]); return 1e9 if not (1e-4 < w < 0.5 and 1e-4 < a < 0.5 and 0.05 < la < 20) else sum(one(q, b, f, w, a, la, None if Y is None else Y[i]) for i, q in enumerate(P))
H0 = [math.log(0.01), math.log(0.03), math.log(0.6)]
def fit(P, Y=None, fix=None, hyper=None):
    """best (b, f, noise). fix: 'local' f = b, 'smooth' f = 0. hyper: noise held"""
    up = dict(local=lambda v: [v[0], v[0]] + list(v[1:]), smooth=lambda v: [v[0], 0.0] + list(v[1:])).get(fix, lambda v: list(v)); n = 1 if fix else 2; x0 = [0.8] * n
    if hyper is None: fun = lambda v: total(up(v), P, Y); x0 = x0 + H0
    else: fun = lambda v: total(up(v) + list(hyper), P, Y)
    m = len(x0); I = np.vstack([x0, np.array(x0) + np.diag([0.2] * n + [0.4] * (m - n))]); r = minimize(fun, x0, method="Nelder-Mead", options=dict(initial_simplex=I, xatol=2e-3, fatol=1e-2, maxiter=1200)); return np.array(up(r.x) + (list(hyper) if hyper is not None else [])), float(r.fun)
def errors(v, P, Y=None):
    """from the scatter of the galaxies' own slopes; covariance of (b, f)"""
    h = 0.05; hy = [math.exp(t) for t in v[2:]]; gr, H = [], np.zeros((2, 2))
    for i, q in enumerate(P):
        y = None if Y is None else Y[i]; F = lambda x, z: one(q, v[0] + x, v[1] + z, *hy, y); c = F(0, 0); p0, m0, p1, m1 = F(h, 0), F(-h, 0), F(0, h), F(0, -h); gr.append([(p0 - m0) / (2 * h), (p1 - m1) / (2 * h)]); H += np.array([[p0 + m0 - 2 * c, 0], [0, p1 + m1 - 2 * c]]) / h ** 2; q2 = (F(h, h) - F(h, -h) - F(-h, h) + F(-h, -h)) / (4 * h * h); H[0, 1] += q2; H[1, 0] += q2
    gr = np.array(gr); Hi = np.linalg.inv(H); return Hi @ (gr.T @ gr) @ Hi, np.array(gr)
def ratio(v, C): t = v[1] / v[0]; j = np.array([-t / v[0], 1 / v[0]]); return t, math.sqrt(j @ C @ j)
def measure(P, Y=None, hyper=None):
    v, c = fit(P, Y, hyper=hyper); C, _ = errors(v, P, Y); hy = v[2:]; vl, cl = fit(P, Y, "local", hy); vs, cs = fit(P, Y, "smooth", hy); d = np.array([one(q, vs[0], 0.0, *np.exp(hy), None if Y is None else Y[i]) - one(q, vl[0], vl[0], *np.exp(hy), None if Y is None else Y[i]) for i, q in enumerate(P)]); t, et = ratio(v, C)
    return dict(n=len(P), points=int(sum(len(p["y"]) for p in P)), b=v[0], eb=math.sqrt(C[0, 0]), f=v[1], ef=math.sqrt(C[1, 1]), t=t, et=et, q_local=vl[0], q_smooth=vs[0], local_ahead=float(d.sum()), e_ahead=float(math.sqrt(len(d)) * d.std()), prefer_local=int((d > 0).sum()), noise=[math.exp(z) for z in hy])

def fake(P, rng, truth, q, noise=(0.01, 0.03, 0.6), T=None, a0=None, o=None):
    w, a, la = noise; Y = []
    for i, p in enumerate(P):
        n = len(p["y"]); u, g = rng.normal(size=2); e = p["e"]; s = math.sqrt(NU / rng.chisquare(NU)) if NU else 1.0
        ex = 1.0 if truth == "local" else 0.0; m = q * (p["S"] + u * p["dS"] + g * p["gS"]) + q * ex * (p["E"] + u * p["dE"] + g * p["gE"])
        if truth == "round": m = q * (p["S"] + u * p["dS"] + g * p["gS"] + p["RC"])
        Y.append(m + s * np.linalg.cholesky(np.diag(e ** 2 + w * w) + a * a * np.exp(-p["D"] / la)) @ rng.normal(size=n))
    return Y
class Out:
    def __init__(s): s.L = []
    def __call__(s, t=""): print(t, flush=True); s.L.append(str(t))
def save(R, say, name): json.dump(R, open(os.path.join(HERE, name + ".json"), "w"), indent=1, default=float); open(os.path.join(HERE, name + ".out"), "w").write("\n".join(say.L) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")

def bare(P, Y, h=H0):
    """t of a set of curves without noise: what a truth that is neither of the two looks like to the fit"""
    v, _ = fit(P, Y, hyper=h); return v[1] / v[0], v[0]
def truths(T, P, a0, o):
    """noise-free curves of truths the fit does not know: ln V of each, same galaxies and points as P"""
    D = {g["n"]: g for g in T}; out = {}; full = lambda g, **k: sum(curves(g, a0, k.pop("o", o), **k))
    def put(name, f): Y = [f(D[p["n"]], p) for p in P]; out[name] = Y
    put("the local law itself", lambda g, p: full(g)[p["k"]]); put("the smooth cloud itself", lambda g, p: curves(g, a0, o)[0][p["k"]])
    for tr in ("local", "smooth"):
        F = (lambda g, **k: full(g, **k)) if tr == "local" else (lambda g, **k: curves(g, a0, k.pop("o", o), **k)[0])
        def ripple(y, l, w=0.35): K = np.exp(-0.5 * ((l[:, None] - l[None]) / w) ** 2); s0, s1, s2 = K.sum(1), (K * (l[None] - l[:, None])).sum(1), (K * (l[None] - l[:, None]) ** 2).sum(1); W = K * (s2[:, None] - s1[:, None] * (l[None] - l[:, None])); return y - (W @ y) / W.sum(1)
        put(tr + ", inner ripples damped to 0.6, outer whole", lambda g, p: (lambda y, l, x: (y - ripple(y, l) * (1 - np.where(x < 2.5, 0.6, 1.0)))[p["k"]])(F(g), np.log(g["r"]), g["x"])); put(tr + ", outer ripples damped to 0.6, inner whole", lambda g, p: (lambda y, l, x: (y - ripple(y, l) * (1 - np.where(x > 2.5, 0.6, 1.0)))[p["k"]])(F(g), np.log(g["r"]), g["x"]))
        def soft(g, stars): h = dict(g); l = np.log(g["r"]); key = "st" if stars else "gs"; h[key] = g[key] - 0.4 * ripple(g[key], l); return h
        put(tr + ", 40 per cent of the star ripples are not mass", lambda g, p: F(soft(g, True))[p["k"]]); put(tr + ", 40 per cent of the gas ripples are not real", lambda g, p: F(soft(g, False))[p["k"]])
        for u in (0.7, 1.4): put(f"{tr}, all stars x{u}", lambda g, p, u=u: F(g, s=u)[p["k"]])
        put(tr + ", other footing", lambda g, p: (sum(curves(g, A0["alt"], o)) if tr == "local" else curves(g, A0["alt"], o)[0])[p["k"]])
    def nfw(g, p):
        r = g["r"]; b = np.maximum(g["st"] + g["gs"], 1e-3); C = law(b, r, a0) - b; k = g["x"] >= 0.5; f = lambda x: np.log1p(x) - x / (1 + x); q = minimize(lambda v: float(((np.log(C[k]) - v[0] - np.log(f(r[k] / np.exp(v[1])) / (r[k] / np.exp(v[1])))) ** 2).sum()), [math.log(C.max()), math.log(5 * g["r"].max() / g["x"].max())], method="Nelder-Mead").x; x = r / math.exp(np.clip(q[1], -2, 7)); return 0.5 * np.log(b + math.exp(q[0]) * f(x) / x)[p["k"]]
    put("an NFW halo with the same extra pull", nfw)
    def core(g, p):
        r = g["r"]; b = np.maximum(g["st"] + g["gs"], 1e-3); C = law(b, r, a0) - b; k = g["x"] >= 0.5; f = lambda x: 1 - np.arctan(x) / x; q = minimize(lambda v: float(((np.log(C[k]) - v[0] - np.log(f(r[k] / np.exp(v[1])))) ** 2).sum()), [math.log(C.max()), math.log(g["r"].max() / g["x"].max())], method="Nelder-Mead").x; return 0.5 * np.log(b + math.exp(q[0]) * f(r / math.exp(q[1])))[p["k"]]
    put("a halo with a soft core and the same extra pull", core)
    def squeezed(g, p):   # NFW halo drawn in by the matter: r (M_b(r) + M_h(r_i)) = r_i M_h(r_i) / (1 - share), M_b(r) = r V_b^2 / G
        r = g["r"]; b = np.maximum(g["st"] + g["gs"], 1e-3); C = law(b, r, a0) - b; f = lambda x: np.log1p(x) - x / (1 + x); k = g["x"] >= 0.5; u = np.geomspace(1e-3 * r[0], 30 * r[-1], 1500)
        def made(v):
            A, rs = math.exp(v[0]), math.exp(v[1]); Mi = A * rs * f(u / rs); o_ = np.empty(len(r))
            for i, (ri, bi) in enumerate(zip(r, b)): h = ri * (bi * ri + Mi) - u * Mi / 0.9; j = np.where((h[:-1] > 0) & (h[1:] <= 0))[0]; j = j[0] if len(j) else len(u) - 2; w = h[j] / (h[j] - h[j + 1]) if h[j] != h[j + 1] else 0.0; o_[i] = (Mi[j] + np.clip(w, 0, 1) * (Mi[j + 1] - Mi[j])) / ri
            return np.maximum(o_, 1e-6)
        q = minimize(lambda v: float(((np.log(C[k]) - np.log(made(v)[k])) ** 2).sum()), [math.log(C.max() * 3), math.log(8 * g["r"].max() / g["x"].max())], method="Nelder-Mead", options=dict(maxiter=60)).x; return 0.5 * np.log(b + made(q))[p["k"]]
    put("an NFW halo squeezed by the matter", squeezed); return out

def power(N=40):
    say, R = Out(), {}; o = Opt(); a0 = A0["canonical"]; rng = np.random.default_rng(3); say("RIP1 power: made-up speeds on the real galaxies' matter (canonical a0). No real speed is used"); T = sparc(); P = prepare(T, a0, o)
    rip = lambda P, k: np.array([math.sqrt(np.mean((p[k] - p["N"] @ np.linalg.lstsq(p["N"], p[k], rcond=None)[0]) ** 2)) for p in P]); head = lambda n, P: f"{n}: {len(P)} galaxies, {sum(len(p['y']) for p in P)} points beyond {o.xmin} disc lengths; ripples left after the parabola, middle and upper sixth: matter's own {np.percentile(rip(P, 'S'), [50, 84]).round(4)}, extra pull's {np.percentile(rip(P, 'E'), [50, 84]).round(4)}"; say("\n" + head("SPARC", P))
    def go(name, P, tr, q, N):
        Z = [measure(P, fake(P, rng, tr, q), hyper=H0) for _ in range(N)]; t, e, d = (np.array([z[k] for z in Z]) for k in ("t", "et", "local_ahead")); R[f"{name} {tr} {q}"] = dict(t=t.tolist(), et=e.tolist(), ahead=d.tolist()); say(f"  truth {tr:6s} damping {q:.2f}: t {np.median(t):+.2f}, spread {0.5 * np.ptp(np.percentile(t, [16, 84])):.2f}, claimed error {np.median(e):.2f}, truth within 2 errors {np.mean(abs(t - (tr == 'local')) <= 2 * e):.2f}, other within 2 {np.mean(abs(t - (tr != 'local')) <= 2 * e):.2f}; b {np.median([z['b'] for z in Z]):.2f}; local ahead by {np.median(d):+.1f} ({d.min():+.0f} to {d.max():+.0f}) in -2 ln L")
    for tr, q in (("local", 1.0), ("local", 0.65), ("smooth", 1.0), ("smooth", 0.65)): go("SPARC", P, tr, q, N)
    say("  truths the fit does not know, no noise: t (and q)")
    for k, Y in truths(T, P, a0, o).items(): t, b = bare(P, Y); R["bare " + k] = dict(t=t, b=b); say(f"    {k:52s} {t:+.2f} ({b:.2f})")
    TP = probes(); P2 = prepare(TP, a0, o); D = {t["n"]: t for t in TP}; say("\n" + head("PROBES", P2))
    for tr in ("local", "smooth"): go("PROBES", P2, tr, 1.0, max(3, N // 8))
    t, b = bare(P2, [sum(curves(D[p["n"]], a0, o, cloud="round"))[p["k"]] for p in P2]); R["bare round cloud, PROBES"] = dict(t=t, b=b); say(f"  no noise: a round cloud held by the matter inside each radius reads t {t:+.2f} (q {b:.2f}); the local law {bare(P2, [sum(curves(D[p['n']], a0, o))[p['k']] for p in P2])[0]:+.2f}, the smooth cloud {bare(P2, [curves(D[p['n']], a0, o)[0][p['k']] for p in P2])[0]:+.2f}")
    save(R, say, "rip1_power")
ES, EL = 0.15, 0.35   # errors of the models at t = 0 and t = 1, from rip1_power.out
def word(t, e):
    z0, z1 = t / math.hypot(e, ES), (t - 1) / math.hypot(e, EL)
    w = "BEYOND THE LAW" if z1 > 2 else "FOLLOWS THE MATTER" if z0 >= 3 and z1 >= -2 else "LEANS TO FOLLOWING" if z0 >= 2 and z1 >= -2 else "IN BETWEEN" if z0 >= 2 else "SMOOTH" if z1 <= -2 else "NOT DECIDED"; return w, z0, z1
def line(m): w, z0, z1 = word(m["t"], m["et"]); return f"t {m['t']:+.2f} +- {m['et']:.2f}  {w:19s} b {m['b']:+.2f} +- {m['eb']:.2f}, f {m['f']:+.2f} +- {m['ef']:.2f}; local law ahead of smooth cloud by {m['local_ahead']:+.1f} +- {m['e_ahead']:.1f} in -2 ln L, {m['prefer_local']} of {m['n']} galaxies; {m['points']} points; noise {m['noise'][0]:.3f} {m['noise'][1]:.3f} {m['noise'][2]:.2f}"
def committed(): q = lambda *a: subprocess.run(["git", "-C", HERE, *a], capture_output=True, text=True).stdout.strip(); return bool(q("log", "-1", "--format=%h", "--", "FROZEN_CRITERIA.md")) and not q("status", "--porcelain", "--", "FROZEN_CRITERIA.md")
def meta():
    M = {}
    for l in open(os.path.join(DATA, "SPARC_Lelli2016c.mrt")):
        q = l.split()
        if len(q) >= 18 and q[0] not in M:
            try: M[q[0]] = dict(D=float(q[2]), inc=float(q[5]), L=float(q[7]), Vf=float(q[15]), MHI=float(q[13]), Q=int(q[17]))
            except ValueError: pass
    return M
def run(mock=None):
    global NU
    if mock is None and not committed(): print("the rules are not committed: nothing is opened"); return
    say, R = Out(), {}; T = sparc(); M = meta(); rng = np.random.default_rng(5); say("RIP1: ripples of the visible matter in the extra pull, SPARC" + (f". REHEARSAL on made-up speeds, truth {mock[0]}, damping {mock[1]}" if mock else ""))
    if mock:
        o = Opt(xmin=0.0, nmin=3); P = {p["n"]: (p, y) for p, y in zip(*(lambda P: (P, fake(P, rng, mock[0], float(mock[1]))))(prepare(T, A0["canonical"], o)))}; T = [dict(g, V=np.exp(P[g["n"]][1] + 5.0)) for g in T if g["n"] in P]
    for ft, a0 in A0.items():
        o = Opt(); P = prepare(T, a0, o); m = measure(P); w = word(m["t"], m["et"]); r = R[ft] = dict(main=dict(m, word=w[0], z0=w[1], z1=w[2])); say(f"\n[{ft}] MAIN  {line(m)}"); hy = [math.log(v) for v in m["noise"]]; V = r["variants"] = {}
        sub = lambda f: [g for g in T if f(M[g["n"]], g)]; med = np.median([M[p["n"]]["Vf"] for p in P if M[p["n"]]["Vf"] > 0])
        gas = {g["n"]: float(np.median((g["gs"] / np.maximum(g["st"] + g["gs"], 1e-3))[g["x"] >= 1])) for g in T if (g["x"] >= 1).any()}
        for k, t, S, q in (("v1", "from 1.0 disc lengths", T, Opt(xmin=1.0)), ("v2", "from 1.5 disc lengths", T, Opt(xmin=1.5)), ("v4", "cubic in place of the parabola", T, Opt(deg=3)), ("v5", "all stars x0.7", T, Opt(ups=0.7)), ("v6", "all stars x1.4", T, Opt(ups=1.4)),
                ("v7", "quality 1 only", sub(lambda m, g: m["Q"] == 1), o), ("v8", "tilt 40 to 80", sub(lambda m, g: 40 <= m["inc"] <= 80), o), ("v9", "nearer than 20 Mpc", sub(lambda m, g: m["D"] < 20), o), ("v10", "no bulges", sub(lambda m, g: g["n"] not in BULGE), o), ("v11", "plain normal noise", T, o), ("v12", "without the galaxy that says most for t > 0", None, o)):
            if k == "v12":
                Cv, gr = errors(np.array([m["b"], m["f"]] + hy), P); y = [one(p, m["b"], 0.0, *m["noise"]) - one(p, m["b"], m["f"], *m["noise"]) for p in P]; drop = {P[i]["n"] for i in np.argsort(y)[-1:]}; Q = [p for p in P if p["n"] not in drop]; t += " (" + ", ".join(sorted(drop)) + ")"
            else: Q = prepare(S, a0, q)
            old = NU; NU = 500.0 if k == "v11" else NU; v = measure(Q); NU = old; V[k] = dict(v, word=word(v["t"], v["et"])[0]); say(f"  {k:3s} {t:42s} {line(v)}")
        def moved(v):   # against the main word; a variant that only loses power (error 1.5 times larger) does not count unless it says the opposite
            q, z0, z1 = word(v["t"], v["et"]); weak = v["et"] > 1.5 * m["et"]; fol = ("FOLLOWS THE MATTER", "LEANS TO FOLLOWING")
            if w[0] in fol: return q in ("SMOOTH", "IN BETWEEN", "BEYOND THE LAW") or (z0 < 1.5 and not weak)
            if w[0] == "SMOOTH": return q in fol + ("IN BETWEEN", "BEYOND THE LAW") or (z1 > -1.5 and not weak)
            return q != w[0] and not weak
        mv = [k for k in V if moved(V[k])]; r["word"] = w[0] + (" FRAGILE" if mv else ""); r["moved_by"] = mv; say(f"  WORD [{ft}]: {r['word']}" + (f" (moved by {', '.join(mv)})" if mv else "") + f"; {w[1]:+.1f} errors from a smooth cloud, {w[2]:+.1f} from the local law")
        F = []
        for _ in range(40):   # the extra ripples of another galaxy in place of its own: must give nothing
            j = rng.permutation(len(P)); Q = []
            for i, p in enumerate(P): q = P[j[i]] if j[i] != i else P[j[i - 1]]; x = T_X[p["n"]](T)[p["k"]]; u = T_X[q["n"]](T)[q["k"]]; e = q["E"] - q["N"] @ np.linalg.lstsq(q["N"], q["E"], rcond=None)[0]; Q.append(dict(p, E=np.interp(x / x.max(), u / u.max(), e), dE=0 * p["dE"], gE=0 * p["gE"]))
            v, _ = fit(Q, hyper=hy); C, _ = errors(v, Q); F.append((v[1], math.sqrt(C[1, 1])))
        F = np.array(F); z = F[:, 0] / F[:, 1]; r["placebo"] = dict(mean=float(F[:, 0].mean()), spread=float(F[:, 0].std()), claimed=float(np.median(F[:, 1])), rms=float(np.sqrt((z ** 2).mean())), ok=bool(0.6 <= np.sqrt((z ** 2).mean()) <= 1.5)); say(f"  other galaxies' extra ripples instead (40 shuffles): f {F[:, 0].mean():+.2f}, spread {F[:, 0].std():.2f}, claimed error {np.median(F[:, 1]):.2f}; misses in errors, rms {r['placebo']['rms']:.2f} ({'PASS' if r['placebo']['ok'] else 'FAIL'}); own ripples f {m['f']:+.2f}")
        for t, S in (("printed: slower half (flat speed)", sub(lambda m, g: 0 < m["Vf"] < med)), ("printed: faster half", sub(lambda m, g: m["Vf"] >= med)), ("printed: gas gives a third or more of the pull", sub(lambda m, g: gas.get(g["n"], 0) >= 0.33)), ("printed: stars give more than two thirds", sub(lambda m, g: gas.get(g["n"], 0) < 0.33))): v = measure(prepare(S, a0, o)); r[t] = v; say(f"  {t:46s} {line(v)}")
        v = measure(prepare(T, a0, Opt(xmin=2.5))); r["beyond 2.5"] = v; say(f"  {'printed: only beyond 2.5 disc lengths':46s} {line(v)}")
        z = sorted(((one(p, m["q_smooth"], 0.0, *m["noise"]) - one(p, m["q_local"], m["q_local"], *m["noise"]), p["n"]) for p in P), reverse=True); r["by_galaxy"] = [(n, d) for d, n in z]; say("  most for the local law: " + ", ".join(f"{n} {d:+.1f}" for d, n in z[:8]) + "; most for the smooth cloud: " + ", ".join(f"{n} {d:+.1f}" for d, n in z[::-1][:8]))
    save(R, say, "rip1" if not mock else f"rip1_rehearsal_{mock[0]}")
class _X(dict):
    def __missing__(s, n): s[n] = lambda T: {g["n"]: g for g in T}[n]["x"]; return s[n]
T_X = _X()
BULGE = {f[:-11] for f in os.listdir(os.path.join(DATA, "sparc_data")) if f.endswith("_rotmod.dat") and np.loadtxt(os.path.join(DATA, "sparc_data", f), ndmin=2)[:, 5].max() > 0}
if __name__ == "__main__":
    if sys.argv[1] == "power": power(int(sys.argv[2]) if len(sys.argv) > 2 else 40)
    if sys.argv[1] == "rehearse": run((sys.argv[2], sys.argv[3]))   # rehearse local|smooth DAMPING
    if sys.argv[1] == "run": run()
