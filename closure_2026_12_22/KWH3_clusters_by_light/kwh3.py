"""KWH3: the clock that is soft where it is held, against clusters weighed by light bending (CLASH), and what the sum of the closing page reads with them. FROZEN_CRITERIA.md, DEPARTURES.md.
  python3 -W ignore -B kwh3.py check | run | MUTATE      -> kwh3_*.out, kwh3_*.json;   the sum: kwh3_sum.py
Statistic A of KWH1 (kwh3.c, KWH1's routines included unedited), offsets from planted standing halos of the same term, read at the table's radii with the table's errors.
Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* are FITTED; footings never pooled."""
import os, sys, json, math, ctypes as C, subprocess, tempfile, hashlib
H = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(H); K1 = UP + "/KWH1_whole_halo_of_the_soft_clock"; sys.dont_write_bytecode = True; sys.path[:0] = [UP + "/OFC1_clock_in_clusters", K1]
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
from multiprocessing import Pool
from ofc1_core import G, A0, X, L, DL, I30, MERGERS, UNIT, load, clash, at
END = "KWH3; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
TH, MU, FT, ND, SEED = (.5, .8), (3.5, 5., 6.3, 7., 8., 10.), ("canonical", "alt"), 300, 20261223
key = hashlib.sha256(b"".join(open(q, "rb").read() for q in (H + "/kwh3.c", K1 + "/kwh1_clusters.c", K1 + "/kwh1_halo.c"))).hexdigest()[:12]; so = "%s/kwh3_%s.dylib" % (tempfile.gettempdir(), key)
if not os.path.exists(so):
    new = "%s.%d" % (so, os.getpid()); subprocess.run(["cc", "-O2", "-shared", "-fPIC", "-o", new, H + "/kwh3.c", "-lm"], check=True); os.replace(new, so)
Q = C.CDLL(so); d = C.c_double; pd = C.POINTER(d); p = lambda a: a.ctypes.data_as(pd); Q.Alight.restype = Q.plantterm.restype = d
ST = 2; XS = np.ascontiguousarray(X[::ST]); LG = []; idx = lambda r: int(np.argmin(abs(np.log(XS / r)))); T = clash(); GOOD = sorted(n for n in T if n not in MERGERS); Jp = lambda u: u * u / (1 + u)

def P(s=""): print(s, flush=True); LG.append(s)

def A_of(u, b, rm, mu, th, core=1., top=2000.):
    """A, edge, 1 if an edge with this stiffness exists, D, E; u and b on XS (b in kpc^2: mass times G / a0); core: factor on the pull at 100 kpc for the core's mass"""
    R, k = d(), d(); de = np.zeros(2)
    v = Q.Alight(len(XS), p(XS), d(ST * DL), p(np.ascontiguousarray(u)), p(np.ascontiguousarray(b)), d(core), d(mu / 1e3), d(th), idx(100.), idx(rm), idx(150.), idx(top), 45, C.byref(R), C.byref(k), p(de))
    return v, R.value, k.value, de[0], de[1]

def fields(r, lb, lt, a0):
    """table (radii, log ordinary pull, log total pull) to u and b on the full grid: straight in log-log, constant inside the first radius and inside 30 kpc; beyond the last radius the total pull falls as 1/r and the ordinary mass stays"""
    x = np.log(r); y = np.clip(L, x[0], x[-1]); u = 10 ** np.interp(y, x, lt) * UNIT / a0; g = 10 ** np.interp(y, x, lb) * UNIT / a0; far = X > r[-1]
    u = np.where(far, u * r[-1] / X, u); u[:I30] = u[I30]; return u, np.where(far, r[-1] ** 2 * g, X ** 2 * g)

def plant(r, lb, lt, a0, mu, th):
    """standing halo of the term round this ordinary matter, with the measured cold mass inside the last radius: total pull on X, ordinary mass, edge, reached over asked"""
    um, b = fields(r, lb, lt, a0); b = np.ascontiguousarray(b); u = np.zeros(len(X)); j = int(np.argmin(abs(np.log(X / r[-1])))); t = X[j] ** 2 * Jp(um[j]) - b[j]
    def f(W):
        e = Q.plantterm(len(X), p(X), d(DL), p(b), d(mu / 1e3), d(th), I30, d(W), p(u)); return X[j] ** 2 * Jp(u[j]) - b[j], e
    W = np.geomspace(60, 6e4, 60); v = np.array([f(w)[0] for w in W]); k = np.flatnonzero((v[:-1] - t) * (v[1:] - t) <= 0)
    if len(k):
        lo, hi = W[k[0]], W[k[0] + 1]; s = v[k[0]] < t
        for _ in range(45):
            m = (lo + hi) / 2
            if (f(m)[0] < t) == s: lo = m
            else: hi = m
        w = (lo + hi) / 2
    else: w = W[int(np.argmin(abs(np.log(np.maximum(v, 1e-9) / t))))]
    m, e = f(w); return u.copy(), b, e, m / t

def one(a):
    """one cluster at one setting: the real A, the planted halo's offset and spread, whether it is usable"""
    n, foot, th, mu, shift, core, sab = a; a0 = A0[foot]; r, lb, lt, eb, et = T[n]; lt = lt + math.log10(shift); u, b = fields(r, lb, lt, a0); up, bp, e, q = plant(r, lb, lt, a0, mu, th); lp = np.log10(np.array([at(up, x) for x in r]) * a0 / UNIT)
    if sab: u, b = fields(r, lb, lp, a0)
    A = A_of(u[::ST], b[::ST], r[-1], mu, th, core); rng = np.random.default_rng([SEED, sorted(T).index(n), int(10 * mu), int(100 * th)]); z = np.empty(ND)
    for k in range(ND):
        uk, bk = fields(r, lb + rng.standard_normal(len(r)) * eb, lp + rng.standard_normal(len(r)) * et, a0); z[k] = A_of(uk[::ST], bk[::ST], r[-1], mu, th)[0]
    return dict(n=n, A=A[0], edge=A[1], found=A[2], D=A[3], E=A[4], off=float(z.mean()), sd=float(z.std()), ok=bool(abs(q - 1) < .01 and 150 < e < 2000), pe=e, q=q, full=A_of(up[::ST], bp[::ST], r[-1], mu, th)[0])

def score(rs, common=.2):
    A, off, sd, ok = (np.array([r[k] for r in rs]) for k in ("A", "off", "sd", "ok")); g = ok if ok.any() else np.ones(len(rs), bool); off, sd = np.where(ok, off, off[g].mean()), np.where(ok, sd, sd[g].mean())
    m, e = float((A - off).mean()), math.sqrt((sd ** 2).sum() / len(rs) ** 2 + common ** 2); return max(m / e, 0.), m, e

ROW = {"main": (GOOD, 1., 1.), "lensing masses 10 per cent lower": (GOOD, .9, 1.), "core mass 20 per cent lower": (GOOD, 1., .8), "the four mergers in": (sorted(T), 1., 1.)}

def check():
    import kwh1_clusters as K
    CC = load(); w = []; bad = 0
    for f in FT:
        for n in ("A1795", "A2029", "A644", "A3158"):
            for mu in (5., 6.3, 8.):
                c = CC[n]; a0 = A0[f]; g = G * c["M"] / X ** 2; g[:I30] = g[I30]; b = (c["gas"] + c["star"]) * G / a0; top = XS[int(np.searchsorted(XS, c["R200"]) - 1)]
                q = A_of(g[::ST] / a0, b[::ST], c["R500"] * .99999, mu, .5, top=top); k = K.A_of(c, a0, mu, .5)[0]; w.append(abs(q[0] - k[0])); P("    %s %s %g per Mpc: A %.4f at %.0f kpc, KWH1 %.4f at %.0f" % (f, n, mu, q[0], q[1], k[0], k[1]))
    ok = max(w) < .02; bad += not ok; P("%s (a) KWH1's A comes back for four gas-weighed clusters: largest difference %.4f" % ("PASS" if ok else "FAIL", max(w)))
    with Pool(4) as pool: rs = pool.map(one, [(n, f, .5, mu, 1., 1., False) for f in FT for mu in (5., 7.) for n in GOOD])
    m = max(r["full"] for r in rs if r["ok"]); ok = m < .05; bad += not ok; P("%s (b) a planted halo read on the full grid without errors: largest A %.4f in %d (%d not usable: they miss the mass or end inside 150 kpc)" % ("PASS" if ok else "FAIL", m, sum(r["ok"] for r in rs), sum(not r["ok"] for r in rs)))
    return bad

def run(sab):
    OUT = {}
    with Pool(4) as pool:
        for name, (names, shift, core) in ({"main": ROW["main"]} if sab else ROW).items():
            P("\n" + name)
            for f in FT:
                for th in TH:
                    for mu in MU:
                        rs = pool.map(one, [(n, f, th, mu, shift, core, sab) for n in names]); s, s3 = score(rs), score(rs, .3); six = [r for r in rs if T[r["n"]][0, -1] > 599]; s6 = score(six); OUT["%s|%s|%g|%g" % (name, f, th, mu)] = dict(C=s[0], net=s[1], err=s[2], C3=s3[0], six=s6[0], rows=rs)
                        P("  %s theta %g, %g per Mpc: C %.2f (mean A %.3f, less offset %.3f +- %.3f); common error 0.3: %.2f; the %d that reach 600 kpc: %.2f; edge found in %d of %d, middle %.0f kpc; usable planted halos %d" % (f, th, mu, s[0], np.mean([r["A"] for r in rs]), s[1], s[2], s3[0], len(six), s6[0], sum(r["found"] for r in rs), len(rs), np.median([r["edge"] for r in rs]), sum(r["ok"] for r in rs)))
    return OUT

if __name__ == "__main__":
    mode = sys.argv[1]; bad = 0; P("KWH3, " + mode)
    if mode == "check": bad = check()
    if mode in ("run", "MUTATE"):
        OUT = run(mode == "MUTATE"); json.dump(OUT, open(H + "/kwh3_%s.json" % mode, "w"), indent=0, default=float)
        if mode == "MUTATE": w = max(v["C"] for v in OUT.values()); bad = 1; P("\nsabotage: measured pulls replaced by the planted halo's: largest C %.2f; %s" % (w, "below 1.5 everywhere, as it must be" if w < 1.5 else "NOT below 1.5"))
    P(END); open(H + "/kwh3_%s.out" % mode, "w").write("\n".join(LG) + "\n"); sys.exit(bad > 0)
