"""KWH1 step 5: X-COP clusters with CLF3's term, one mu for galaxies and clusters. Statistic A of OFC1 addendum A1; offsets and errors as OFC2 (planted standing halos of the term, the larger of two readings of the errors). FROZEN_CRITERIA.md section 4, DEPARTURES.md.
python3 -B kwh1_clusters.py known | run FOOTING THETA -> kwh1_clusters_*.out, .json"""
import os, sys, json, math, ctypes as C, subprocess, tempfile, hashlib; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); sys.path[:0] = [os.path.join(UP, "OFC1_clock_in_clusters"), HERE]
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np; from ofc1_core import G, A0, X, L, DL, I30, NAMES, load, cold, draws, at, law
END = "information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"; MU7 = (2., 3.5, 5., 6.3, 8., 10., 16.); TH3 = (.8, .5, .95); SEED = 20261222; LG = []; BAD = 0
_h = hashlib.sha256(open(HERE + "/kwh1_clusters.c", "rb").read() + open(HERE + "/kwh1_halo.c", "rb").read()).hexdigest()[:12]; _so = f"{tempfile.gettempdir()}/kwh1c_{_h}.dylib"
if not os.path.exists(_so): subprocess.run(["cc", "-O2", "-shared", "-fPIC", "-o", f"{_so}.{os.getpid()}", HERE + "/kwh1_clusters.c", "-lm"], check=True); os.replace(f"{_so}.{os.getpid()}", _so)
Q = C.CDLL(_so); d = C.c_double; pd = C.POINTER(d); p = lambda a: a.ctypes.data_as(pd); Q.Aterm.restype = Q.plantterm.restype = d
def P(s=""): print(s, flush=True); LG.append(s)
def ck(ok, s):
    global BAD; BAD += not ok; P(("PASS " if ok else "FAIL ") + s)
ST = 2; XS = np.ascontiguousarray(X[::ST]); NS_ = len(XS); idx = lambda r: int(np.argmin(abs(np.log(XS / r))))      # every second radius, step 0.02 in ln r
def A_of(c, a0, mu, th, dr=(1., 1., 1.), outer="R500"):
    """rows A, edge, 1 if an edge with this mu exists; one row per draw"""
    M = np.atleast_2d(c["M"] * dr[0]); g = G * M / X ** 2; g[:, :I30] = g[:, I30][:, None]; b = np.atleast_2d(c["gas"] * dr[1] + c["star"] * dr[2]) * G / a0; u = np.ascontiguousarray(g[:, ::ST] / a0); b = np.ascontiguousarray(np.broadcast_to(b, g.shape)[:, ::ST]); o = np.zeros((len(u), 3)); R, k = d(), d(); ic, i5, il, ih = idx(100.), idx(c[outer] * .99999), idx(150.), int(np.searchsorted(XS, c["R200"]) - 1)
    for i in range(len(u)): v = Q.Aterm(NS_, p(XS), d(ST * DL), p(u[i]), p(b[i]), d(mu / 1e3), d(th), ic, min(i5, ih), il, ih, 45, C.byref(R), C.byref(k)); o[i] = v, R.value, k.value
    return o
def plant(c, a0, mu, th):
    """the term's own standing halo with the cluster's gas and stars and the measured cold mass inside R500; returns the mass an observer reads, the edge, reached mass over target"""
    b = np.ascontiguousarray((c["gas"] + c["star"]) * G / a0); u = np.zeros(len(X)); t = float(at(cold(c, a0)[1], c["R500"])[0]) * G / a0; j = int(np.searchsorted(X, c["R500"]))
    def f(W): e = Q.plantterm(len(X), p(X), d(DL), p(b), d(mu / 1e3), d(th), I30, d(W), p(u)); return X[j] ** 2 * u[j] ** 2 / (1 + u[j]) - b[j], e
    W = np.geomspace(60, 6e4, 60); v = np.array([f(w)[0] for w in W]); k = np.flatnonzero((v[:-1] - t) * (v[1:] - t) <= 0)
    if len(k):
        lo, hi = W[k[0]], W[k[0] + 1]; s = v[k[0]] < t
        for _ in range(45):
            m = (lo + hi) / 2
            if (f(m)[0] < t) == s: lo = m
            else: hi = m
        w = (lo + hi) / 2
    else: w = W[int(np.argmin(abs(np.log(np.maximum(v, 1e-9) / t))))]
    m, e = f(w); return u * a0 * X ** 2 / G, e, m / t
def null(c, a0, mu, th, i, nd=300):
    """offset and spread of A for a true standing halo; usable: reaches the measured mass and ends between 150 kpc and R200"""
    M, e, q = plant(c, a0, mu, th); ok = abs(q - 1) < .01 and 150 < e < c["R200"]; z = dict(c, M=M); r = [A_of(z, a0, mu, th, draws(z, np.random.default_rng([SEED, i, k]), nd, mo))[:, 0] for k, mo in enumerate(("smooth", "common"))]; return max(x.mean() for x in r), max(x.std() for x in r), ok, e, q
def count(a, off, sd, common=.2, keep=slice(None)):
    a, off, sd = (np.asarray(x)[keep] for x in (a, off, sd)); m, e = (a - off).mean(), math.sqrt((sd ** 2).sum() / len(a) ** 2 + common ** 2); return max(m / e, 0), m, e
if __name__ == "__main__":
    mode = sys.argv[1]; tag = mode; CC = load()
    if mode == "known":
        sys.path.insert(0, os.path.join(UP, "OFC2_one_clock_joint_count")); import ofc2_core as O2; w = []
        for f in A0:
            for k in ("A1795", "A2029", "A644", "A3158"):
                for mu in (3.5, 6.3): c = CC[k]; a = A_of(c, A0[f], mu, 0.)[0]; b, R = O2.A_at(O2.tables(*cold(c, A0[f]), 1., c["R500"], c["R200"]), math.log(O2.P_of(mu))); w.append(abs(a[0] - b[0])); P(f"    {f} {k} mu {mu:g}, theta 0: A {a[0]:.3f} at {a[1]:.0f} kpc; OFC2's program {b[0]:.3f} at {R[0]:.0f}")
        ck(max(w) < .03, f"theta 0 is OFC2's one stiffness: largest difference in A {max(w):.3f}"); w = []
        for k in ("A1795", "A2142", "A3158"):
            for th in TH3:
                for mu in (3.5, 6.3):
                    c = CC[k]; M, e, q = plant(c, A0["canonical"], mu, th); a = A_of(dict(c, M=M), A0["canonical"], mu, th)[0]; P(f"    planted {k} theta {th:g} mu {mu:g}: edge {e:.0f} kpc, cold mass over target {q:.3f}; A {a[0]:.4f} at {a[1]:.0f} kpc")
                    if 150 < e < c["R200"]: w.append(a[0])
        ck(len(w) > 5 and max(w) < .05, f"a planted standing halo of the term reads A = 0: largest {max(w):.3f} in {len(w)}"); P("ALL PASS" if not BAD else f"{BAD} FAIL")
    if mode == "run":
        f, th = sys.argv[2], float(sys.argv[3]); assert "ALL PASS" in open(HERE + "/kwh1_clusters_known.out").read(); tag = f"run_{f}_{th:g}"; R = {}; a0 = A0[f]; no = [i for i, k in enumerate(NAMES) if k != "A2319"]
        for mu in MU7:
            a = np.array([A_of(CC[k], a0, mu, th)[0] for k in NAMES]); r5 = np.array([A_of(CC[k], a0, mu, th, outer="R200")[0, 0] for k in NAMES]); n = [null(CC[k], a0, mu, th, i) for i, k in enumerate(NAMES)]; off, sd, ok = np.array([x[0] for x in n]), np.array([x[1] for x in n]), np.array([x[2] for x in n]); g = ok if ok.any() else np.ones(12, bool); of2, sd2 = np.where(ok, off, off[g].mean()), np.where(ok, sd, sd[g].mean()); s = count(a[:, 0], of2, sd2); c3, c200, cno = count(a[:, 0], of2, sd2, .3)[0], count(r5, of2, sd2)[0], count(a[:, 0], of2, sd2, keep=no)[0]
            R[f"{mu:g}"] = dict(C=s[0], mean=s[1], err=s[2], C3=c3, C200=c200, no2319=cno, A=a[:, 0].tolist(), edge=a[:, 1].tolist(), found=a[:, 2].tolist(), off=off.tolist(), sd=sd.tolist(), ok=[bool(x) for x in ok], planted_edge=[x[3] for x in n], planted_mass=[x[4] for x in n])
            P(f"{f} theta {th:g} mu {mu:g}: C {s[0]:.2f} (mean A {a[:, 0].mean():.2f}, less offset {s[1]:.2f} +- {s[2]:.2f}); common 0.3: {c3:.2f}; to R200 {c200:.2f}; without A2319 {cno:.2f}; edge found in {int(a[:, 2].sum())} of 12, middle {np.median(a[:, 1]):.0f} kpc; usable planted halos {int(ok.sum())}")
        json.dump(R, open(f"{HERE}/kwh1_clusters_{tag}.json", "w"), indent=0)
    P("Termination line: KWH1; " + END); open(f"{HERE}/kwh1_clusters_{tag}.out", "w").write("\n".join(LG) + "\n"); sys.exit(BAD > 0)
