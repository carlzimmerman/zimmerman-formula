"""NLG1, second program (twin): data, pair rules, solver binding.  Written from the page alone."""
import os, re, csv, ctypes, subprocess, math, tempfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
LN10 = math.log(10.0)
UPS = 2.0; MSUNV = 4.83
FULL = (0.30, 0.10, 0.05); HALF = (0.15, 0.05, 0.025)      # dex in mass, size, distance

# ---------------------------------------------------------------- solver
def _lib():
    d = os.environ.get("TWIN_BUILD", os.path.join(tempfile.gettempdir(), "nlg1_twin_build")); os.makedirs(d, exist_ok=True)
    so = os.path.join(d, "twin_solver.dylib"); src = os.path.join(HERE, "twin_solver.c")
    if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(src):
        tmp = so + f".{os.getpid()}"
        subprocess.check_call(["cc", "-O3", "-shared", "-fPIC", "-o", tmp, src, "-lm"]); os.replace(tmp, so)
    L = ctypes.CDLL(so); D = ctypes.POINTER(ctypes.c_double)
    L.solve.restype = ctypes.c_double
    L.solve.argtypes = [ctypes.c_int, D, D, D, D, D, D, ctypes.POINTER(ctypes.c_int), ctypes.c_double, ctypes.c_long, D]
    L.many.restype = None
    L.many.argtypes = [ctypes.c_int, ctypes.c_int, D, D, D, D, D, ctypes.c_double, ctypes.c_long]
    return L
LIB = _lib()
def _p(a): return a.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
def _c(a): return np.ascontiguousarray(a, dtype=np.float64)
TOL = 1e-6; MAXSW = 200000
def solve(y, w, c, want_lam=False, tol=TOL):
    y, w, c = _c(y), _c(w), _c(c); n = len(y)
    if n == 0: return dict(chi2=0.0, x=y, viol=0, gap=0, npair=0)
    x = np.empty(n); mv = np.zeros(1); g = np.zeros(1); npair = ctypes.c_int(0)
    lam = np.empty((n, n)) if want_lam else None
    chi = LIB.solve(n, _p(y), _p(w), _p(c), _p(x), _p(mv), _p(g), ctypes.byref(npair), tol, MAXSW, _p(lam) if want_lam else None)
    assert np.isfinite(chi)
    return dict(chi2=chi, x=x, viol=mv[0], gap=g[0], npair=npair.value, lam=lam)
def many(Y, w, c, tol=1e-5):
    Y, w, c = _c(Y), _c(w), _c(c); ns, n = Y.shape
    chi = np.empty(ns); worst = np.zeros(2)
    LIB.many(ns, n, _p(Y), _p(w), _p(c), _p(chi), _p(worst), tol, MAXSW)
    assert np.isfinite(chi).all()
    return chi, worst

# ---------------------------------------------------------------- data
def _num(s):
    return float(str(s).split("+-")[0].strip())
def _f(s):
    try: v = float(s)
    except (TypeError, ValueError): return None
    return v if math.isfinite(v) else None
NAMEFIX = {"Sgr 2": "Sagittarius II", "Pat 126": "Patchick 126"}
def load_dwarfs(errmode="ln"):
    out = []
    for r in csv.DictReader(open(os.path.join(REPO, "_external_data/sdr1/lvdb_dwarf_mw.csv"))):
        if r["key"] in ("lmc", "smc", "sagittarius_1"): continue
        if r["confirmed_real"] != "1" or r["confirmed_galaxy"] != "1": continue
        s = _f(r["vlos_sigma"])
        if s is None or _f(r["vlos_sigma_ul"]) is not None: continue
        em = _f(r["vlos_sigma_em"]); ell = _f(r["ellipticity"])
        e = math.log(s/(s-em)) if errmode == "ln" else em/s
        out.append(dict(name=r["key"], kind="d", MV=_f(r["M_V"]), M=UPS*10**(0.4*(MSUNV-_f(r["M_V"]))),
                        r=_f(r["rhalf_physical"])*math.sqrt(1-(ell or 0.0)), R=_f(r["distance_gc"]),
                        S=s, em=em, ep=_f(r["vlos_sigma_ep"]), e=math.hypot(e, 0.10), noell=ell is None))
    return out
def load_clusters(errmode="ln", nmin=15):
    p = os.path.join(REPO, "real_research/data/globular_clusters/")
    rows = [l.rstrip("\n").split("\t") for l in open(p+"baumgardt_gc_parameters.tsv", encoding="utf-8") if not l.startswith("#")]
    H, tab = rows[0], {}
    iM, iU, iR, ih = H.index("Mass[Msun]"), H.index("M/L_V"), H.index("R_GC[kpc]"), H.index("rh_l[pc]")
    for l in rows[1:]:
        nm = re.split(r"\s{2,}", l[0].strip())[0]
        a, b = l[iM].split("·"); b = b.strip(); assert b.startswith("10")
        tab[nm] = dict(Mdyn=_num(a)*10**int(b[2:]), ML=_num(l[iU]), R=_num(l[iR]), r=float(l[ih]))
    prof = {}
    for l in open(p+"baumgardt_gc_veldisp_profiles.tsv", encoding="utf-8"):
        if l.startswith("#") or l.startswith("ClusterName"): continue
        f = l.rstrip("\n").split("\t")
        if f[6].strip() != "RV": continue
        prof.setdefault(f[0].strip(), []).append([float(f[2]), float(f[3]), float(f[4]), float(f[5]), float(f[1])])
    out, missing = [], []
    for nm, b in prof.items():
        b = np.array(b); N = b[:, 0].sum()
        if N < nmin: continue
        t = tab.get(NAMEFIX.get(nm, nm))
        if t is None: missing.append((nm, N)); continue
        S = math.sqrt((b[:, 0]*b[:, 1]**2).sum()/N)
        up = math.sqrt(((b[:, 0]*b[:, 1]*b[:, 2])**2).sum())/(N*S)
        e = math.log((S+up)/S) if errmode == "ln" else up/S
        out.append(dict(name=nm, kind="c", M=UPS*t["Mdyn"]/t["ML"], Mdyn=t["Mdyn"], ML=t["ML"], r=t["r"], R=t["R"], S=S, ep=up,
                        e=math.hypot(e, 0.10), N=N))
    return out, missing
class Set:
    def __init__(s, bodies):
        s.b = bodies; g = lambda k: np.array([q[k] for q in bodies], float)
        s.name = [q["name"] for q in bodies]; s.d = np.array([q["kind"] == "d" for q in bodies], bool)
        s.lM, s.lr, s.lR, s.y, s.e = np.log(g("M")), np.log(g("r")), np.log(g("R")), np.log(g("S")), g("e")
    def sub(s, keep): return Set([q for q, k in zip(s.b, keep) if k])
def room(dex): return 0.5*LN10*sum(dex)
def cost(lM, lr, lR, cls, rm):
    """c[i,j]: the most that ln S_i - ln S_j may be."""
    a = lM[:, None]-lM[None, :]; b = lr[None, :]-lr[:, None]; q = lR[:, None]-lR[None, :]
    f = (lambda z: np.maximum(z, 0)) if cls == 1 else np.abs
    c = 0.5*(f(a)+f(b)+f(q))+rm
    np.fill_diagonal(c, 0.0); return c
def three(y, w, c, d, want=False):
    A = solve(y, w, c, want_lam=want); C = solve(y[~d], w[~d], c[np.ix_(~d, ~d)]); D = solve(y[d], w[d], c[np.ix_(d, d)])
    return A["chi2"]-C["chi2"]-D["chi2"], A, C, D
def chance(xbest, e, c, d, Tobs, ns=1000, seed=20261225, block=None, stop_at=None):
    """share of made-up sets whose T is at least Tobs; returns (k, n, T-sims, worst broken rule, worst gap)"""
    w = 1/e**2; n = len(e); rng = np.random.default_rng(seed)
    Y = xbest+e*rng.standard_normal((ns, n)); T = np.empty(ns); wv = np.zeros(2)
    if Tobs <= 1e-4: return ns, ns, None, 0.0, 0.0
    block = block or ns; k = 0; s = 0
    while s < ns:
        t = min(ns, s+block)
        a, v1 = many(Y[s:t], w, c); b, v2 = many(Y[s:t][:, ~d], w[~d], c[np.ix_(~d, ~d)]); g, v3 = many(Y[s:t][:, d], w[d], c[np.ix_(d, d)])
        T[s:t] = a-b-g; wv = np.maximum(wv, np.maximum(v1, np.maximum(v2, v3))); k = int((T[:t] >= Tobs).sum()); s = t
        if stop_at is not None and k >= stop_at: break
    return k, s, T[:s], float(wv[0]), float(wv[1])
def test(S, cls, rm, ns=1000, seed=20261225, **kw):
    c = cost(S.lM, S.lr, S.lR, cls, rm); w = 1/S.e**2
    T, A, C, D = three(S.y, w, c, S.d)
    k, n, Ts, v, g = chance(A["x"], S.e, c, S.d, T, ns, seed, **kw)
    return dict(T=T, chi_all=A["chi2"], chi_c=C["chi2"], chi_d=D["chi2"], k=k, n=n, viol=max(A["viol"], C["viol"], D["viol"], v), gap=max(abs(A["gap"]), g),
                Tmed=None if Ts is None else float(np.median(Ts)), T99=None if Ts is None else float(np.quantile(Ts, .99)), x=A["x"], xc=C["x"], xd=D["x"])
