"""KWH1B: python side of kwh1b_solver.c: the outside tables, one curve of halos per m, halos with an asked share X. See PLAN.md.
Lengths 1/mu, x = mu r; xi = r/r_M; m = (mu r_M)^2. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math, ctypes as ct, hashlib, subprocess
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from scipy.interpolate import PchipInterpolator as CS_
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); EXT = os.path.join(os.path.dirname(UP), "_external_data", "kwh1b"); os.makedirs(EXT, exist_ok=True)
A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); FT = ("canonical", "alt"); KPC = 3.0856776e19; GMS = 6.6743e-11 * 1.98892e30; MUS = (6.3, 10.); TH = .8
END = "KWH1B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."
rM = lambda M, ft: np.sqrt(GMS * M / A0[ft]) / KPC
ell0 = lambda x: .5 + np.sqrt(.25 + x * x)                                                   # the law's mass inside xi, in M_b
def _lib():
    p = os.path.join(HERE, "kwh1b_solver.c"); o = os.path.join(EXT, "solver_" + hashlib.sha256(open(p, "rb").read()).hexdigest()[:12] + ".so")
    if not os.path.exists(o): subprocess.run(["cc", "-O3", "-Wno-unknown-pragmas", "-shared", "-fPIC", "-o", o + f".{os.getpid()}", p, "-lm"], check=True); os.replace(o + f".{os.getpid()}", o)
    return ct.CDLL(o)
C_ = _lib(); D_ = ct.c_double; dp = ct.POINTER(D_); arr = lambda a: np.ascontiguousarray(a, float); ptr = lambda a: a.ctypes.data_as(ct.POINTER(ct.c_int) if a.dtype == np.int32 else dp)
for f, a in dict(thcheck=1, thseries=1, u1of=1, hu=2, etaS=2, softedge=2, lnSout=2, Bcore=1, Ksphere=1).items(): getattr(C_, f).restype = D_; getattr(C_, f).argtypes = [D_] * a
C_.corealone.restype = D_; C_.corealone.argtypes = [D_, D_, dp]; C_.setth.argtypes = [D_]; C_.plant.restype = D_
NA_, LA0, LA1, STEP, KEEP, XMIN = 1400, math.log(1e-9), math.log(1e6), .002, 2, 8e-4; _T = {}
def use(th):
    """load (or make) the outside table of this theta and point the solver at it"""
    C_.setth(D_(th)); p = os.path.join(EXT, f"outside_{th:g}.npz")
    if th not in _T:
        if not os.path.exists(p):
            nx = ct.c_int(); C_.outside(D_(th), D_(STEP), KEEP, D_(XMIN), NA_, D_(LA0), D_(LA1), ct.byref(nx), None, None); S = np.zeros((nx.value, NA_)); U = S.copy(); C_.outside(D_(th), D_(STEP), KEEP, D_(XMIN), NA_, D_(LA0), D_(LA1), ct.byref(nx), ptr(S), ptr(U)); np.savez(p + f".{os.getpid()}.npz", S=S, U=U); os.replace(p + f".{os.getpid()}.npz", p)
        z = np.load(p); _T[th] = (z["S"], z["U"])
    S, U = _T[th]; n = len(S); C_.useout(n, NA_, D_(math.log(30.) - (n - 1) * STEP * KEEP), D_(STEP * KEEP), ptr(S), ptr(U))
ME = 8
def scan(m, C, frac=1., full=False, Xmax=400.):
    """for every constant C: info (xi_c, xi_2, slope at the soft edge, highest and lowest x^2 u over the mass in the gap, code) and a list of ends (ln x3, X, sign, least slope, S, u)"""
    C = arr(np.atleast_1d(C)); i = np.zeros((len(C), 6)); e = np.zeros((len(C), ME, 6)); n = np.zeros(len(C), np.int32); C_.scan(D_(m), len(C), ptr(C), D_(frac), int(full), D_(Xmax), ME, ptr(i), ptr(e), ptr(n)); return i, e, n
def profile(m, C, frac=1., full=False, Xmax=400.):
    """rows (ln x, S, u, mass inside / M_b, x^2 h, kind 0 core 1 gap 2 shell)"""
    p = np.zeros((60000, 6)); n = ct.c_int(); i = np.zeros(6); e = np.zeros((ME, 6)); C_.halo(D_(m), D_(C), D_(frac), int(full), D_(Xmax), ME, ptr(i), ptr(e), len(p), ptr(p), ct.byref(n)); return p[:n.value].copy(), i
def corealone(m, xi): w = np.zeros(1); return C_.corealone(D_(m), D_(xi), ptr(w)), w[0]
def largest_core(m):
    """CLF3's halo: the largest xi_c that meets the outside with the whole inside soft. Returns xi_c, C"""
    g = np.geomspace(.05, 200, 400); ok = [xi for xi in g if xi * math.sqrt(m) < 25 and corealone(m, xi)[1] >= -1e-9]; good = lambda x: corealone(m, x)[1] >= -1e-9
    a = ok[0] if ok else None
    if a is None: return 0., np.nan
    for b in g[g > a]:
        if not good(b): break
        a = b
    else: return a, corealone(m, a)[0]
    for _ in range(50): c = math.sqrt(a * b); a, b = (c, b) if good(c) else (a, c)
    return a, corealone(m, a)[0]
# ---- halos with an asked share, and their light
XK = np.r_[0., np.geomspace(.3, 150, 127)]                                                   # share of charge over ordinary mass
XTOP = 260.; GAP = 1 - 1e-9                                                                      # frac = GAP: a gap from the soft part's edge even where charge could rest at once
def shoot(m, C, full=False, frac=1.):
    """one or many constants; where charge that rests at once beyond the soft part gives no halo, the gap from the soft part's edge (DEPARTURES D2). Returns info, ends, number, frac used"""
    C = np.atleast_1d(C); i, e, n = scan(m, C, frac, full, XTOP); fr = np.full(len(C), frac)
    if not full and frac == 1.:
        k = np.flatnonzero((n == 0) & (i[:, 2] > 0))
        if len(k): i2, e2, n2 = scan(m, C[k], GAP, full, XTOP); g = n2 > 0; k = k[g]; i[k], e[k], n[k], fr[k] = i2[g], e2[g], n2[g], GAP; i[k, 2] = 1.
    return i, e, n, fr
def kind(i, n, fr): return np.where(n == 0, 0, np.where(fr == GAP, 2, 1))                       # 0 no halo; 1 at once or slope below 0; 2 gap in spite of a positive slope
def curve(m, full=False, frac=1.):
    """the curve of halos: C and X, core to frac x the soft part's edge (or charge at rest from the centre, full), up to the first share above 160. Also the largest core alone"""
    if full: C = np.geomspace(.25, 80, 90); xs, Cs = 0., 0.
    else: xs, Cs = largest_core(m); C = Cs + np.r_[1e-7, np.geomspace(1e-4, 200, 190)]
    I, E, N, R = [], [], [], []
    for k in range(0, len(C), 10):
        i, e, n, r = shoot(m, C[k:k + 10], full, frac); I.append(i); E.append(e); N.append(n); R.append(r)
        if np.any((n > 0) & (e[:, 0, 1] > 160)): break
    I, E, N, R = map(np.concatenate, (I, E, N, R)); return C[:len(N)], I, E, N, R, xs, Cs
def branches(m, C, X, K, full, Cs):
    """runs of neighbouring constants with the same kind of halo; a run that ends because the halo ends is followed to its end by halving. Lists of (C, X), rising"""
    out = []; j = 0
    while j < len(C):
        if K[j] == 0: j += 1; continue
        k = j
        while k + 1 < len(C) and (K[k + 1] == K[j] or (K[j] == 2 and K[k + 1] == 1)):            # from kind 2 the curve runs on smoothly into slopes below 0
            k += 1
            if K[k] != K[j] : break
        c, x = list(C[j:k + 1]), list(X[j:k + 1])
        for end in (0, 1):
            o = j - 1 if end == 0 else k + 1
            if o < 0 or o >= len(C) or (end == 0 and K[j] == 1 and j > 0 and K[j - 1] == 2): continue
            a, b = (C[j], C[o]) if end == 0 else (C[k], C[o]); new = []
            for _ in range(12):
                q = .5 * (a + b); i, e, n, r = shoot(m, q, full); same = n[0] > 0 and kind(i, n, r)[0] == K[k if end else j]
                if same: a = q; new.append((q, e[0, 0, 1]))
                else: b = q
            if new: q = new[-1]; c, x = ([q[0]] + c, [q[1]] + x) if end == 0 else (c + [q[0]], x + [q[1]])
        out.append((np.array(c), np.array(x))); j = k + 1
    return out
def solve(m, X, full=False):
    """halos with the shares X. Returns per X: C (nan: core alone), info row, end row, share used, frac; and counts: constants with several ends, places where the curve turns back, shares that no halo has.
    C is read off the curve; the share the halo really has (within about 1e-3 of the asked one) is returned. Two halos with one share: the smaller C, that is the larger core"""
    C, i, e, n, fr, xs, Cs = curve(m, full); Xb = 0. if full else float(ell0(xs) - 1); several = int((n > 1).sum()); B = branches(m, C, e[:, 0, 1], kind(i, n, fr), full, Cs); down = 0; F = []
    for c, x in B:
        t = np.r_[True, x[1:] > np.maximum.accumulate(x)[:-1]]; down += int((~t & (np.r_[0, np.diff(x)] < -1e-4 * x)).sum()); c, x = c[t], x[t]; ok = x > Xb * (1 + 1e-9); c, x = c[ok], x[ok]
        if len(x): F.append((c, x, CS_(np.log(x if full else x - Xb), np.log(c if full else c - Cs)) if len(x) > 1 else None))
    top = max([x[-1] for _, x, _ in F] + [Xb]); jumps = [(a[1][-1], b[1][0]) for a, b in zip(F[:-1], F[1:]) if b[1][0] > a[1][-1] * 1.002]; first = F[0][1][0] if F else np.inf; out, miss, asked = [], 0, []
    for t in X:
        asked.append(t)
        if t <= Xb + 1e-9: out.append((np.nan, None, None, t, 1.)); continue
        if Xb < t < first and first < Xb * 1.002 + 1e-3: t = first                                 # between the core alone and the first point of the curve: nothing to choose
        have = [f for f in F if f[1][0] * (1 - 1e-12) <= t <= f[1][-1] * (1 + 1e-12)]
        if not have: miss += 1; t = max([f[1][-1] for f in F if f[1][-1] < t] + [Xb]); have = [f for f in F if f[1][-1] == t]; asked[-1] = t
        if not have: out.append((np.nan, None, None, Xb, 1.)); continue
        best = None
        for c, x, sp in have:
            q = c[0] if sp is None or t <= x[0] else c[-1] if t >= x[-1] else math.exp(sp(math.log(t if full else t - Xb))) + (0 if full else Cs)
            if best is None or q < best: best = q
        a, b, nn, r = shoot(m, best, full); assert nn[0] > 0, "no halo between two halos"; out.append((best, a[0], b[0, 0], float(b[0, 0, 1]), float(r[0])))
    return out, dict(Xb=Xb, xs=xs, several=several, down=down, miss=miss, Xmax=float(top), off=max(abs(o[3] - t) / (1 + t) for o, t in zip(out, asked)), jumps=jumps)
def cells(m, sol, full=False, amin=0.):
    """thin spheres of a halo beyond amin (units r_M): radii, masses (M_b), and the point that holds the rest"""
    C, info, end, X, fr = sol; rm = math.sqrt(m)
    if info is None:
        xc = math.sqrt(X * (X + 1)); 
        if xc <= amin: return np.zeros(0), np.zeros(0), 1 + X, xc
        g = np.exp(np.linspace(math.log(max(amin, 1e-3)), math.log(xc), max(8, int(math.log(xc / max(amin, 1e-3)) / .002)))); L = ell0(g)
    else:
        p, _ = profile(m, C, fr, full, XTOP); p = p[p[:, 0] < end[0] - 1e-9]; g = np.r_[np.exp(p[:, 0]) / rm, math.exp(end[0]) / rm]; L = np.r_[p[:, 3], 1 + end[1]]; k = np.r_[True, np.diff(g) > 0]; g, L = g[k], L[k]; xc = g[-1]; j = int(np.searchsorted(g, amin))
        if j: g, L = g[j - 1:], L[j - 1:]
    return np.sqrt(g[1:] * g[:-1]), np.diff(L), L[0], xc
def ringmean(a, dM, pt, edges):
    """mean DeltaSigma per ring for spheres (a, dM) and a point, all in the units of edges"""
    a, dM, e = arr(a), arr(dM), arr(edges); o = np.zeros(len(e) - 1); C_.rings(len(a), ptr(a), ptr(dM), D_(pt), len(o), ptr(e), ptr(o)); return o
def light(M, ft, mu, X, edges, full=False):
    """DeltaSigma in Msun/pc^2 per share and ring (edges in kpc); per share: core edge, start and end of the shell (kpc), pull over the law's at the gap's end, share used, charge in the core"""
    r = float(rM(M, ft)); m = (mu / 1e3 * r) ** 2; S, inf = solve(m, X, full); o = np.zeros((len(X), len(edges) - 1)); q = np.zeros((len(X), 6))
    for i, s in enumerate(S):
        a, d, pt, xe = cells(m, s, full, .9 * edges[0] / r); o[i] = ringmean(a * r, d, pt, edges) * M / 1e6
        if s[1] is None: q[i] = xe * r, xe * r, xe * r, 1, s[3], s[3]
        else: xc, x2 = s[1][:2]; q[i] = xc * r, x2 * r, xe * r, ell0(xc) / ell0(x2), s[3], ell0(xc) - 1
    return o, q, inf
