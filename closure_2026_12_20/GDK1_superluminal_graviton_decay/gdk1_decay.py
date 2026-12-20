#!/usr/bin/env python3
"""GDK1: vacuum Cherenkov / graviton decay of the new modes on SPC1's superluminal causal branch.

Charter FROZEN_CRITERIA.md; addenda CHARTER_ADDENDUM_A1.md (formulas, grids, rebinding) and CHARTER_ADDENDUM_A2.md
(route C uses C5's covariant docstring action). Route C's symbolic stage is gdk1_cubic.py (gdk1_cubic.pkl, C0 there).
C5 and LVUV1 are executed unedited (C5 cut at its H4 marker, outputs to devnull; LVUV1's UV-block slice); SPC1 and PFT1
are read from their committed json only. Information only; frozen v3s kappa = 1/2 FITTED; footings never pooled.

  OMP_NUM_THREADS=1 nice -n 10 python3 -B gdk1_decay.py [--mutate M1|M2|M3]
"""
import json, os, sys, time, pickle, resource, itertools
import multiprocessing as mpr

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
C5 = os.path.join(ROOT, "covariant_push_2026_10_22", "C5_health", "c5_health.py")
LV = os.path.join(ROOT, "closure_2026_12_19", "LVUV1_lorentz_violating_uv", "lvuv1_uv.py")
SPC1J = os.path.join(ROOT, "closure_2026_12_19", "SPC1_superluminal_branch_cherenkov", "spc1_results.json")
PFT1J = os.path.join(ROOT, "closure_2026_12_19", "PFT1_preferred_frame_tests", "pft1_results.json")
PKL = os.path.join(HERE, "gdk1_cubic.pkl")
MUT = sys.argv[sys.argv.index("--mutate") + 1] if "--mutate" in sys.argv else None
TAG = f"_MUTATE_{MUT}" if MUT else ""
OUTF = os.path.join(HERE, f"gdk1_decay{TAG}.out")
JSONF = os.path.join(HERE, f"gdk1_results{TAG}.json")
NPROC = 8

# ------------------------------------------------------------------ rebinding (A1 s7)
src = open(C5).read()
src = src[:src.index("# ------------------------------------------------------------------ H4")]
src = src.replace('OUT = os.path.join(HERE, f"c5_health{TAG}.out")', 'OUT = os.devnull')
src = src.replace('JSON = os.path.join(HERE, f"c5_health_results{TAG}.json")', 'JSON = os.devnull')
g = {"__name__": "c5lib", "__file__": C5}
os.environ.pop("C5_MUTATE", None)
_saved = sys.stdout; sys.stdout = open(os.devnull, "w")
exec(compile(src, C5, "exec"), g)
sys.stdout = _saved
mp, sp = g["mp"], g["sp"]
Mloc, FM, PN, w_s, k_s, PC, c_SI = g["Mloc"], g["FM"], g["PN"], g["w"], g["k"], g["PC"], g["c_SI"]
lv = open(LV).read()
_a, _b = lv.index("# =========================================================================== H3/H4"), lv.index("def mats_uv")
ns = dict(sp=sp, t_=g["t"], z_=g["z"], NAMES=g["NAMES"], quad_matrix=g["quad_matrix"], k=k_s, w=w_s, MUT=None, res={})
exec(compile(lv[_a:_b], LV, "exec"), ns)
dM, Lam_s, gLs, gFs = ns["dM"], ns["Lam"], ns["gL_s"], ns["gF_s"]
beta_s, eta_s, gL_c5, gF_c5 = g["beta"], g["eta"], g["gL"], g["gF"]
FLAT = {g["P0"]: 0, g["g"]: 0, g["muK"]: 0, g["xi"]: 1, g["W1"]: sp.Rational(1, 2), g["W2"]: 0}

DPS = 130                                       # A3 (was 60 in A1)
mp.mp.dps = DPS
FOOT = {"canonical": mp.mpf("9.360324825027975e-11"), "alt": mp.mpf("1.1312035414413022e-10")}
LSTAR = 24 * mp.mpf(PC)
LPL = mp.mpf("1.616255e-35")
G_L = (LPL / LSTAR) ** 2                       # G in L* units (hbar = c = 1)
MPL_EV = mp.mpf("1.22091e28")
HBARC = mp.mpf("1.973269804e-7")
def kL(E_eV): return mp.mpf(E_eV) * LSTAR / HBARC
K20 = kL("1e20"); KPL = MPL_EV * LSTAR / HBARC
if MUT == "M2":
    G_L = G_L * (MPL_EV / mp.mpf("1e12")) ** 2     # M_pl -> 1 TeV in the vertex normalisation
BETA, GAM = mp.mpf("1e-3"), mp.mpf(1) / 2
ETAS = [mp.mpf("0.99"), mp.mpf("0.9"), mp.mpf("0.5"), mp.mpf("0.25"), mp.mpf("0.1")]
if MUT == "M1": ETAS = [mp.mpf("1.25")]
CAND = ETAS[0]
YS = [mp.mpf(1), mp.mpf(999), mp.mpf("1e8")]
LAMS_EV = {"5.11e-3 eV": HBARC / mp.mpf("38.6e-6"), "1 eV": mp.mpf(1), "2.6 eV": mp.mpf("2.6")}
def grid(lo, hi, per=4):
    n = int(mp.floor(per * mp.log10(hi / lo))) + 1
    out = [lo * mp.mpf(10) ** (mp.mpf(i) / per) for i in range(n)]
    if out[-1] < hi * (1 - mp.mpf("1e-12")): out.append(hi)
    return out
KEFT = grid(mp.mpf("2.4e-9"), K20)
KZ3 = grid(mp.mpf("2.4e-9"), KPL)
THR = mp.mpf("1e-3")

lines, checks, res = [], [], {"mutate": MUT}
def log(s):
    print(s, flush=True); lines.append(s)
def check(cid, ok, val, thr):
    checks.append({"id": cid, "pass": bool(ok), "value": str(val), "threshold": thr})
    log(f"{cid} {'PASS' if ok else 'FAIL'}  {val}  [{thr}]")
def ns_(x, n=6): return mp.nstr(x, n)
T0 = time.time()
log(f"GDK1  mutate={MUT}  beta=1e-3 gamma_F=gamma_L=1/2 mu_K=0 L*=24 pc; eta/gamma_L {[ns_(e, 3) for e in ETAS]}; "
    f"G = {ns_(G_L, 5)} (L* units); k_L(1e20 eV) = {ns_(K20, 5)}; k(M_pl) = {ns_(KPL, 5)}")

# ------------------------------------------------------------------ dispersions
class Disp:
    """w(k), wp(k) = dw/dk, Fp(k) = dw^2/d(k^2), kinv(W) -> list of k >= 0 with w(k) = W, wmin, monotone flag."""
    monotone = True
    def wmin(self): return self.w(mp.mpf(0))

class Lin(Disp):
    def __init__(s, v): s.v = mp.mpf(v)
    def w(s, k): return s.v * k
    def wp(s, k): return s.v
    def Fp(s, k): return s.v ** 2
    def kinv(s, W): return [W / s.v] if W >= 0 else []

class VecEFT(Disp):
    def __init__(s, eta): s.eta, s.gF = eta * GAM, GAM
    def w(s, k): return mp.sqrt((1 + s.gF * k * k) / s.eta)
    def wp(s, k): return s.gF * k / (s.eta * s.w(k))
    def Fp(s, k): return s.gF / s.eta
    def wmin(s): return mp.sqrt(1 / s.eta)
    def kinv(s, W):
        K = (s.eta * W * W - 1) / s.gF
        return [mp.sqrt(K)] if K >= 0 else []

class ScaEFT(Disp):
    def __init__(s, eta): s.eta, s.gL, s.B = eta * GAM, GAM, (2 + 3 * BETA) / BETA
    def w(s, k):
        K = k * k; return mp.sqrt(s.gL * K * K / (s.eta * K + s.B))
    def Fp(s, k):
        K = k * k; return s.gL * K * (s.eta * K + 2 * s.B) / (s.eta * K + s.B) ** 2
    def wp(s, k):
        ww = s.w(k); return s.Fp(k) * k / ww if ww > 0 else mp.mpf(0)
    def kinv(s, W):
        if W < 0: return []
        W2 = W * W
        K = (s.eta * W2 + mp.sqrt(s.eta ** 2 * W2 * W2 + 4 * s.gL * s.B * W2)) / (2 * s.gL)
        return [mp.sqrt(K)]

def cubic_u(c):
    """positive root of u^3 + u = c (c >= 0), Newton from above"""
    if c <= 0: return mp.mpf(0)
    u = min(c, mp.cbrt(c))
    for _ in range(400):
        du = (u ** 3 + u - c) / (3 * u * u + 1)
        u -= du
        if abs(du) <= abs(u) * mp.mpf(10) ** (-DPS + 8): break
    return u

class TenZ3(Disp):
    def __init__(s, L): s.L = L
    def w(s, k): return mp.sqrt(k * k + k ** 6 / s.L ** 4)
    def Fp(s, k): return 1 + 3 * k ** 4 / s.L ** 4
    def wp(s, k): return s.Fp(k) * k / s.w(k) if k > 0 else mp.mpf(1)
    def kinv(s, W):
        if W < 0: return []
        return [mp.sqrt(s.L ** 2 * cubic_u(W * W / s.L ** 2))]

class VecZ3(Disp):
    def __init__(s, eta, L): s.eta, s.gF, s.L = eta * GAM, GAM, L
    def w(s, k): return mp.sqrt((1 + s.gF * k * k + s.gF * k ** 6 / s.L ** 4) / s.eta)
    def Fp(s, k): return s.gF * (1 + 3 * k ** 4 / s.L ** 4) / s.eta
    def wp(s, k): return s.Fp(k) * k / s.w(k)
    def wmin(s): return mp.sqrt(1 / s.eta)
    def kinv(s, W):
        c = (s.eta * W * W - 1) / s.gF
        if c < 0: return []
        return [mp.sqrt(s.L ** 2 * cubic_u(c / s.L ** 2))]

# scalar-sector factor of det(Mloc + dM) at the flat values (the factor of degree 4 in omega); built in C_D3 below
SCAL = {}
class ScaZ3(Disp):
    """branch 'L' (continuous with the EFT scalar) or 'U' (heavy lapse mode H) of the quadratic in W = omega^2"""
    def __init__(s, eta, L, br):
        s.eta, s.L, s.br = eta, L, br
        s.c = [f(eta * GAM, L) for f in SCAL["coef"]]            # callables of (eta, Lambda) -> callables of K
        s._scan()
    def roots(s, k):
        K = k * k
        a2, a1, a0 = (c(K) for c in s.c)
        D = a1 * a1 - 4 * a2 * a0
        if D < 0: D = mp.mpf(0)
        q = -(a1 + (1 if a1 >= 0 else -1) * mp.sqrt(D)) / 2
        r1, r2 = q / a2, a0 / q
        return (min(r1, r2), max(r1, r2))
    def w2(s, k): return s.roots(k)[0 if s.br == "L" else 1]
    def w(s, k):
        if k == 0: return mp.mpf(0) if s.br == "L" else mp.inf
        return mp.sqrt(max(s.w2(k), mp.mpf(0)))
    def Fp(s, k):
        K, W = k * k, s.w2(k)
        PK = sum(d(K) * W ** i for i, d in enumerate(s.dK))
        PW = sum(i * cc(K) * W ** (i - 1) for i, cc in enumerate(s.cl) if i > 0)
        return -PK / PW
    def wp(s, k): return s.Fp(k) * k / s.w(k)
    def _scan(s):
        # coefficient callables low -> high in W, and their K-derivatives
        s.cl = [s.c[2], s.c[1], s.c[0]]
        s.dK = [f(s.eta * GAM, s.L) for f in SCAL["dK"]]
        ks = grid(mp.mpf("1e-12"), mp.mpf("1e60"), 20)
        ws = [s.w(k_) for k_ in ks]
        s.ks, s.ws = ks, ws
        ext = [i for i in range(1, len(ws) - 1) if (ws[i] - ws[i - 1]) * (ws[i + 1] - ws[i]) < 0]
        s.monotone = not ext
        bnd = [0] + ext + [len(ws) - 1]
        s.segs = [(bnd[j], bnd[j + 1]) for j in range(len(bnd) - 1)]
        s.turn = [ks[i] for i in ext]
        s.wmin_ = min(ws) if s.br == "U" else mp.mpf(0)
    def wmin(s): return s.wmin_
    def _solve(s, i, W):
        a, b = mp.log(s.ks[i]), mp.log(s.ks[i + 1])
        f = lambda lk: mp.log(s.w(mp.exp(lk))) - mp.log(W)
        fa, fb = f(a), f(b)
        if fa == 0: return mp.exp(a)
        if fb == 0: return mp.exp(b)
        side = 0
        for _ in range(300):                                     # Illinois regula falsi in (log k, log w)
            m = (a * fb - b * fa) / (fb - fa); fm = f(m)
            if fm == 0 or abs(b - a) < mp.mpf(10) ** (-DPS + 12) * (1 + abs(m)): return mp.exp(m)
            if (fm < 0) == (fb < 0):
                b, fb = m, fm
                if side == -1: fa /= 2
                side = -1
            else:
                a, fa = m, fm
                if side == 1: fb /= 2
                side = 1
        return mp.exp(m)
    def kinv(s, W):
        ws, ks = s.ws, s.ks
        if W <= 0: return [mp.mpf(0)] if (W == 0 and s.br == "L") else []
        if s.br == "L" and W < ws[0]: return [ks[0] * mp.sqrt(W / ws[0])]
        if s.monotone:
            import bisect
            i = bisect.bisect_left(ws, W) - 1
            if i < 0 or i >= len(ws) - 1: return []
            return [s._solve(i, W)]
        import bisect
        sols = []
        for a, b in s.segs:
            lo, hi = min(ws[a], ws[b]), max(ws[a], ws[b])
            if not (lo <= W <= hi) or lo == hi: continue
            if ws[b] > ws[a]:
                i = a + bisect.bisect_left(ws[a:b + 1], W) - 1
            else:
                rv = ws[a:b + 1][::-1]
                i = b - (bisect.bisect_left(rv, W) - 1) - 1
            i = min(max(i, a), b - 1)
            sols.append(s._solve(i, W))
        return sols
    def w_range(s, a, b):
        """min and max of w on [a, b]"""
        wa, wb = s.w(a), s.w(b)
        lo, hi = min(wa, wb), max(wa, wb)
        for kt in s.turn:
            if a < kt < b:
                wt = s.w(kt); lo, hi = min(lo, wt), max(hi, wt)
        return lo, hi

def w_range(D, a, b):
    if isinstance(D, ScaZ3): return D.w_range(a, b)
    wa, wb = D.w(a), D.w(b); return min(wa, wb), max(wa, wb)

def unique_k(D, W):
    s = D.kinv(W)
    if len(s) == 1: return s[0], True
    if not s: return None, True
    return None, False

# ------------------------------------------------------------------ controls C_D (EFT) and C_D3 (z = 3)
Mflat = Mloc.subs(FLAT)
detE = sp.factor(Mflat.det(method="berkowitz"))
prod = (w_s ** 2 - k_s ** 2) ** 2 * (eta_s * w_s ** 2 - gF_c5 * k_s ** 2 - 1) ** 2 * \
       (w_s ** 2 * (eta_s * k_s ** 2 + (2 + 3 * beta_s) / beta_s) - gL_c5 * k_s ** 4)
ratioE = sp.cancel(detE / prod)
CD_ok = sp.simplify(sp.diff(ratioE, w_s)) == 0 and ratioE != 0
check("C_D", CD_ok, f"det(Mloc flat)/expected = {ratioE}", "omega-free, nonzero (EFT y = 0 dispersions of A1 s2)")

Mz3 = (Mflat + dM.subs({gLs: gL_c5, gFs: gF_c5}))
detZ = sp.factor(Mz3.det(method="berkowitz"))
num = sp.numer(sp.together(detZ))
facs = [f for f, e in sp.factor_list(num)[1] if f.has(w_s)]
degs = {f: sp.degree(f, w_s) for f in facs}
fT = [f for f in facs if degs[f] == 2 and not f.has(eta_s)]
fV = [f for f in facs if degs[f] == 2 and f.has(eta_s)]
fS = [f for f in facs if degs[f] == 4]
assert len(fT) == 1 and len(fV) == 1 and len(fS) == 1, facs
Kq, Wq = sp.symbols("Kq Wq", positive=True)
def toKW(f): return sp.expand(f.subs(w_s, sp.sqrt(Wq)).subs(k_s, sp.sqrt(Kq)))
fTk, fVk, fSk = toKW(fT[0]), toKW(fV[0]), toKW(fS[0])
# Lambda -> infinity limits must be the EFT factors
def lim_ok(fz, fe):
    lead = sp.Poly(fz, Lam_s).LC()
    return sp.simplify(sp.cancel(lead / toKW(fe)).diff(Wq)) == 0
CD3_ok = (lim_ok(fTk, w_s ** 2 - k_s ** 2) and lim_ok(fVk, eta_s * w_s ** 2 - gF_c5 * k_s ** 2 - 1)
          and lim_ok(fSk, w_s ** 2 * (eta_s * k_s ** 2 + (2 + 3 * beta_s) / beta_s) - gL_c5 * k_s ** 4))
tens_ok = sp.simplify(sp.solve(fTk, Wq)[0] - (Kq + Kq ** 3 / Lam_s ** 4)) == 0
vec_ok = sp.simplify(sp.solve(fVk, Wq)[0] - (1 + gF_c5 * Kq + gF_c5 * Kq ** 3 / Lam_s ** 4) / eta_s) == 0
check("C_D3", CD3_ok and tens_ok and vec_ok,
      f"z = 3 factors: tensor W = K + K^3/L^4 {tens_ok}; vector eta W = 1 + gF K + gF K^3/L^4 {vec_ok}; "
      f"scalar factor quadratic in W; Lambda -> inf limits equal EFT factors {CD3_ok}", "all true")
polyS = sp.Poly(fSk, Wq)
cS = [polyS.coeff_monomial(Wq ** i) for i in (2, 1, 0)]
subsP = {beta_s: sp.Rational(1, 1000), gL_c5: sp.Rational(1, 2), gF_c5: sp.Rational(1, 2)}
_LC = [sp.lambdify([eta_s, Lam_s, Kq], c.subs(subsP), "mpmath") for c in cS]
_LD = [sp.lambdify([eta_s, Lam_s, Kq], sp.diff(c.subs(subsP), Kq), "mpmath") for c in (cS[2], cS[1], cS[0])]
SCAL["coef"] = [(lambda f: (lambda eta, L: (lambda K: f(eta, L, K))))(f_) for f_ in _LC]
SCAL["dK"] = [(lambda f: (lambda eta, L: (lambda K: f(eta, L, K))))(f_) for f_ in _LD]
res["z3_dispersions"] = {"tensor": "omega^2 = k^2 + k^6/Lambda^4", "vector": "eta omega^2 = 1 + gF k^2 + gF k^6/Lambda^4",
                         "scalar_factor_coefficients_W2_W1_W0": [str(c) for c in cS]}

# ------------------------------------------------------------------ route U (A1 s3)
def qscan(qcap):
    """400 log-spaced values in (0, qcap]; lower end min(qcap 1e-15, 1e-12) so soft emission is seen at every k"""
    lo = min(qcap * mp.mpf("1e-15"), mp.mpf("1e-12"))
    r = mp.log10(qcap / lo)
    return [lo * mp.mpf(10) ** (r * mp.mpf(i) / 399) for i in range(400)]

class NonUnique(Exception):
    pass

def emit_integrand(X, Y, T, k, q, energy, vertex=True):
    """route U integrand at graviton momentum q for X(k) -> Y(k') + T(q); returns (value, ok) ; ok False = non-unique k'"""
    WY = X.w(k) - T.w(q)
    if WY < Y.wmin(): return mp.mpf(0), True
    kp, uniq = unique_k(Y, WY)
    if not uniq: raise NonUnique()
    if kp is None: return mp.mpf(0), True
    c = (k * k + q * q - kp * kp) / (2 * k * q)
    if abs(c) > 1: return mp.mpf(0), True
    s4 = (1 - c * c) ** 2
    V = (X.Fp(k) + Y.Fp(kp)) / 2 if vertex else mp.mpf(1)
    wy, wpy = Y.w(kp), Y.wp(kp)
    if wy == 0 or wpy == 0: return mp.mpf(0), True
    val = V * V * s4 * (q / T.w(q)) * kp / (wpy * wy)
    return (val * T.w(q) if energy else val), True

def open_set(f, lo_pts):
    """intervals where f(q) != 0, from a scan, endpoints refined by bisection"""
    vals = [(q, f(q)) for q in lo_pts]
    ivs, cur = [], None
    for i, (q, v) in enumerate(vals):
        nz = v != 0
        if nz and cur is None:
            a = vals[i - 1][0] if i > 0 else q / 2
            cur = [a, q]
        if nz: cur[1] = q
        if not nz and cur is not None:
            cur[1] = q; ivs.append(cur); cur = None
    if cur is not None: ivs.append(cur)
    return ivs

def qcap_of(X, T, k):
    W = X.w(k)
    s = T.kinv(W)
    return max(s) if s else None

def rate_emit(X, Y, T, k):
    """route U: (dN/dt, dE/dt) for X(k) -> Y + T, prefactor G k^3 / w_X(k); None if a non-unique inverse occurs"""
    qc = qcap_of(X, T, k)
    if qc is None or qc <= 0: return mp.mpf(0), mp.mpf(0), True
    bad = [False]
    def fN(q):
        v, ok = emit_integrand(X, Y, T, k, q, False)
        return v
    try:
        ivs = open_set(fN, qscan(qc))
    except NonUnique:
        return None, None, False
    if not ivs: return mp.mpf(0), mp.mpf(0), True
    pre = G_L * k ** 3 / X.w(k)
    try:
        N_ = sum(mp.quad(fN, [a, b]) for a, b in ivs)
        E_ = sum(mp.quad(lambda q: emit_integrand(X, Y, T, k, q, True)[0], [a, b]) for a, b in ivs)
    except NonUnique:
        return None, None, False
    return pre * N_, pre * E_, True

def rate_cross(T, Y, q):
    """route U crossing: T(q) -> Y(k1) + Y(k2), dN/dt (A1 s3)"""
    WT = T.w(q)
    if WT < 2 * Y.wmin(): return mp.mpf(0), True
    s = Y.kinv(WT - Y.wmin())
    if not s: return mp.mpf(0), True
    k1c = max(s)
    bad = [False]
    def f(k1):
        W2 = WT - Y.w(k1)
        if W2 < Y.wmin(): return mp.mpf(0)
        k2, uniq = unique_k(Y, W2)
        if not uniq: raise NonUnique()
        if k2 is None or k1 == 0: return mp.mpf(0)
        c = (q * q + k1 * k1 - k2 * k2) / (2 * q * k1)
        if abs(c) > 1: return mp.mpf(0)
        V = (Y.Fp(k1) + Y.Fp(k2)) / 2
        w1, w2, wp2 = Y.w(k1), Y.w(k2), Y.wp(k2)
        if w1 == 0 or w2 == 0 or wp2 == 0: return mp.mpf(0)
        return V * V * k1 ** 5 * k2 * (1 - c * c) ** 2 / (4 * WT * q * w1 * w2 * wp2)
    try:
        ivs = open_set(f, qscan(k1c))
        if not ivs: return mp.mpf(0), True
        return G_L * sum(mp.quad(f, [a, b]) for a, b in ivs), True
    except NonUnique:
        return None, False

def is_open(X, Y, Z, k):
    """G1: is X(k) -> Y + Z kinematically open? scan Z's momentum p in (0, pcap]; open iff some p has
    w_X(k) - w_Z(p) in the range of w_Y over [|k - p|, k + p] (intermediate-value form of 'the q-set is non-empty')"""
    W = X.w(k)
    s = Z.kinv(W - Y.wmin()) if W - Y.wmin() >= Z.wmin() else []
    if not s: return False
    for p in qscan(max(s)):
        r = W - Z.w(p)
        if r < Y.wmin(): continue
        lo, hi = w_range(Y, abs(k - p), k + p)
        if lo < r < hi: return True                              # strict: a collinear boundary has no phase space
    return False

# ------------------------------------------------------------------ C_U: Moore-Nelson eq. (6)
class SlowT(Disp):
    def __init__(s, n): s.n = n
    def w(s, q): return q / s.n
    def wp(s, q): return 1 / s.n
    def Fp(s, q): return 1 / s.n ** 2
    def kinv(s, W): return [W * s.n] if W >= 0 else []
cu = {}
for nm1 in ("1e-3", "1e-4"):
    n_ = 1 + mp.mpf(nm1)
    Gsave = G_L
    G_L = mp.mpf(1)
    N_, E_, _ = rate_emit(Lin(1), Lin(1), SlowT(n_), mp.mpf(1))
    G_L = Gsave
    cu[nm1] = E_ / ((n_ - 1) ** 2 / 3)
CU_ok = abs(cu["1e-3"] - 1) < mp.mpf("0.01")
check("C_U", CU_ok, f"code dE/dt / (G p^4 (n-1)^2/3): n-1 = 1e-3: {ns_(cu['1e-3'], 8)}; n-1 = 1e-4 (info): "
      f"{ns_(cu['1e-4'], 8)}", "Moore-Nelson eq. (6) within 1% at n-1 = 1e-3")
res["C_U"] = {k_: ns_(v_, 10) for k_, v_ in cu.items()}

# ------------------------------------------------------------------ mode sets
def eft_modes(eta): return {"T": Lin(1), "V": VecEFT(eta), "S": ScaEFT(eta)}
_ZC = {}
def z3_modes(eta, L):
    key = (str(eta), str(L))
    if key not in _ZC:
        _ZC[key] = {"T": TenZ3(L), "V": VecZ3(eta, L), "S": ScaZ3(eta, L, "L"), "H": ScaZ3(eta, L, "U")}
    return _ZC[key]
def front(foot, y, eta):
    a0L = FOOT[foot] * LSTAR / mp.mpf(c_SI) ** 2
    u0 = a0L * y / (1 + y)
    Dl = 1 + 4 * eta * GAM * u0 ** 2
    return mp.sqrt(GAM / (eta * GAM)), mp.sqrt(GAM * Dl / (eta * GAM))
def surr_modes(foot, y, eta):
    vV, vS = front(foot, y, eta)
    return {"T": Lin(1), "V": Lin(vV), "S": Lin(vS)}

SPECIES_EFT = ["T", "V", "S"]
ORDER = "SVHT"
def lab(X, Y, Z):
    a, b = sorted([Y, Z], key=ORDER.index)
    return f"{X}->{a}+{b}"
def channels(spec):
    out = []
    for X in spec:
        for Y, Z in itertools.combinations_with_replacement(spec, 2):
            out.append((X, Y, Z))
    return out

# ------------------------------------------------------------------ workers
def w_open(task):
    kind, key, eta, L, ki = task
    if kind == "eft": M = eft_modes(eta); kk = KEFT[ki]
    elif kind == "z3": M = z3_modes(eta, L); kk = KZ3[ki]
    else: M = surr_modes(key[0], key[1], eta); kk = KEFT[ki]
    sp_ = list(M)
    return task, {lab(X, Y, Z): is_open(M[X], M[Y], M[Z], kk) for X, Y, Z in channels(sp_)}

def w_rate(task):
    kind, key, eta, L, ki, ch = task
    if kind == "eft": M = eft_modes(eta); kk = KEFT[ki]
    elif kind == "z3": M = z3_modes(eta, L); kk = KZ3[ki]
    else: M = surr_modes(key[0], key[1], eta); kk = KEFT[ki]
    X, Y, Z = ch
    try:
        if X != "T" and Y == X and Z == "T":
            N_, E_, ok = rate_emit(M[X], M[Y], M["T"], kk)
            if not ok: return task, {"NE": "non-unique final momentum (non-monotone dispersion)"}
            Gm = max(N_, E_ / M[X].w(kk))
        elif X == "T" and Y == Z:
            if Y == "T":
                N_, E_, ok = rate_emit(M["T"], M["T"], M["T"], kk)
                if not ok: return task, {"NE": "non-unique"}
                Gm = max(N_, E_ / M["T"].w(kk))
            else:
                Gm, ok = rate_cross(M["T"], M[Y], kk)
                if not ok: return task, {"NE": "non-unique final momentum (non-monotone dispersion)"}
        else:
            return task, {"NE": "no route U vertex"}
    except Exception as e:                                       # noqa
        return task, {"NE": f"error {type(e).__name__}: {e}"}
    W = M[X].w(kk)
    zero_open = Gm == 0 and is_open(M[X], M[Y], M[Z], kk)        # open by G1 but no support found by the q scan
    return task, {"G": Gm, "G_over_w": Gm / W, "w": W, "transplanckian": W * HBARC / LSTAR > MPL_EV,
                  "zero_but_open": zero_open}

def pool_map(f, tasks, chunks=4):
    with mpr.get_context("fork").Pool(NPROC) as pool:
        return pool.map(f, tasks, chunksize=chunks)

# ------------------------------------------------------------------ G1 kinematics
def table_runs(kind, keys, etas, Ls, ks):
    tasks = [(kind, key, e, L, i) for key in keys for e in etas for L in Ls for i in range(len(ks))]
    out = pool_map(w_open, tasks)
    tab = {}
    for (kd, key, e, L, i), d_ in out:
        for ch, o in d_.items():
            tab.setdefault((str(key), ns_(e, 4), ns_(L, 5) if L is not None else "-", ch), []).append((i, o))
    return tab
def intervals(lst, ks):
    lst = sorted(lst); ivs, cur = [], None
    for i, o in lst:
        if o and cur is None: cur = [i, i]
        elif o: cur[1] = i
        elif cur is not None: ivs.append(cur); cur = None
    if cur is not None: ivs.append(cur)
    return [f"[{ns_(ks[a], 3)}, {ns_(ks[b], 3)}]" for a, b in ivs]

log("G1: kinematics (EFT y = 0)")
tabE = table_runs("eft", ["y=0"], ETAS, [None], KEFT)
G1 = {"eft_y0": {}, "surrogate": {}, "z3": {}}
for (key, e, L, ch), lst in sorted(tabE.items()):
    iv = intervals(lst, KEFT)
    G1["eft_y0"].setdefault(e, {})[ch] = iv
for e in G1["eft_y0"]:
    log(f"  eta/gL={e}: " + "; ".join(f"{ch} {iv if iv else 'closed'}" for ch, iv in G1["eft_y0"][e].items()))
log(f"G1: kinematics (linear front-speed surrogate, y in {{1, 999, 1e8}}, per footing)  [{time.time() - T0:.0f} s]")
surr_keys = [(f, y) for f in FOOT for y in YS]
tabS = table_runs("surr", surr_keys, ETAS, [None], KEFT)
for (key, e, L, ch), lst in sorted(tabS.items()):
    G1["surrogate"].setdefault(key, {}).setdefault(e, {})[ch] = intervals(lst, KEFT)
LAMS = {ln: lv_ * LSTAR / HBARC for ln, lv_ in LAMS_EV.items()}
if MUT not in ("M1", "M3"):
    log(f"G1: kinematics (z = 3, y = 0)  [{time.time() - T0:.0f} s]")
    for ln, Lv in LAMS.items():
        tabZ = table_runs("z3", [ln], ETAS, [Lv], KZ3)
        for (key, e, L, ch), lst in sorted(tabZ.items()):
            G1["z3"].setdefault(ln, {}).setdefault(e, {})[ch] = intervals(lst, KZ3)
        mono = {ns_(e_, 4): {b: z3_modes(e_, Lv)[b].monotone for b in ("S", "H")} for e_ in ETAS}
        G1["z3"][ln]["monotone"] = mono
        log(f"  Lambda {ln}: monotone branches {mono}")
res["G1"] = G1
G1_ok = bool(G1["eft_y0"]) and len(G1["surrogate"]) == len(surr_keys) and (MUT in ("M1", "M3") or len(G1["z3"]) == 3)
e_closed = all(not iv for e in G1["eft_y0"] for ch, iv in G1["eft_y0"][e].items() if ch.startswith("T->") and "T" not in ch[3:])
log(f"  G1(e) EFT y = 0, T -> two new modes: {'closed everywhere' if e_closed else 'OPEN somewhere (see table)'}")
check("G1", G1_ok, f"tables computed: EFT y=0 {len(G1['eft_y0'])} eta; surrogate {len(G1['surrogate'])} (footing, y); "
      f"z=3 {len(G1['z3'])} Lambda", "table on both footings at the candidate and every window eta")

if MUT == "M1":
    abc = [("y=0", e, ch, iv) for e in G1["eft_y0"] for ch, iv in G1["eft_y0"][e].items()
           if ch in ("S->S+T", "V->V+T", "S->V+T", "V->S+T") and iv] + \
          [(key, e, ch, iv) for key in G1["surrogate"] for e in G1["surrogate"][key]
           for ch, iv in G1["surrogate"][key][e].items() if ch in ("S->S+T", "V->V+T", "S->V+T", "V->S+T") and iv]
    bite = not abc
    log(f"M1 (eta = 1.25 gamma_L): channels (a)-(c) open cells: {abc[:6]}; registered bite = all closed: {bite}")
    res["M1_bite"] = bite

# ------------------------------------------------------------------ G2 route U rates
def run_rates(kind, keys, etas, Ls, ks, chans):
    tasks = []
    for key in keys:
        for e in etas:
            for L in Ls:
                tabkey = (str(key), ns_(e, 4))
                for ch in chans:
                    tasks.append((kind, key, e, L, None, ch))
    full = [(kind, key, e, L, i, ch) for (kind, key, e, L, _, ch) in tasks for i in range(len(ks))]
    return pool_map(w_rate, full, 8)

rows, ne_cells, info_rows, worst = [], [], [], {"G_over_w": mp.mpf(0)}
def collect(out, kind, ks):
    for (kd, key, e, L, i, ch), r in out:
        kind_ = "z3-info" if (kind == "z3" and ch == ("T", "T", "T")) else kind  # A1 s5: information row
        cell = {"kind": kind_, "key": str(key), "eta": ns_(e, 4), "Lambda": ns_(L, 5) if L is not None else "-",
                "channel": lab(*ch), "k": ns_(ks[i], 5)}
        if "NE" in r:
            cell["NE"] = r["NE"]; ne_cells.append(cell); continue
        cell.update({"G_over_w": r["G_over_w"], "transplanckian": r["transplanckian"], "zero_but_open": r["zero_but_open"]})
        if kind_ == "z3-info":
            info_rows.append(cell); continue
        rows.append(cell)
        if r["G_over_w"] > worst["G_over_w"]: worst.update(cell)

if MUT not in ("M1", "M3"):
    CH_U = [("S", "S", "T"), ("V", "V", "T"), ("T", "S", "S"), ("T", "V", "V")]
    log(f"G2: route U rates, EFT y = 0  [{time.time() - T0:.0f} s]")
    collect(run_rates("eft", ["y=0"], ETAS, [None], KEFT, CH_U), "eft", KEFT)
    if MUT != "M2":
        log(f"G2: route U rates, surrogate  [{time.time() - T0:.0f} s]")
        collect(run_rates("surr", surr_keys, ETAS, [None], KEFT, [("S", "S", "T"), ("V", "V", "T")]), "surr", KEFT)
        log(f"G2: route U rates, z = 3  [{time.time() - T0:.0f} s]")
        CH_Z = [("S", "S", "T"), ("V", "V", "T"), ("H", "H", "T"), ("T", "S", "S"), ("T", "V", "V"), ("T", "H", "H"),
                ("T", "T", "T")]
        for ln, Lv in LAMS.items():
            collect(run_rates("z3", [ln], ETAS, [Lv], KZ3, CH_Z), "z3", KZ3)

# ------------------------------------------------------------------ route C (A1 s4, A2)
RC = {"available": False}
if MUT not in ("M1", "M2", "M3"):
    pk = pickle.load(open(PKL, "rb"))
    RC["available"] = bool(pk["C0_pass"])
    check("C0", pk["C0_pass"], f"gdk1_cubic: order-2 part equals C5 Mloc (flat), cpu {pk['cpu_s']:.0f} s",
          "all 100 entries equal")
    MONO = []
    for cstr, m in pk["mono_tau0"] + pk["mono_tau1"]:
        f_ = sp.lambdify([beta_s, eta_s, gL_c5, gF_c5], sp.sympify(cstr, locals={"beta": beta_s, "eta": eta_s,
                         "gamma_L": gL_c5, "gamma_F": gF_c5}), "mpmath")
        MONO.append((f_, m))
    IDX = {"n": 0, "Nx": 1, "Ny": 2, "Nz": 3, "zeta": 4, "hp": 5, "hx": 6, "px": 7, "py": 8, "pz": 9}
    BLOCK = {"S": [0, 3, 4, 9], "Vx": [1, 7], "Vy": [2, 8], "Tp": [5], "Tx": [6]}

    def c5_mats(eta, kk):
        par = dict(P0=0, g=0, mu_K=0, xi=1, W1=mp.mpf(1) / 2, W2=0, beta=BETA, eta=eta * GAM, gamma_L=GAM, gamma_F=GAM,
                   theta=0, k=kk)
        a = [mp.mpf(par[nm]) for nm in PN]
        return [mp.matrix(f(*a).tolist()) for f in FM]

    def pol_z(eta, kind, kk, W):
        """Krein-normalised polarisation (10 complex) along z: e^dag dM/dw e = 2w"""
        Ms = c5_mats(eta, kk)
        A = Ms[0] + W * Ms[1] + W * W * Ms[2]
        dMw = Ms[1] + 2 * W * Ms[2]
        bl = BLOCK[kind]
        off = max([abs(A[i, j]) for i in bl for j in range(10) if j not in bl] + [mp.mpf(0)])
        sub = mp.matrix([[A[i, j] for j in bl] for i in bl])
        if len(bl) == 1:
            v = [mp.mpf(1)]
        else:
            U, Sv, Vm = mp.svd_c(sub)
            Vh = Vm.transpose_conj()
            j = min(range(len(bl)), key=lambda i_: Sv[i_])
            v = [Vh[i, j] for i in range(len(bl))]
        e = [mp.mpc(0)] * 10
        for i, b in enumerate(bl): e[b] = v[i]
        kr = mp.re(sum(mp.conj(e[i]) * dMw[i, j] * e[j] for i in range(10) for j in range(10)))
        sc = mp.sqrt(2 * W / abs(kr))
        return [x_ * sc for x_ in e], kr, off

    def rot_y(al):
        c, s = mp.cos(al), mp.sin(al)
        return [[c, 0, s], [0, 1, 0], [-s, 0, c]]
    def rotate_pol(e, R):
        e = list(e)
        for trip in ((1, 2, 3), (7, 8, 9)):
            v = [e[i] for i in trip]
            nv = [sum(R[a][b] * v[b] for b in range(3)) for a in range(3)]
            for a, i in enumerate(trip): e[i] = nv[a]
        return e
    def matvec(R, v): return [sum(R[a][b] * v[b] for b in range(3)) for a in range(3)]

    def amplitude(par, legs):
        """legs: list of (e10, kvec3, w, incoming); sum over monomials and the 6 leg assignments"""
        Mtot = mp.mpc(0)
        facs = []
        for e, kv, W, inc in legs:
            sgn = 1 if inc else -1
            ee = e if inc else [mp.conj(x_) for x_ in e]
            facs.append((ee, -1j * sgn * W, [1j * sgn * kv[0], 1j * sgn * kv[1], 1j * sgn * kv[2]]))
        for f_, m in MONO:
            cval = f_(*par)
            if cval == 0: continue
            acc = mp.mpc(0)
            for perm in itertools.permutations(range(3)):
                pr = mp.mpc(1)
                for slot, li in enumerate(perm):
                    fi, nt, nx, ny, nz = m[slot]
                    ee, dt, dk = facs[li]
                    pr *= ee[fi] * dt ** nt * dk[0] ** nx * dk[1] ** ny * dk[2] ** nz
                    if pr == 0: break
                acc += pr
            Mtot += cval * acc
        return Mtot

    POLS = {"S": ["S"], "V": ["Vx", "Vy"], "T": ["Tp", "Tx"]}
    AMP_DPS = 50
    def sum_M2(eta, X, Y, Z, k, k1v, k2v):
        """sum over pols of |M|^2 averaged over X's pols; X along z (or the graviton along z, A1 s4)"""
        par = [BETA, eta * GAM, GAM, GAM]
        Mods = eft_modes(eta)
        kX = [mp.mpf(0), mp.mpf(0), k]
        mom = {"X": kX, "Y": k1v, "Z": k2v}
        spec = {"X": X, "Y": Y, "Z": Z}
        R = rot_y(0)
        gl = [lb for lb in ("X", "Y", "Z") if spec[lb] == "T"]
        if gl:
            v = mom[gl[0]]; al = mp.atan2(v[0], v[2]); R = rot_y(-al)
        mom = {lb: matvec(R, mom[lb]) for lb in mom}
        legpols = {}
        for lb in ("X", "Y", "Z"):
            kv = mom[lb]; kk = mp.sqrt(sum(c * c for c in kv)); W = Mods[spec[lb]].w(kk)
            Rl = rot_y(mp.atan2(kv[0], kv[2]))
            pl = []
            for pk_ in POLS[spec[lb]]:
                e, kr, off = pol_z(eta, pk_, kk, W)
                if spec[lb] != "T": e = rotate_pol(e, Rl)
                pl.append((e, kv, W, lb == "X"))
            legpols[lb] = pl
        tot = mp.mpf(0)
        for lX in legpols["X"]:
            for lY in legpols["Y"]:
                for lZ in legpols["Z"]:
                    with mp.workdps(AMP_DPS):                    # A1 s4 / A3: amplitudes at dps 50
                        tot += abs(amplitude(par, [lX, lY, lZ])) ** 2
        return tot / len(POLS[X])

    def rate_C(eta, X, Y, Z, k):
        """route C dN/dt (code units x 4 pi G): integrate over Y's momentum (the graviton's if Y is T, A1 s4)"""
        Mods = eft_modes(eta)
        if Z == "T" and Y != "T": Y, Z, swap = Z, Y, True
        DX, DY, DZ = Mods[X], Mods[Y], Mods[Z]
        WX = DX.w(k)
        s = DY.kinv(WX - DZ.wmin()) if WX - DZ.wmin() >= DY.wmin() else []
        if not s: return mp.mpf(0)
        def kin(k1):
            W2 = WX - DY.w(k1)
            if W2 < DZ.wmin() or k1 == 0: return None
            k2s = DZ.kinv(W2)
            if not k2s: return None
            k2 = k2s[0]
            c = (k * k + k1 * k1 - k2 * k2) / (2 * k * k1)
            if abs(c) > 1: return None
            return k2, c
        def f(k1):
            r_ = kin(k1)
            if r_ is None: return mp.mpf(0)
            k2, c = r_
            sn = mp.sqrt(1 - c * c)
            k1v = [k1 * sn, mp.mpf(0), k1 * c]
            k2v = [-k1 * sn, mp.mpf(0), k - k1 * c]
            m2 = sum_M2(eta, X, Y, Z, k, k1v, k2v)
            return k1 * k2 * m2 / (16 * mp.pi * WX * DY.w(k1) * DZ.w(k2) * DZ.wp(k2) * k)
        ivs = open_set(lambda k1: mp.mpf(0) if kin(k1) is None else mp.mpf(1), qscan(max(s)))
        sym = mp.mpf(1) / 2 if Y == Z else 1
        return 4 * mp.pi * G_L * sym * sum(mp.quad(f, [a, b], maxdegree=4) for a, b in ivs)

    def w_rc(task):
        eta, X, Y, Z, k = task
        try:
            return task, rate_C(eta, X, Y, Z, k)
        except Exception as e:                                   # noqa
            return task, f"error {type(e).__name__}: {e}"

    log(f"route C: G3 and internal channels  [{time.time() - T0:.0f} s]")
    # polarisation sanity: Krein positive and block decoupling
    pchk = []
    for e_ in ETAS:
        for kind, W_of in (("S", lambda kk: ScaEFT(e_).w(kk)), ("Vx", lambda kk: VecEFT(e_).w(kk)), ("Tp", lambda kk: kk)):
            e, kr, off = pol_z(e_, kind, mp.mpf(1000), W_of(mp.mpf(1000)))
            pchk.append((ns_(e_, 3), kind, ns_(kr, 5), ns_(off, 3)))
    res["routeC_pol_check"] = pchk
    log(f"  polarisations at kL*=1e3 (eta, block, Krein before scaling, max off-block entry): {pchk[:6]} ...")
    G3pts = [(e_, X, Y, Z, mp.mpf(10) ** p) for e_ in (ETAS[0], mp.mpf("0.5")) if e_ in ETAS or True
             for (X, Y, Z) in (("S", "S", "T"), ("V", "V", "T"), ("S", "V", "T"), ("V", "S", "T")) for p in (3, 4, 5)]
    # internal (d) and (e) channels open in G1 (EFT y = 0): up to 12 log-spaced open grid points per channel and eta.
    # Channels with two graviton legs (S -> T + T, V -> T + T, T -> S + T, T -> V + T, T -> T + T) cannot be built:
    # C5's spatial matrix carries TT polarisations only along z, so two non-collinear gravitons have no representation;
    # they are NOT EVALUABLE in route C (and have no route U vertex).
    internal = [("S", "S", "S"), ("S", "S", "V"), ("S", "V", "V"), ("V", "V", "V"), ("V", "S", "V"), ("V", "S", "S"),
                ("T", "S", "S"), ("T", "V", "V"), ("T", "S", "V")]
    for e_ in ETAS:
        for X, Y, Z in (("S", "T", "T"), ("V", "T", "T"), ("T", "S", "T"), ("T", "V", "T")):
            lst = sorted(tabE.get(("y=0", ns_(e_, 4), "-", lab(X, Y, Z)), []))
            for i, o in lst:
                if o:
                    ne_cells.append({"kind": "eft-routeC", "key": "y=0", "eta": ns_(e_, 4), "Lambda": "-",
                                     "channel": lab(X, Y, Z), "k": ns_(KEFT[i], 5),
                                     "NE": "two graviton legs: no route U vertex; C5's field basis has TT only along z"})
    ipts = []
    for e_ in ETAS:
        for X, Y, Z in internal:
            lst = sorted(tabE.get(("y=0", ns_(e_, 4), "-", lab(X, Y, Z)), []))
            op = [i for i, o in lst if o]
            if not op: continue
            sel = sorted(set(op[int(round(j * (len(op) - 1) / 11))] for j in range(12))) if len(op) > 12 else op
            ipts += [(e_, X, Y, Z, KEFT[i]) for i in sel]
    outC = pool_map(w_rc, G3pts + ipts, 1)
    RC["G3"], RC["internal"] = [], []
    UC = {}
    for (e_, X, Y, Z, kk), r in outC:
        row = {"eta": ns_(e_, 4), "channel": lab(X, Y, Z), "k": ns_(kk, 4), "XYZ": (X, Y, Z)}
        if isinstance(r, str):
            row["NE"] = r
        else:
            row["G_C"] = r; row["G_C_over_w"] = r / eft_modes(e_)[X].w(kk)
        ((RC["G3"]) if (e_, X, Y, Z, kk) in G3pts else RC["internal"]).append(row)
    # route U at the G3 points
    g3ok, g3rows = True, []
    for row in RC["G3"]:
        e_ = mp.mpf(row["eta"]); X, Y, Z = row.pop("XYZ"); kk = mp.mpf(row["k"])
        M_ = eft_modes(e_)
        if X == Y:
            N_, E_, _ = rate_emit(M_[X], M_[Y], M_["T"], kk); GU = N_
        else:
            GU = mp.mpf(0)
        row["G_U"] = GU
        if "G_C" in row and GU > 0:
            row["ratio_C_over_U"] = row["G_C"] / GU
            if e_ == CAND and not (mp.mpf(1) / 3 <= row["ratio_C_over_U"] <= 3): g3ok = False
        g3rows.append(row)
        log(f"  G3 eta={row['eta']} {row['channel']} kL*={row['k']}: G_C={ns_(row.get('G_C', mp.nan), 5)} "
            f"G_U={ns_(GU, 5)} ratio={ns_(row.get('ratio_C_over_U', mp.nan), 5)} {row.get('NE', '')}")
    cand_ab = [r_ for r_ in g3rows if mp.mpf(r_["eta"]) == CAND and r_["channel"] in ("S->S+T", "V->V+T")]
    G3_ok = g3ok and all("ratio_C_over_U" in r_ for r_ in cand_ab)
    check("G3", G3_ok, f"candidate (a),(b) ratios {[ns_(r_.get('ratio_C_over_U', mp.nan), 4) for r_ in cand_ab]}",
          "Gamma_C/Gamma_U in [1/3, 3] at kL* = 1e3, 1e4, 1e5")
    for row in RC["internal"]:
        cell = {"kind": "eft-routeC", "key": "y=0", "eta": row["eta"], "Lambda": "-", "channel": row["channel"],
                "k": row["k"]}
        if "NE" in row:
            cell["NE"] = row["NE"]; ne_cells.append(cell); continue
        cell["G_over_w"] = row["G_C_over_w"]; cell["transplanckian"] = False
        rows.append(cell)
        if row["G_C_over_w"] > worst["G_over_w"]: worst.update(cell)
    # if G3 fails, the larger rate is used in G2 for (a), (b) at the G3 points (charter G3)
    for row in g3rows:
        if "G_C" in row:
            cell = {"kind": "eft-routeC-G3", "key": "y=0", "eta": row["eta"], "Lambda": "-", "channel": row["channel"],
                    "k": row["k"], "G_over_w": max(row["G_C"], row["G_U"]) / eft_modes(mp.mpf(row["eta"]))[
                        row["channel"][0]].w(mp.mpf(row["k"])), "transplanckian": False}
            rows.append(cell)
            if cell["G_over_w"] > worst["G_over_w"]: worst.update(cell)
    RC["G3"] = g3rows
    # dps 100 repeat at one point per G3 channel (information)
    rep = []
    for X, Y, Z in (("S", "S", "T"), ("V", "V", "T")):
        a1_ = rate_C(CAND, X, Y, Z, mp.mpf(1000))
        AMP_DPS = 100; a2_ = rate_C(CAND, X, Y, Z, mp.mpf(1000)); AMP_DPS = 50
        rep.append((f"{X}->{Y}+{Z}", ns_(abs(a2_ / a1_ - 1), 3)))
    RC["dps100_rel_change"] = rep
    log(f"  route C dps 100 repeat (rel change): {rep}")
res["routeC"] = RC

# ------------------------------------------------------------------ G2 grade
if MUT not in ("M1", "M3"):
    fail = [r_ for r_ in rows if r_["G_over_w"] >= THR]
    G2_ok = not fail
    res["G2"] = {"n_graded_cells": len(rows), "n_NE_cells": len(ne_cells), "worst": {k_: (ns_(v_, 6) if isinstance(
        v_, mp.mpf) else v_) for k_, v_ in worst.items()}, "n_fail": len(fail),
        "fail_sample": [{k_: (ns_(v_, 5) if isinstance(v_, mp.mpf) else v_) for k_, v_ in r_.items()} for r_ in fail[:20]],
        "NE_summary": sorted({(c_["kind"], c_["channel"], c_["NE"][:60]) for c_ in ne_cells}),
        "n_zero_but_open": sum(1 for r_ in rows if r_.get("zero_but_open")),
        "zero_but_open_sample": [(r_["kind"], r_["channel"], r_["eta"], r_["k"]) for r_ in rows if r_.get("zero_but_open")][:20],
        "n_transplanckian_cells": sum(1 for r_ in rows if r_.get("transplanckian"))}
    by = {}
    for r_ in rows:
        kk = (r_["kind"], r_["key"], r_["Lambda"], r_["channel"])
        if r_["G_over_w"] > by.get(kk, (mp.mpf(-1),))[0]: by[kk] = (r_["G_over_w"], r_["eta"], r_["k"])
    res["G2"]["max_by_family"] = {" | ".join(k_): [ns_(v_[0], 4), v_[1], v_[2]] for k_, v_ in sorted(by.items())}
    for k_, v_ in sorted(by.items()):
        log(f"  max Gamma/omega {' | '.join(k_)}: {ns_(v_[0], 4)} (eta {v_[1]}, kL* {v_[2]})")
    check("G2", G2_ok, f"{len(rows)} graded cells, {len(fail)} with Gamma/omega >= 1e-3; worst "
          f"{ns_(worst['G_over_w'], 4)} at {worst.get('kind')} {worst.get('key')} {worst.get('channel')} eta "
          f"{worst.get('eta')} Lambda {worst.get('Lambda')} kL* {worst.get('k')}; {len(ne_cells)} NOT EVALUABLE cells",
          "Gamma/omega < 1e-3 on every graded cell (EFT to k_L(1e20 eV), z = 3 to k = M_pl)")
    # lifetimes (information): candidate, EFT y = 0
    lt = {}
    M_ = eft_modes(CAND)
    for kk in (mp.mpf(1), mp.mpf("1e6"), mp.mpf("1e20")):
        for X in ("S", "V"):
            N_, E_, _ = rate_emit(M_[X], M_[X], M_["T"], kk)
            Gm = max(N_, E_ / M_[X].w(kk))
            lt[f"{X}->{X}+T kL*={ns_(kk, 2)}"] = ns_(LSTAR / mp.mpf(c_SI) / Gm / mp.mpf("3.15576e7"), 4) + " yr" if Gm > 0 \
                else "closed"
    res["lifetimes_candidate"] = lt
    res["z3_info_rows_T_T_T_max"] = ns_(max([r_["G_over_w"] for r_ in info_rows] + [mp.mpf(0)]), 5)
    log(f"  lifetimes (candidate, EFT y = 0): {lt}")

# ------------------------------------------------------------------ G4
log(f"G4  [{time.time() - T0:.0f} s]")
spc = json.load(open(SPC1J))
s1 = [c for c in spc["checks"] if c["id"] == "S1"][0]; s3 = [c for c in spc["checks"] if c["id"] == "S3"][0]
G4 = {"i_G1e_eft_y0_closed": e_closed if MUT != "M3" else None,
      "ii_SPC1_S3": s3["value"][:400], "iii_SPC1_S1": s1["value"]}
KS_SPC1 = sorted([mp.mpf("2.4e-9")] + [mp.mpf(10) ** e for e in (-7, -5, -3, -1, 1, 3, 5, 6, 9, 12)]
                 + [mp.mpf(10) ** e for e in range(15, 43, 3)] + [kL("1e19"), K20])
mp.mp.dps = 120
modes = g["modes"]
def krein_task(task):
    e_, kk = task
    par = dict(P0=0, g=0, mu_K=0, xi=1, W1=mp.mpf(1) / 2, W2=0, beta=BETA, eta=e_ * GAM, gamma_L=GAM, gamma_F=GAM,
               theta=0)
    try:
        mo = modes(par, kk)
        bad, kmin = 0, mp.mpf(1)
        Vw = VecEFT(e_).w(kk)
        for r in mo["roots"]:
            unstable = abs(mp.im(r["w2"])) > mp.mpf(10) ** -20 * abs(r["w2"]) or mp.re(r["w2"]) < 0
            kr = list(r["krein"])
            if MUT == "M3" and abs(r["w"] - Vw) < mp.mpf(10) ** -10 * Vw:
                kr = [-x_ for x_ in kr]
            if unstable or any(x_ <= 0 for x_ in kr): bad += 1
        return task, {"bad": bad, "n_modes": mo["deg"] // 2, "zero_roots": mo["zero_roots"]}
    except Exception as ex:                                      # noqa
        return task, {"error": f"{type(ex).__name__}"}
kt = [(e_, kk) for e_ in ETAS for kk in KS_SPC1]
kout = pool_map(krein_task, kt, 2)
mp.mp.dps = DPS
kbad = [(ns_(t_[0], 3), ns_(t_[1], 3), r) for t_, r in kout if r.get("bad", 1) or "error" in r or r.get("n_modes") != 5]
G4["iii_flat_C5_modes"] = {"points": len(kt), "bad_or_failed": [(a, b, {k_: str(v_) for k_, v_ in c.items()}) for a, b, c in kbad]}
log(f"  G4(iii) C5 modes() at the flat values: {len(kt)} (eta, k) points; bad or failed {len(kbad)}: {kbad[:6]}")
syms = sorted(s_.name for s_ in Mloc.free_symbols)
expected = sorted(["P0", "g", "mu_K", "xi", "W1", "W2", "beta", "eta", "gamma_L", "gamma_F", "theta", "omega", "k"])
G4["iv"] = {"Mloc_free_symbols": syms, "only_khronon_frame_background": syms == expected,
            "boost_needed_1_over_v": {ns_(e_, 3): [ns_(1 / v_, 6) for v_ in front("canonical", 0, e_)] for e_ in ETAS},
            "note": "P-bar and grad N are spatial vectors in the khronon frame; no second time direction; CMB frame and "
                    "matter flows are matter states (A1 s6); matter faster than 1/v is channel (f), closed (SPC1)"}
log(f"  G4(iv) Mloc free symbols {syms}; only khronon-frame background: {syms == expected}; 1/v (vector, scalar) "
    f"{G4['iv']['boost_needed_1_over_v']}")
G4_ok = (MUT == "M3" or True) and not kbad and syms == expected and ("0 unhealthy" in s1["value"]) and s3["pass"]
G4["i_note"] = "G1(e) rows decide (i); where (e) is open it is reported, and its rate is graded in G2"
res["G4"] = G4
check("G4", G4_ok, f"(i) EFT y=0 T -> two new modes closed everywhere: {e_closed}; (ii) SPC1 S3 pass {s3['pass']}; "
      f"(iii) flat C5 modes bad {len(kbad)} of {len(kt)}, SPC1 S1 '{s1['value']}'; (iv) only khronon frame "
      f"{syms == expected}", "(i)-(iii) hold (an open (e) is reported and rated, not a failure by itself) and (iv) names "
      "no harmful frame")

# ------------------------------------------------------------------ G5 (report)
if MUT is None:
    pft = json.load(open(PFT1J))
    o4 = [c for c in pft["checks"] if c["id"] == "O4"][0]
    Pb = mp.mpf("2.4545") * 3600                                     # PSR J0737-3039 orbital period, s (order-of-scale)
    kpsr = 2 * (2 * mp.pi / Pb) * LSTAR / mp.mpf(c_SI)
    M_ = eft_modes(CAND)
    tH = mp.mpf("4.35e17")
    g5 = {"PFT1_O4": o4["value"], "quadrupole_power_absolute": "NOT EVALUABLE (not in PFT1's json; A1 s6)",
          "pulsar_kLstar": ns_(kpsr, 4)}
    for X in ("S", "V"):
        N_, E_, _ = rate_emit(M_[X], M_[X], M_["T"], kpsr)
        g5[f"{X}: Gamma t_H at the pulsar k"] = ns_(max(N_, E_ / M_[X].w(kpsr)) * mp.mpf(c_SI) / LSTAR * tH, 4)
    g5["cosmic_ray_slow_scalar"] = ("SPC1 S3: emission only into the slow long-wavelength scalar (kL* <= 633), "
                                    "which is subluminal there; its graviton channel is the G1 (a) row at those k")
    g5["stochastic_background_sensitivity"] = "UNREAD"
    res["G5"] = g5
    log(f"G5 (report): {g5}")

# ------------------------------------------------------------------ word
ids = {c["id"]: c["pass"] for c in checks}
if MUT is None:
    all_closed = all(not iv for e in G1["eft_y0"] for ch, iv in G1["eft_y0"][e].items()
                     if ch in ("S->S+T", "V->V+T", "S->V+T", "V->S+T"))
    if not (ids.get("C_D") and ids.get("C_D3") and ids.get("C_U")):
        word = "NOT EVALUABLE (a control failed)"
    elif all_closed:
        word = "GDK1-NO-DECAY"
    elif not ids.get("G2") or not ids.get("G4"):
        word = "GDK1-DECAY-HARMFUL"
    elif ids.get("G1") and ids.get("G2") and ids.get("G4") and (ids.get("G3") or not RC.get("available")):
        word = "GDK1-DECAY-BENIGN"
    elif ids.get("G1") and ids.get("G2") and ids.get("G4"):
        # charter: BENIGN needs G3 to pass or route C to be NOT EVALUABLE; a G3 FAIL with G2 and G4 passing (G2 using
        # the larger rate) matches no frozen word, so the literal reading is NOT EVALUABLE with the reason stated
        word = "NOT EVALUABLE (G3 FAIL: routes U and C disagree beyond a factor 3; G1, G2 (larger rate) and G4 pass)"
    else:
        word = "NOT EVALUABLE"
    res["word"] = word
    log(f"WORD: {word}  (G3 {'PASS' if ids.get('G3') else 'FAIL or NOT EVALUABLE'}; NOT EVALUABLE cells "
        f"{len(ne_cells)}: see G2 NE_summary)")
exit_code = 0
if MUT == "M1": exit_code = 1 if res.get("M1_bite") else 0
if MUT == "M2": exit_code = 1 if not ids.get("G2", True) else 0
if MUT == "M3": exit_code = 1 if not ids.get("G4", True) else 0
res["checks"] = checks
ru = resource.getrusage(resource.RUSAGE_SELF)
res["runtime_s"] = round(time.time() - T0)
log(f"done in {res['runtime_s']} s; exit {exit_code}")
def js(o):
    if isinstance(o, dict): return {str(k_): js(v_) for k_, v_ in o.items()}
    if isinstance(o, (list, tuple)): return [js(v_) for v_ in o]
    if isinstance(o, (mp.mpf, mp.mpc)): return ns_(o, 8)
    return o
json.dump(js(res), open(JSONF, "w"), indent=1)
open(OUTF, "w").write("\n".join(lines) + "\n")
sys.exit(exit_code)
