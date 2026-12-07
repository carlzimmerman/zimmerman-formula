# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA11: is there a dark medium whose response to baryons is nu(y) = 1/(1 - exp(-sqrt y)) = 1 + n(sqrt y)?
TARGET LABEL (D2): the RAR fitting function 1/(1 - exp(-sqrt y)), which is NOT the record's law (1/2 + sqrt(1/4 + 1/y)).
PA11_TARGET=record (D2, information only) compares with the record's law and writes pa11_D2_record.*.
Criteria: CRITERIA.md (committed alone, 48ef995e7d). Units in the shape runs: G = M = a0 = 1, r_M = 1, x = 1/r.
PA11_MUTATE=1 compares every mechanism with the twin nu_mut(y) = 1/(1 - exp(-y)) and writes pa11_MUTATE.*.
kappa = 1/2 FITTED. Footings never pooled. Adopts nothing."""
import json, math, os, sys, time
import numpy as np
import mpmath as mp
import sympy as sp

BANNER = ("PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). "
          "Nothing here is the framework's theory.")
HERE = os.path.dirname(os.path.abspath(__file__))
MUT = os.environ.get("PA11_MUTATE", "0") == "1"
REC = os.environ.get("PA11_TARGET", "") == "record"   # D2: information only, compare with the record's law
TAG = "pa11_MUTATE" if MUT else ("pa11_D2_record" if REC else "pa11")
TARGET_LABEL = ("target = the RAR fitting function 1/(1 - exp(-sqrt y)), which is NOT the record's law"
                + ("; THIS FILE (D2, information only, post criteria): compared with the record's law nu = 1/2 + sqrt(1/4 + 1/y)" if REC else "")
                + ("; THIS FILE: mutation twin 1/(1 - exp(-y))" if MUT else ""))
OUT = []
def say(*a):
    s = " ".join(str(t) for t in a); OUT.append(s); print(s, flush=True)
R = {"banner": BANNER, "target_label": TARGET_LABEL, "mutate": MUT, "D2_record_law_run": REC}
t0 = time.time()

# ------------------------------------------------------------------ 0. identities (sympy + mpmath 40 digits)
say("PA11", "MUTATE (target = 1/(1-exp(-y)))" if MUT else ("D2 INFORMATION ONLY (target = the record's law 1/2 + sqrt(1/4 + 1/y))" if REC else "main (target = 1/(1-exp(-sqrt y)))"))
say("LABEL:", TARGET_LABEL)
x, y, r, M, a0, G = sp.symbols("x y r M a0 G", positive=True)
nfun = 1 / (sp.exp(x) - 1)
checks = {}
checks["nu = 1 + n"] = sp.simplify(1 / (1 - sp.exp(-x)) - (1 + nfun)) == 0
checks["dn/dx = -n(n+1)"] = sp.simplify(sp.diff(nfun, x) + nfun * (nfun + 1)) == 0
rM = sp.sqrt(G * M / a0); xr = rM / r
Md = M * nfun.subs(x, xr)
rho = sp.diff(Md, r) / (4 * sp.pi * r**2)
rho_t = M * rM * nfun.subs(x, xr) * (nfun.subs(x, xr) + 1) / (4 * sp.pi * r**4)
checks["rho_d = M r_M n(n+1)/(4 pi r^4)"] = sp.simplify(rho - rho_t) == 0
s2 = sp.sqrt(G * M * a0); PhiN = -G * M / r
checks["x = |Phi_N|/sigma^2"] = sp.simplify(-PhiN / s2 - xr) == 0
Phi = PhiN - s2 * sp.log(1 - sp.exp(PhiN / s2))
checks["dPhi/dr = G(M + M_d)/r^2"] = sp.simplify(sp.diff(Phi, r) - G * (M + Md) / r**2) == 0
ser = sp.series(1 / (1 - sp.exp(-x)), x, 0, 3).removeO()
checks["low-acc series 1/x + 1/2 + x/12"] = sp.simplify(ser - (1 / x + sp.Rational(1, 2) + x / 12)) == 0
mp.mp.dps = 40
num_ok = True
for xv in [mp.mpf("0.01"), mp.mpf("0.7"), mp.mpf(3), mp.mpf(25)]:
    lhs = 1 / (1 - mp.e**(-xv)); rhs = 1 + 1 / (mp.e**xv - 1)
    num_ok &= abs(lhs - rhs) < mp.mpf(10)**-38 * lhs
checks["mpmath 40 digits nu = 1 + n"] = bool(num_ok)
# coth form: nu = 1/2 + coth(x/2)/2
checks["nu = 1/2 + coth(x/2)/2"] = sp.simplify((sp.Rational(1, 2) + sp.coth(x / 2) / 2 - 1 / (1 - sp.exp(-x))).rewrite(sp.exp)) == 0
# non-perturbative: n(x) * x^k -> 0 for every k as x -> oo
checks["n(x) x^k -> 0 (k = 10)"] = sp.limit(nfun * x**10, x, sp.oo) == 0
for k_, v in checks.items(): say(f"  identity {k_}: {'PASS' if v else 'FAIL'}")
R["identities"] = {k_: bool(v) for k_, v in checks.items()}
if not all(checks.values()):
    say("IDENTITY FAILED: lane stops."); json.dump(R, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1); sys.exit(1)

# ------------------------------------------------------------------ 1. grid, target, metric
Y = np.logspace(-3, 2, 2001); X = np.sqrt(Y)
def nu_law(yv): return 1.0 / (-np.expm1(-np.sqrt(yv)))
def nu_twin(yv): return 1.0 / (-np.expm1(-yv))
def nu_record(yv): return 0.5 + np.sqrt(0.25 + 1.0 / yv)
TGT = nu_twin(Y) if MUT else (nu_record(Y) if REC else nu_law(Y))
if REC:
    xr_ = 2 * np.arcsinh(np.sqrt(Y) / 2)
    say(f"  D2 identity record law = 1 + n(2 arsinh(sqrt(y)/2)): max rel diff {np.max(np.abs(1 + 1/np.expm1(xr_) - TGT) / TGT):.2e}")
xo_ = np.log(TGT / (TGT - 1))
say(f"  D2 note: any nu > 1 is 1 + n(x) with x = ln(nu/(nu-1)); check max rel diff {np.max(np.abs(1 + 1/np.expm1(xo_) - TGT) / TGT):.2e}")
LT = np.log10(TGT)
SLOPE_T = (LT[1] - LT[0]) / (np.log10(Y[1]) - np.log10(Y[0]))
def D_of(nu_m):  # nu_m shape (..., 2001)
    with np.errstate(invalid="ignore", divide="ignore"):
        d = np.abs(np.log10(nu_m) - LT)
    d = np.where(np.isfinite(d), d, np.inf)
    return d.max(axis=-1)
def lowacc_ok(nu_m):
    with np.errstate(invalid="ignore", divide="ignore"):
        l = np.log10(nu_m)
    s = (l[..., 1] - l[..., 0]) / (np.log10(Y[1]) - np.log10(Y[0]))
    ok = (np.abs(l[..., 0] - LT[0]) < 0.01) & (np.abs(s - SLOPE_T) < 0.05)
    return np.where(np.isfinite(ok), ok, False)
def word(D, low, tags=()):
    if D < 0.01 and not tags: return "REPRODUCES THE FORM"
    if low: return "REPRODUCES THE LOW-ACCELERATION LIMIT ONLY"
    return "DOES NOT"
say(f"grid y in [1e-3, 1e2], 2001 points; target slope at y=1e-3: {SLOPE_T:.4f}")

# ------------------------------------------------------------------ g_{3/2} table
ZETA = float(mp.zeta(1.5))
S = np.linspace(0, math.sqrt(40.0), 6001); U_T = -S**2
mp.mp.dps = 20
G32 = np.array([float(mp.polylog(1.5, mp.e**float(u))) for u in U_T])
U_inc = U_T[::-1]; G_inc = G32[::-1]  # increasing u
def g32(u):
    u = np.minimum(u, 0.0)
    out = np.interp(np.sqrt(-np.maximum(u, -40.0)), S, G32)
    return np.where(u < -40.0, np.exp(u), out)
def g32inv(w):  # w <= ZETA
    out = np.interp(w, G_inc, U_inc)
    return np.where(w < G_inc[0], np.log(np.maximum(w, 1e-300)), out)
say(f"g_3/2 table: zeta(3/2) = {ZETA:.12f}, g(-1) = {float(g32(np.array([-1.0]))[0]):.10f} (mpmath {float(mp.polylog(1.5, mp.e**-1)):.10f})")

# ------------------------------------------------------------------ M1 / M2 Bose LDA, vectorised RK4 in t = ln r
R_OUT = 1.0 / X                     # decreasing in grid order; r in [0.1, 31.6]
lnr_out = np.log(R_OUT)[::-1]       # increasing
dt = (lnr_out[-1] - lnr_out[0]) / 2000
n_below = int(math.ceil((lnr_out[0] - math.log(1e-3)) / dt))
t_start = lnr_out[0] - n_below * dt
n_steps = n_below + 2000
def bose_run(c, lnz, rhoQ, Mc, sgn, bsg):
    """sgn = -1 attractive (energy -|Phi_N|), +1 hole sign; bsg = self-gravity on/off. Returns nu_mech on the Y grid."""
    P = c.size
    def rho_at(t, Phi):
        rr = np.exp(t)
        u = lnz - sgn * (1.0 / rr) / c - bsg * Phi / c + bsg * Mc / (c * rr)
        return rhoQ * g32(u)
    t = t_start; rr = math.exp(t)
    Mm = 4.0 / 3.0 * math.pi * rr**3 * rho_at(t, np.zeros(P)); Ph = np.zeros(P)
    store = np.empty((P, 2001)); k_out = 0
    for i in range(n_steps + 1):
        if i >= n_below:
            store[:, k_out] = Mm; k_out += 1
        if i == n_steps: break
        def f(tt, MM, PP):
            e = math.exp(tt)
            return 4 * math.pi * e**3 * rho_at(tt, PP), MM / e
        a1, b1 = f(t, Mm, Ph)
        a2, b2 = f(t + dt / 2, Mm + dt / 2 * a1, Ph + dt / 2 * b1)
        a3, b3 = f(t + dt / 2, Mm + dt / 2 * a2, Ph + dt / 2 * b2)
        a4, b4 = f(t + dt, Mm + dt * a3, Ph + dt * b3)
        Mm = Mm + dt / 6 * (a1 + 2 * a2 + 2 * a3 + a4); Ph = Ph + dt / 6 * (b1 + 2 * b2 + 2 * b3 + b4)
        t += dt
    Md_out = store[:, ::-1]          # back to Y-grid order (r decreasing)
    return 1.0 + Mc[:, None] + Md_out

def scan_bose(sgn, bsg, Mcs, lnzs, cs=None):
    cs = np.logspace(-1.5, 1, 21) if cs is None else cs; rQ = np.logspace(-6, 4, 21)
    Cg, Zg, Qg, Mg = np.meshgrid(cs, lnzs, rQ, Mcs, indexing="ij")
    Cg, Zg, Qg, Mg = Cg.ravel(), Zg.ravel(), Qg.ravel(), Mg.ravel()
    best = (np.inf, None); anylow = False; best_low = None
    CH = 3000
    for s0 in range(0, Cg.size, CH):
        sl = slice(s0, s0 + CH)
        nu_m = bose_run(Cg[sl], Zg[sl], Qg[sl], Mg[sl], sgn, bsg)
        Dv = D_of(nu_m); lo = lowacc_ok(nu_m)
        j = int(np.argmin(Dv))
        if Dv[j] < best[0]:
            best = (float(Dv[j]), dict(c=float(Cg[sl][j]), lnz=float(Zg[sl][j]), rhoQ=float(Qg[sl][j]), Mc=float(Mg[sl][j])),
                    bool(lo[j]), nu_m[j].copy())
        if lo.any():
            anylow = True
            jl = int(np.argmin(np.where(lo, Dv, np.inf)))
            if best_low is None or Dv[jl] < best_low[0]:
                best_low = (float(Dv[jl]), dict(c=float(Cg[sl][jl]), lnz=float(Zg[sl][jl]), rhoQ=float(Qg[sl][jl]), Mc=float(Mg[sl][jl])))
    return best, anylow, best_low, Cg.size

def nu_at(nu_m, yv):
    return float(np.interp(np.log10(yv), np.log10(Y), nu_m))

rows = {}
def report(name, D, low, tags, params, nu_m=None, extra=None):
    w = word(D, low, tags)
    if "FORM INSERTED" in tags: w_lane = "DOES NOT"
    else: w_lane = w
    rows[name] = dict(D_dex=D, lowacc_right=bool(low), tags=list(tags), word=w, word_for_lane=w_lane, params=params)
    if nu_m is not None:
        rows[name]["nu_at"] = {f"y={v:g}": nu_at(nu_m, v) for v in (1e-3, 0.1, 1.0, 10.0, 100.0)}
        rows[name]["target_at"] = {f"y={v:g}": float(np.interp(np.log10(v), np.log10(Y), TGT)) for v in (1e-3, 0.1, 1.0, 10.0, 100.0)}
    if extra: rows[name].update(extra)
    say(f"  {name}: D = {D:.4f} dex; low-acc right: {low}; tags: {list(tags) or '-'}; word: {w}"
        + (f" (lane: {w_lane})" if w_lane != w else "") + f"; params {params}")

say("\nM1 ideal Bose medium, attractive (energy -|Phi_N|)")
lnzA = np.linspace(-12, 0, 25)
for nm, bsg, Mcs in [("M1a test medium, normal phase (Mc=0)", 0.0, np.array([0.0])),
                     ("M1a test medium, with condensate (Mc in 0, .01, .1)", 0.0, np.array([0.0, 0.01, 0.1])),
                     ("M1b self-gravitating, normal phase (Mc=0)", 1.0, np.array([0.0])),
                     ("M1b self-gravitating, with condensate (Mc in 0, .01, .1)", 1.0, np.array([0.0, 0.01, 0.1]))]:
    best, anylow, bl, N = scan_bose(-1, bsg, Mcs, lnzA)
    tags = ("FREE CONSTANTS",) if best[0] < 0.01 else ()
    report(nm, best[0], anylow, tags, best[1], best[3], dict(n_scanned=N, best_with_lowacc_right=bl))
# z = 1 alone with condensate present
best, anylow, bl, N = scan_bose(-1, 1.0, np.array([0.01, 0.1]), np.array([0.0]))
report("M1b z=1 exactly, condensate Mc in {.01, .1}", best[0], anylow, (), best[1], best[3], dict(n_scanned=N, best_with_lowacc_right=bl))

say("\nM2 the hole sign (energy +|Phi_N|)")
for nm, bsg in [("M2a test medium", 0.0), ("M2b self-gravitating", 1.0)]:
    best, anylow, bl, N = scan_bose(+1, bsg, np.array([0.0]), lnzA)
    tags = ("FREE CONSTANTS",) if best[0] < 0.01 else ()
    report(nm, best[0], anylow, tags, best[1], best[3], dict(n_scanned=N, best_with_lowacc_right=bl))

# ------------------------------------------------------------------ inverse test (is the target's rho an equilibrium?)
say("\nInverse test: is rho_target an equilibrium rho = rhoQ g32(exp(lnz - (s|Phi_N| + beta Phi_d)/sigma^2))?")
xx = X; nn = 1 / np.expm1(xx)
if MUT:   # the twin's density: M_d = n(y) = n(x^2); rho = (1/(4 pi r^2)) dM_d/dr, r = 1/x
    n_t = 1 / np.expm1(xx**2); rho_tg = 2 * xx**5 * n_t * (n_t + 1) / (4 * np.pi)
elif REC:  # numeric: M_d = nu - 1, rho = x^4 (-dM_d/dx) / (4 pi), r = 1/x
    n_t = TGT - 1; rho_tg = xx**4 * (-np.gradient(n_t, xx)) / (4 * np.pi)
else:
    n_t = nn; rho_tg = xx**4 * nn * (nn + 1) / (4 * np.pi)
# Phi_d (G = M = 1): dPhi_d/dr = M_d / r^2 -> dPhi_d/dx = -n_t(x); integrate from the largest x (constant drops out)
Phid = np.concatenate([[0.0], np.cumsum(0.5 * (n_t[1:] + n_t[:-1]) * np.diff(xx))])
Phid = -(Phid - Phid[-1])
if not MUT and not REC:
    chk = np.max(np.abs((Phid - Phid[-1]) - (np.log1p(nn) - np.log1p(nn[-1]))))
    say(f"  check: trapezoid Phi_d against sigma_*^2 ln nu, max difference {chk:.2e}")
# Boltzmann limit, analytic: d ln rho/dx = 4/x - (2n+1) must equal (-s + beta n)/c: not possible (4/x term)
xs, cs_, bs_, ss_ = sp.symbols("x c beta s", positive=True)
nS = 1 / (sp.exp(xs) - 1)
lhs = sp.diff(sp.log(xs**4 * nS * (nS + 1)), xs)
checks_inv = sp.simplify(lhs - (4 / xs - (2 * nS + 1))) == 0
if not REC: say(f"  Boltzmann limit: d ln rho_target/dx = 4/x - (2n+1) (sympy {'PASS' if checks_inv else 'FAIL'}); "
    "an equilibrium needs it equal to (-s + beta n)/c for all x; the 4/x term has no partner, so IS NOT (analytic).")
rQs = np.logspace(-6, 4, 41); cs = np.logspace(-1.5, 1, 41); bs = np.linspace(0, 4, 41)
inv = {}
for s in (-1, +1):
    bestsp = (np.inf, None)
    for rq in rQs:
        w = rho_tg / rq
        if w.max() > ZETA: continue
        u = g32inv(w)
        Cg, Bg = np.meshgrid(cs, bs, indexing="ij")
        K = u[None, None, :] + (s * xx[None, None, :] + Bg[..., None] * Phid[None, None, :]) / Cg[..., None]
        sp_ = K.max(-1) - K.min(-1)
        j = np.unravel_index(np.argmin(sp_), sp_.shape)
        if sp_[j] < bestsp[0]: bestsp = (float(sp_[j]), dict(rhoQ=float(rq), c=float(cs[j[0]]), beta=float(bs[j[1]])))
    inv[f"s={s:+d}"] = dict(min_spread=bestsp[0], at=bestsp[1], word="IS" if bestsp[0] < 1e-3 else "IS NOT")
    say(f"  Bose LDA s={s:+d}: smallest spread of the implied ln z = {bestsp[0]:.4g} at {bestsp[1]} -> {inv[f's={s:+d}']['word']}")
R["inverse_test"] = dict(boltzmann_analytic="IS NOT (4/x term)", bose=inv)

# ------------------------------------------------------------------ M3 two-fluid superfluid
say("\nM3 two-fluid superfluid medium, phonon force")
nu3a = 1 + 1 / X
report("M3a pure phonon nu = 1 + 1/x (PA1)", float(D_of(nu3a)), bool(lowacc_ok(nu3a)), (), {}, nu3a)
cs3 = np.logspace(-1.5, 1, 26); lz3 = np.linspace(-12, 12, 49); q3 = np.logspace(-3, 3, 25)
for s in (-1, +1):
    for p in (1, 2):
        Cg, Zg, Qg = np.meshgrid(cs3, lz3, q3, indexing="ij"); Cg, Zg, Qg = Cg.ravel(), Zg.ravel(), Qg.ravel()
        bestD, bj, bnu, anylo, bestlo = np.inf, None, None, False, np.inf
        for s0 in range(0, Cg.size, 2000):
            sl = slice(s0, s0 + 2000)
            L = np.maximum(0.0, Zg[sl, None] - s * X[None, :] / Cg[sl, None])
            fs = Qg[sl, None] * L / (Qg[sl, None] * L + 1)
            nu_m = 1 + fs**(p / 2) / X[None, :]
            Dv = D_of(nu_m); lo = lowacc_ok(nu_m); j = int(np.argmin(Dv))
            if Dv[j] < bestD: bestD, bj, bnu = float(Dv[j]), s0 + j, nu_m[j].copy()
            if lo.any(): anylo = True; bestlo = min(bestlo, float(np.min(np.where(lo, Dv, np.inf))))
        tags = ("FREE CONSTANTS",) if bestD < 0.01 else ()
        report(f"M3b semi-ideal superfluid fraction, s={s:+d}, p={p}", bestD, anylo, tags,
               dict(c=float(Cg[bj]), lnz=float(Zg[bj]), q=float(Qg[bj])), bnu,
               dict(n_scanned=int(Cg.size), best_with_lowacc_right=(bestlo if anylo else None)))
needed = X * (1 / np.expm1(X))
say(f"  fraction the target needs f_s^(p/2) = x n(x): at y=1e-3 {needed[0]:.4f}, y=1 {np.interp(0, np.log10(Y), needed):.4f}, y=100 {needed[-1]:.3e}")

# ------------------------------------------------------------------ M4 KMS reading
say("\nM4 thermal (KMS) reading, x = hbar omega / k T")
chis = np.logspace(-3, 2, 101)
nu4a = 1 + chis[:, None] * np.ones_like(X)[None, :]
D4a = D_of(nu4a); j = int(np.argmin(D4a))
report("M4a static linear response (T-independent)", float(D4a[j]), bool(lowacc_ok(nu4a).any()), (), dict(chi0=float(chis[j])), nu4a[j])
ks = np.logspace(-1, 1, 401)
nu4b = 1 / np.tanh(ks[:, None] * X[None, :] / 2)
D4b = D_of(nu4b); j = int(np.argmin(D4b)); lo4b = lowacc_ok(nu4b)
nu4b2 = 1 / np.tanh(X)  # k = 2, the low-acceleration match
report("M4b symmetrised fluctuation coth(kx/2), k scanned", float(D4b[j]), bool(lo4b.any()), ("POSTULATED RESPONSE",), dict(k=float(ks[j])), nu4b[j],
       dict(D_at_k2_lowacc_match=float(D_of(nu4b2)), lowacc_right_at_k2=bool(lowacc_ok(nu4b2))))
nu4c = 1 + 1 / np.expm1(X)
report("M4c emission weight 1 + n(x), omega = sqrt(g_N/l)", float(D_of(nu4c)), bool(lowacc_ok(nu4c)), ("POSTULATED RESPONSE", "FORM INSERTED"), {}, nu4c)
nu4d = 1 + 1 / X
report("M4d classical (Rayleigh-Jeans) equipartition 1 + kT/hbar omega", float(D_of(nu4d)), bool(lowacc_ok(nu4d)), (), {}, nu4d)

# M4 length table
C = 299792458.0; GN = 6.67430e-11; HB = 1.054571817e-34; KB = 1.380649e-23; MPC = 3.0856775814913673e22
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
H0 = 67400.0 / MPC
NAMED = {"1": 1, "2": 2, "1/2": 0.5, "pi": math.pi, "2pi": 2 * math.pi, "1/(2pi)": 1 / (2 * math.pi),
         "4": 4, "1/4": 0.25, "pi^2": math.pi**2, "4pi^2": 4 * math.pi**2, "1/(4pi^2)": 1 / (4 * math.pi**2)}
table = {}
say("  l = a0 (hbar / k T)^2 per footing (omega = sqrt(g_N / l)); ratios to named lengths; '*' = within 1 % of a named number (COINCIDENCE)")
for f, a0v in A0.items():
    sGr = 2 * a0v / C                               # sqrt(G rho_Lambda), 1/s
    HL = math.sqrt(8 * math.pi / 3) * sGr
    Ls = {"R_dS=c/H_Lambda": C / HL, "c/H0": C / H0, "L=c/sqrt(G rho)": C / sGr}
    Ls.update({"2pi " + k_: 2 * math.pi * v for k_, v in list(Ls.items())})
    Ts = {"T_GH(H_Lambda)": HB * HL / (2 * math.pi * KB), "T_GH(H0)": HB * H0 / (2 * math.pi * KB),
          "T_Unruh(a0)": HB * a0v / (2 * math.pi * C * KB), "T_GH-form(sqrt(G rho))": HB * sGr / (2 * math.pi * KB),
          "T_CMB": 2.7255}
    table[f] = {}
    for tn, T in Ts.items():
        l = a0v * (HB / (KB * T))**2
        row = {"T_K": T, "l_m": l, "ratios": {}}
        for ln_, Lv in Ls.items():
            ratio = l / Lv
            hit = [nm for nm, v in NAMED.items() if abs(ratio / v - 1) < 0.01]
            row["ratios"][ln_] = dict(ratio=ratio, named=hit, flag=("COINCIDENCE" if hit else ""))
        table[f][tn] = row
        say(f"   [{f}] {tn}: T = {T:.4e} K, l = {l:.4e} m; " + "; ".join(
            f"{k_} {v['ratio']:.5g}{'*' + ','.join(v['named']) if v['named'] else ''}" for k_, v in row["ratios"].items()))
R["M4_length_table"] = table

# ------------------------------------------------------------------ M5 oscillators
say("\nM5 polarised quantum oscillators")
# harmonic oscillator thermal static susceptibility: chi = sum_n p_n d<x>/dF = 1/(m w^2), T-independent (exact: shift x -> x - F/(m w^2))
m_, w_, F_, b_, hb_ = sp.symbols("m omega F beta hbar", positive=True)
# Z(F) = exp(beta F^2/(2 m w^2)) Z(0) -> <x> = (1/beta) d ln Z/dF
lnZ = b_ * F_**2 / (2 * m_ * w_**2) - sp.log(2 * sp.sinh(b_ * hb_ * w_ / 2))
chi = sp.diff(sp.diff(lnZ, F_) / b_, F_)
ok5 = sp.simplify(chi - 1 / (m_ * w_**2)) == 0 and sp.diff(chi, b_) == 0
say(f"  harmonic oscillator static susceptibility = 1/(m omega^2), independent of beta and hbar: {'PASS' if ok5 else 'FAIL'}")
report("M5a harmonic oscillators, linear static response", float(D4a.min()), bool(lowacc_ok(nu4a).any()), (), dict(chi0=float(chis[int(np.argmin(D4a))])))
# pendulum medium: nu - 1 = A r^2 - B r^3 (n(x) + 1/2), r = 1/x
As = np.logspace(-4, 2, 121); Bs = np.concatenate([[0.0], np.logspace(-4, 2, 61)])
Ag, Bg = np.meshgrid(As, Bs, indexing="ij"); Ag, Bg = Ag.ravel(), Bg.ravel()
rr = 1 / X; nx = 1 / np.expm1(X)
nu5b = 1 + Ag[:, None] * rr[None, :]**2 - Bg[:, None] * rr[None, :]**3 * (nx[None, :] + 0.5)
nu5b = np.where(nu5b > 0, nu5b, np.nan)
D5b = D_of(nu5b); j = int(np.argmin(D5b))
report("M5b pendulum-type oscillators (omega = sqrt(g/l)), mass dipole", float(D5b[j]), bool(lowacc_ok(nu5b).any()), (), dict(A=float(Ag[j]), B=float(Bg[j])), nu5b[j])
report("M5c required susceptibility chi0 n(hbar omega/kT), hbar omega/kT = sqrt(g_N/a0)", float(D_of(nu4c)), bool(lowacc_ok(nu4c)),
       ("POSTULATED RESPONSE", "FORM INSERTED"), {}, nu4c)


# ------------------------------------------------------------------ D1 information only (I1, I2); frozen words above stand
say("\nD1 information only (does not change any word)")
def bose_far(par, sgn, bsg, r_max=2e3):
    c = par["c"]; lnz = par["lnz"]; rhoQ = par["rhoQ"]; Mc = par["Mc"]
    def rho_at(rr, Phi):
        u = lnz - sgn * (1.0 / rr) / c - bsg * Phi / c + bsg * Mc / (c * rr)
        return rhoQ * float(g32(np.array([u]))[0])
    t = t_start; rr = math.exp(t); Mm = 4 / 3 * math.pi * rr**3 * rho_at(rr, 0.0); Ph = 0.0
    ts = [t]; Ms = [Mm]
    while t < math.log(r_max):
        def f(tt, MM, PP):
            e = math.exp(tt); return 4 * math.pi * e**3 * rho_at(e, PP), MM / e
        a1, b1 = f(t, Mm, Ph); a2, b2 = f(t + dt / 2, Mm + dt / 2 * a1, Ph + dt / 2 * b1)
        a3, b3 = f(t + dt / 2, Mm + dt / 2 * a2, Ph + dt / 2 * b2); a4, b4 = f(t + dt, Mm + dt * a3, Ph + dt * b3)
        Mm += dt / 6 * (a1 + 2 * a2 + 2 * a3 + a4); Ph += dt / 6 * (b1 + 2 * b2 + 2 * b3 + b4); t += dt
        ts.append(t); Ms.append(Mm)
    ts = np.array(ts); nu_r = 1 + Mc + np.array(Ms)
    l1, l2 = math.log(1e3) - 0.05, math.log(1e3) + 0.05
    sl = (math.log(np.interp(l2, ts, nu_r)) - math.log(np.interp(l1, ts, nu_r))) / (l2 - l1)
    return -0.5 * sl, float(np.interp(math.log(1e3), ts, nu_r))
yv6 = np.array([1e-6 * 0.999, 1e-6 * 1.001]); tg6 = (nu_twin(yv6) if MUT else (nu_record(yv6) if REC else nu_law(yv6)))
tgt_slope6 = float(np.diff(np.log(tg6))[0] / np.diff(np.log(yv6))[0])
I1 = {}
for nm, v in list(rows.items()):
    if not (nm.startswith("M1") or nm.startswith("M2")): continue
    sgn = -1 if nm.startswith("M1") else +1; bsg = 1.0 if ("M1b" in nm or "M2b" in nm) else 0.0
    out = {}
    for lab, par in (("best_D", v["params"]), ("best_with_lowacc_right", (v.get("best_with_lowacc_right") or [None, None])[1])):
        if par is None: continue
        slp, nu6 = bose_far(par, sgn, bsg)
        out[lab] = dict(params=par, slope_at_y_1em6=slp, nu_at_y_1em6=nu6, target_nu_at_y_1em6=float(tg6.mean()))
        say(f"  I1 {nm} [{lab}]: slope d log nu/d log y at y=1e-6 = {slp:.4f} (target {tgt_slope6:.4f}); nu = {nu6:.4g} (target {tg6.mean():.4g})")
    I1[nm] = out
R["D1_I1_asymptotic_slope"] = dict(target_slope_1e_6=tgt_slope6, rows=I1)
I2 = {}
for nm, Mcs in (("M1b c=1/2 normal phase", np.array([0.0])), ("M1b c=1/2 with condensate", np.array([0.0, 0.01, 0.1]))):
    best, anylow, bl, N = scan_bose(-1, 1.0, Mcs, lnzA, cs=np.array([0.5]))
    slp, nu6 = bose_far(best[1], -1, 1.0)
    I2[nm] = dict(D_dex=best[0], params=best[1], lowacc_right_frozen_check=bool(anylow), best_with_lowacc_right=bl,
                  slope_at_y_1em6=slp, n_scanned=N)
    say(f"  I2 {nm}: D = {best[0]:.4f} dex at {best[1]}; frozen low-acc check passes for some point: {anylow} "
        f"(best such D {bl[0] if bl else None}); far slope {slp:.4f}")
R["D1_I2_M1b_c_half"] = I2

R["rows"] = rows
# ------------------------------------------------------------------ mechanism and lane words
order = {"REPRODUCES THE FORM": 2, "REPRODUCES THE LOW-ACCELERATION LIMIT ONLY": 1, "DOES NOT": 0}
mech = {}
for mname in ("M1", "M2", "M3", "M4", "M5"):
    rs = {k_: v for k_, v in rows.items() if k_.startswith(mname)}
    bestw = max((v["word_for_lane"] for v in rs.values()), key=lambda w: order[w])
    bestD = min(v["D_dex"] for v in rs.values() if "FORM INSERTED" not in v["tags"])
    mech[mname] = dict(word=bestw, smallest_D_without_form_inserted=bestD)
    say(f"MECHANISM {mname}: {bestw}; smallest D (rows not FORM INSERTED) = {bestD:.4f} dex")
R["mechanisms"] = mech
top = max((v["word"] for v in mech.values()), key=lambda w: order[w])
lane = {"REPRODUCES THE FORM": "A MECHANISM REPRODUCES THE FORM", "REPRODUCES THE LOW-ACCELERATION LIMIT ONLY": "LOW-ACCELERATION LIMIT ONLY",
        "DOES NOT": "NONE"}[top]
R["lane_word"] = lane
say(f"LANE WORD{' (MUTATE)' if MUT else (' (D2 INFORMATION ONLY, against the record law; not a word)' if REC else '')}: {lane}")

# ------------------------------------------------------------------ kill tests on the target form (information; graded only for a REPRODUCES mechanism)
if not MUT and not REC:
    MSUN = 1.98847e30; KPC = 3.0856775814913673e19; AU = 1.495978707e11
    kt = {}
    for f, a0v in A0.items():
        mp.mp.dps = 40
        nfn = lambda xv: 1 / mp.expm1(mp.mpf(xv))  # D1: mpmath, x ~ 830 at Saturn
        Mg = 1e11 * MSUN; rM = math.sqrt(GN * Mg / a0v)
        Ka = float(Mg * nfn(rM / (100 * KPC)) / MSUN)
        gS = GN * MSUN / (9.5826 * AU)**2; KcS = mp.nstr(gS * nfn(math.sqrt(gS / a0v)), 6)
        Mcl = 1e14 * MSUN; gC = GN * Mcl / (1000 * KPC)**2; Kd = 1 / (-math.expm1(-math.sqrt(gC / a0v)))
        ze = {}
        for yv in (0.1, 0.01):
            xv = math.sqrt(yv)
            for dex in (0.1, 0.2):
                N_ = 10**dex; ze[f"y={yv}, nu={dex}dex"] = (N_ - 1) * math.exp(xv) / N_
        kt[f] = dict(r_M_kpc=rM / KPC, Ka_medium_inside_100kpc_Msun=Ka, Ka_ratio_to_share=Ka / 5.41e11,
                     Kc_g_N_saturn=gS, Kc_extra_saturn=KcS, Kc_sqrt_y=math.sqrt(gS / a0v),
                     Kd_nu_cluster_1Mpc=Kd, Kd_y=gC / a0v, Ke_z_needed=ze)
        say(f"  kill-test numbers of the target form [{f}]: r_M(1e11) = {rM / KPC:.3f} kpc; K-a M_d(<100 kpc) = {Ka:.4e} Msun = "
            f"{Ka / 5.41e11:.3f} x share; K-c Saturn g_N = {gS:.4e}, x = {math.sqrt(gS / a0v):.1f}, extra = {KcS} m/s^2; "
            f"K-d cluster y = {gC / a0v:.4f}, nu = {Kd:.4f}; K-e z for faint rows: {ze}")
    R["kill_tests_target_form"] = kt

R["runtime_s"] = time.time() - t0
json.dump(R, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=float)
open(os.path.join(HERE, TAG + ".out"), "w").write(BANNER + "\n" + "\n".join(OUT) + "\n")
say(f"runtime {R['runtime_s']:.1f} s")
