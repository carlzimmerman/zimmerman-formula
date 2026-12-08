"""GQS1: matter-sector high-k stability of TSS1's soft tidal screen written as generalised QUMOND.

    E(g, H) = |g|^2 + S(T) W_Q(g),  S = 1/(1 + T/T*),  T = sqrt(2/3 H:H) + T_host,  W_Q = a0^2 Q(|g|^2/a0^2) - |g|^2.

Frozen criteria: GQS1_CRITERIA.md (committed alone first). Run, one after another, under nice:
    python3 -I -B gqs1.py            # controls, (a), (b), (c) -> gqs1.json, gqs1.out
    python3 -I -B gqs1.py --mutate   # W_Q -> -W_Q             -> gqs1_MUTATE.json, gqs1_MUTATE.out
    python3 -I -B gqs1.py --grade    # words                   -> gqs1_grade.json, gqs1_grade.out
kappa = 1/2 and 5.41 FITTED. Information only. Changes no gate word. Adopts nothing.
"""
import json, math, os, sys, random, resource
import numpy as np
import sympy as sp
from scipy.special import erfcx
from scipy.integrate import quad

HERE = os.path.dirname(os.path.abspath(__file__))
MODE = "grade" if "--grade" in sys.argv else ("mutate" if "--mutate" in sys.argv else "main")
OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
CHK = {}
def check(name, ok, msg): CHK[name] = bool(ok); P(f"  [{'PASS' if ok else 'FAIL'}] {name}: {msg}")

# ---------------- constants (criteria section 3) ----------------
G, MSUN, AU, PC = 6.6743e-11, 1.98892e30, 1.495978707e11, 3.0857e16
KB, MH = 1.380649e-23, 1.6735575e-27
YR = 3.15576e7
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
TSTARS = {"canonical": [3.65e-26, 4.22e-26], "alt": [2.98e-26, 3.16e-26]}
T_HOST = 9.078628914060305e-30
GEXT = 2.32e-10
RHO_LOC = 0.1 * MSUN / PC ** 3
C23 = 2.0 / 3.0
SIGN_W = -1.0 if MODE == "mutate" else 1.0       # MUTATE: the screen adds energy

# ---------------- the law's primitive ----------------
def Qnum(z):
    v = z ** 0.25; s4 = math.sqrt(v * v + 4.0)
    return z / 2 + v * (v * v + 2) * s4 / 2 - 4 * math.log((v + s4) / 2)
def nu(y): return 0.5 + math.sqrt(0.25 + 1.0 / y)
def W_Q(g, a0):
    x = (g / a0) ** 2
    if x < 1e-6:   # small-x series avoids cancellation: Q ~ (4/3) x^(3/4) + x/2 + ...
        return a0 * a0 * quad(lambda z: nu(math.sqrt(z)), 0, x, limit=200)[0] - g * g
    return a0 * a0 * Qnum(x) - g * g

def Nclosed(W, q, TF, Tst, Th=T_HOST, Sform="soft"):
    """(1/2) E_HH[nn,nn] for E = g^2 + S(T) W; q = (n.H.n)^2/H:H, T = TF + Th."""
    T = TF + Th; tau = T / Tst
    if Sform == "soft":
        S1 = -1.0 / (Tst * (1 + tau) ** 2); S2 = 2.0 / (Tst ** 2 * (1 + tau) ** 3)
    else:  # planted convex: S = 1 - T/(100 T*)
        S1 = -1.0 / (100 * Tst); S2 = 0.0
    return 0.5 * W * (S2 * C23 * q + S1 * C23 * (1 - q) / TF)

def jet_q(lams):
    lams = np.asarray(lams, float); HH = float(np.sum(lams ** 2)); qs = lams ** 2 / HH
    lo = 0.0 if (lams.min() <= 0 <= lams.max()) else float(qs.min())
    return float(qs.max()), lo, math.sqrt(C23 * HH), float(lams.sum())

# ---------------- kinetic / fluid dispersion ----------------
def Rresp(gam, k, c, kind):
    if kind == "fluid": return c * c / (c * c + (gam / k) ** 2)
    y = gam / (math.sqrt(2) * k * c); return 1.0 - math.sqrt(math.pi) * y * erfcx(y)
def growth(comps, k):
    """comps: list of (cstar2, c, kind). Returns (Xi, gamma or 0)."""
    Xi = sum(cs2 / (c * c) for cs2, c, _ in comps)
    if Xi <= 1: return Xi, 0.0
    F = lambda g: sum(cs2 / (c * c) * Rresp(g, k, c, kd) for cs2, c, kd in comps) - 1.0
    hi = k * math.sqrt(sum(max(cs2, 0) for cs2, _, _ in comps)) * 2 + 1e-300
    while F(hi) > 0: hi *= 2
    lo = 0.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if F(mid) > 0: lo = mid
        else: hi = mid
    return Xi, 0.5 * (lo + hi)

# ---------------- sympy: generic second variation ----------------
gs = sp.symbols("g1:4", real=True)
hs = sp.symbols("h11 h12 h13 h22 h23 h33", real=True)
eps = sp.Symbol("eps", real=True)
def Hmat(h): return sp.Matrix([[h[0], h[1], h[2]], [h[1], h[3], h[4]], [h[2], h[4], h[5]]])
def second_var_H(Eexpr, n):
    nn = [n[0] * n[0], n[0] * n[1], n[0] * n[2], n[1] * n[1], n[1] * n[2], n[2] * n[2]]
    sub = {hs[i]: hs[i] + eps * nn[i] for i in range(6)}
    return sp.diff(Eexpr.xreplace(sub), eps, 2).subs(eps, 0) / 2
def second_var_g(Eexpr, n):
    sub = {gs[i]: gs[i] + eps * n[i] for i in range(3)}
    return sp.diff(Eexpr.xreplace(sub), eps, 2).subs(eps, 0) / 2
def Qsym(z):
    v = z ** sp.Rational(1, 4); s4 = sp.sqrt(v ** 2 + 4)
    return z / 2 + v * (v ** 2 + 2) * s4 / 2 - 4 * sp.log((v + s4) / 2)
HHs = sum((Hmat(hs)[i, j]) ** 2 for i in range(3) for j in range(3))
g2s = sum(x * x for x in gs)

RES = {"mode": MODE}

def controls_and_symbolic():
    P("== Controls ==")
    # KT40 reproduction
    p = sp.Rational(9, 8); x = g2s; s = HHs; z = x + s ** p
    E40 = g2s * Qsym(z) / z
    vals = {gs[0]: 1, gs[1]: 0, gs[2]: 0, hs[0]: sp.Rational(-199, 100), hs[1]: 0, hs[2]: 0, hs[3]: sp.Rational(101, 100), hs[4]: 0, hs[5]: sp.Rational(101, 100)}
    got = {"Nrad": second_var_H(E40, (1, 0, 0)), "Ntan": second_var_H(E40, (0, 1, 0)), "Krad": second_var_g(E40, (1, 0, 0)), "Ktan": second_var_g(E40, (0, 1, 0))}
    ref = {"Nrad": 0.0153524100137, "Ntan": -0.0161826587081, "Krad": 1.34354314758, "Ktan": 1.41464745151}
    errs = {}
    for k_, e in got.items():
        v = float(sp.N(e.subs(vals), 30)); errs[k_] = abs(v / ref[k_] - 1); P(f"  KT40 {k_}: {v:.13g} (KT40 {ref[k_]})")
    check("KT40", max(errs.values()) < 1e-9, f"max relative error {max(errs.values()):.2e} (line 1e-9)")
    RES["KT40"] = {k_: float(sp.N(e.subs(vals), 30)) for k_, e in got.items()}

    # GQS energy in sympy: N closed form vs second variation
    Ts, Wsym, Th = sp.symbols("Tstar W Th", positive=True)
    TF = sp.sqrt(sp.Rational(2, 3) * HHs); Texpr = TF + Th
    Egqs = g2s + Wsym / (1 + Texpr / Ts)
    nvec = sp.symbols("n1:4", real=True)
    Nsym = sp.simplify(second_var_H(Egqs, nvec))
    RES["N_sympy"] = str(Nsym)
    P(f"  sympy N(n) for E = |g|^2 + W/(1+T/T*): {Nsym}")
    rng = random.Random(20261208); emax = 0.0; efd = 0.0
    for _ in range(20):
        lam = [rng.uniform(-1, 1) for _ in range(6)]; th = rng.uniform(0, math.pi); ph = rng.uniform(0, 2 * math.pi)
        n = (math.sin(th) * math.cos(ph), math.sin(th) * math.sin(ph), math.cos(th))
        Tst = 10 ** rng.uniform(-1, 1); W = rng.uniform(0.1, 3); Thv = rng.uniform(0, 0.1)
        vals = {hs[i]: lam[i] for i in range(6)}; vals.update({nvec[i]: n[i] for i in range(3)}); vals.update({Ts: Tst, Wsym: W, Th: Thv})
        vsym = float(sp.N(Nsym.subs(vals), 20))
        Hm = np.array([[lam[0], lam[1], lam[2]], [lam[1], lam[3], lam[4]], [lam[2], lam[4], lam[5]]]); nv = np.array(n)
        HHv = float(np.sum(Hm * Hm)); q = float(nv @ Hm @ nv) ** 2 / HHv; TFv = math.sqrt(C23 * HHv)
        vcl = Nclosed(W, q, TFv, Tst, Thv); emax = max(emax, abs(vcl / vsym - 1))
        f = lambda e_: W / (1 + (math.sqrt(C23 * float(np.sum((Hm + e_ * np.outer(nv, nv)) ** 2))) + Thv) / Tst)
        def d2(h): return (f(h) - 2 * f(0) + f(-h)) / h ** 2
        h0 = 1e-3; vfd = (4 * d2(h0 / 2) - d2(h0)) / 3 / 2
        efd = max(efd, abs(vfd / vsym - 1))
    check("KX", emax < 1e-10 and efd < 1e-6, f"closed form vs sympy max rel {emax:.2e} (1e-10); Richardson FD vs sympy {efd:.2e} (1e-6)")
    # rank-one, isotropic signs (analytic statement checked)
    P("  closed form: N = (W/2)(2/3)[2q/(T*^2(1+tau)^3) - (1-q)/(T_F T*(1+tau)^2)], tau = (T_F+T_host)/T*; increasing in q; at q = 1 N > 0 for every T")

    # KQ
    eq = 0.0; wpos = True
    for zz in (1e-4, 1e-2, 0.1, 0.5, 1, 3, 10, 100):
        qn = quad(lambda u: nu(math.sqrt(u)), 0, zz, limit=200, epsabs=0, epsrel=1e-13)[0]; eq = max(eq, abs(Qnum(zz) / qn - 1))
        wpos &= W_Q(math.sqrt(zz) * 1.0, 1.0) > 0
    check("KQ", eq < 1e-10 and wpos, f"closed Q vs quadrature max rel {eq:.2e}; W_Q > 0 at all 8 points: {wpos}")

    # KK
    k = 1.0
    _, g_lo = growth([(0.999 ** 2, 1.0, "kinetic")], k); _, g_hi = growth([(1.001 ** 2, 1.0, "kinetic")], k)
    _, gc = growth([(1.0, 1e-3, "kinetic")], k)
    check("KK", g_lo == 0.0 and g_hi > 0 and abs(gc / (k * 1.0) - 1) < 1e-3, f"no root at 0.999 sigma; root {g_hi:.3e} at 1.001 sigma; cold limit gamma/(k c*) = {gc:.6f}")

# ---------------- (a) maxima over H ----------------
def cstar2_max(g0, T, Tst, a0, Sform="soft"):
    """max over unit n and symmetric H (tr >= 0, T_F + T_host = T) of tr(H) N(n)."""
    TF = T - T_HOST
    if TF <= 0: return None
    W = SIGN_W * W_Q(g0, a0)
    best = -np.inf; arg = None
    th = np.linspace(0, math.pi, 361); ph = np.linspace(0, 2 * math.pi, 721)
    TH, PH = np.meshgrid(th, ph, indexing="ij")
    L = np.stack([np.sin(TH) * np.cos(PH), np.sin(TH) * np.sin(PH), np.cos(TH)], -1).reshape(-1, 3)
    L = L * (TF / math.sqrt(C23))          # sum lam^2 = TF^2 / (2/3)
    tr = L.sum(1); HH = (L ** 2).sum(1); qmax = (L ** 2).max(1) / HH
    span0 = (L.min(1) <= 0) & (L.max(1) >= 0); qmin = np.where(span0, 0.0, (L ** 2).min(1) / HH)
    ok = tr >= 0
    for q in (qmax, qmin):
        v = tr * Nvec(W, q, TF, Tst, Sform)
        v = np.where(ok, v, -np.inf); i = int(np.argmax(v))
        if v[i] > best: best = float(v[i]); arg = (L[i] / (TF / math.sqrt(C23))).tolist()
    return best, arg
def Nvec(W, q, TF, Tst, Sform="soft"):
    T = TF + T_HOST; tau = T / Tst
    if Sform == "soft": S1 = -1.0 / (Tst * (1 + tau) ** 2); S2 = 2.0 / (Tst ** 2 * (1 + tau) ** 3)
    else: S1 = -1.0 / (100 * Tst); S2 = 0.0
    return 0.5 * W * (S2 * C23 * q + S1 * C23 * (1 - q) / TF)

# ---------------- (b) media ----------------
def cs_iso(TK, mu): return math.sqrt(KB * TK / (mu * MH))
def media(f, Tst, Sform="soft"):
    a0 = A0[f]; rows = {}
    def Nof(W, lams):
        qmax, qmin, TF, tr = jet_q(lams); return max(Nclosed(W, qmax, TF, Tst, Sform=Sform), Nclosed(W, qmin, TF, Tst, Sform=Sform)), qmax, TF, tr
    W0 = SIGN_W * W_Q(GEXT, a0)
    # M1 dense core
    rho = Tst / (4 * math.pi * G); cs = cs_iso(10, 2.33); L = 0.1 * PC; k = 10 / L
    tff = math.sqrt(3 * math.pi / (32 * G * rho)); tsc = L / cs; tline = min(1e6 * YR, tff)
    m1 = {}
    for geo, lams in (("sphere", [1 / 3, 1 / 3, 1 / 3]), ("filament", [0.5, 0.5, 0.0]), ("sheet", [1.0, 0.0, 0.0])):
        lams = [4 * math.pi * G * rho * l for l in lams]; N, qmax, TF, tr = Nof(W0, lams)
        c2 = 4 * math.pi * G * rho * N; Xi, gam = growth([(c2, cs, "fluid")], k)
        tg = 1 / gam if gam > 0 else math.inf
        m1[geo] = dict(rho=rho, nH2_cm3=rho / (2.8 * MH) * 1e-6, tau=(TF + T_HOST) / Tst, qmax=qmax, N=N,
                       cstar_kms=math.copysign(math.sqrt(abs(c2)), c2) / 1e3, cs_kms=cs / 1e3, Xi=Xi, tg_yr=tg / YR, tff_yr=tff / YR, tsc_yr=tsc / YR,
                       tline_yr=tline / YR, unstable=bool(Xi > 1 and tg < tline))
    rows["M1"] = m1
    # M2 / M3 shells
    def shell(M, r, comps_def, age):
        lt = G * M / r ** 3; lams = [-2 * lt, lt, lt]; lams = [l + 4 * math.pi * G * RHO_LOC / 3 for l in lams]
        g0 = G * M / r ** 2 + GEXT; W = SIGN_W * W_Q(g0, a0); N, qmax, TF, tr = Nof(W, lams)
        comps = []; det = {}
        for name, rho_i, c_i, kind in comps_def:
            c2 = 4 * math.pi * G * rho_i * N; comps.append((c2, c_i, kind))
            det[name] = dict(rho=rho_i, c_kms=c_i / 1e3, kind=kind, cstar_ms=math.copysign(math.sqrt(abs(c2)), c2), ratio=c2 / c_i ** 2)
        k = 10 / r; Xi, gam = growth(comps, k); tdyn = 2 * math.pi * math.sqrt(r ** 3 / (G * M)); tline = min(age, tdyn)
        tg = 1 / gam if gam > 0 else math.inf
        return dict(r_kAU=r / AU / 1e3, g0=g0, W=W, tau=(TF + T_HOST) / Tst, qmax=qmax, N=N, comps=det, Xi=Xi, tg_yr=tg / YR,
                    tdyn_yr=tdyn / YR, tline_yr=tline / YR, unstable=bool(Xi > 1 and tg < tline),
                    cstar_if_rho_eq_Tstar_kms=math.copysign(math.sqrt(abs(Tst * N)), N) / 1e3)
    stars = ("field stars", 0.04 * MSUN / PC ** 3, 20e3, "kinetic")
    wism = ("warm ISM", 1.4 * MH * 0.2e6, cs_iso(7000, 1.3), "fluid")
    cnm = ("cold neutral ISM", 1.4 * MH * 30e6, cs_iso(80, 1.3), "fluid")
    r2 = 15e3 * AU; M2 = 1.5 * MSUN
    rows["M2"] = shell(M2, r2, [stars, wism, cnm, ("comets", 1e-22, math.sqrt(G * M2 / (3 * r2)), "kinetic")], 5e9 * YR)
    rh = (2 * G * MSUN / (Tst - T_HOST)) ** (1 / 3)
    rows["M3"] = shell(MSUN, rh, [("Oort comets", 1e-22, math.sqrt(G * MSUN / (3 * rh)), "kinetic"), ("local warm cloud", wism[1], wism[2], "fluid"), stars], 4.6e9 * YR)
    # M4 Plummer
    m4 = {}
    for nm, M, a in (("P-loose", 1e5 * MSUN, 3 * PC), ("P-dense", 1e6 * MSUN, 1 * PC)):
        best = None; s0 = math.sqrt(G * M / (6 * a)); k = 10 / a; tdyn = a / s0; tline = min(12e9 * YR, tdyn)
        near = None
        for u in np.linspace(0, 20, 401):
            r = u * a; d = r * r + a * a
            lr = G * M * (a * a - 2 * r * r) / d ** 2.5; lt = G * M / d ** 1.5
            rho = 3 * M / (4 * math.pi * a ** 3) * (1 + u * u) ** -2.5; sig = math.sqrt(G * M / (6 * math.sqrt(d)))
            g0 = G * M * r / d ** 1.5 + 1.0e-10; W = SIGN_W * W_Q(g0, a0); N, qmax, TF, tr = Nof(W, [lr, lt, lt])
            c2 = 4 * math.pi * G * rho * N; Xi = c2 / sig ** 2
            rec = dict(u=float(u), tau=(TF + T_HOST) / Tst, qmax=qmax, cstar_kms=math.copysign(math.sqrt(abs(c2)), c2) / 1e3, sigma_kms=sig / 1e3, Xi=Xi)
            if best is None or Xi > best["Xi"]: best = rec
            if near is None or abs(math.log(rec["tau"])) < abs(math.log(near["tau"])): near = rec
        Xi, gam = growth([(best["Xi"] * (best["sigma_kms"] * 1e3) ** 2, best["sigma_kms"] * 1e3, "kinetic")], k)
        tg = 1 / gam if gam > 0 else math.inf
        m4[nm] = dict(worst=best, at_tau_closest_1=near, tg_yr=tg / YR, tdyn_yr=tdyn / YR, tline_yr=tline / YR, unstable=bool(Xi > 1 and tg < tline))
    rows["M4"] = m4
    return rows

def unstable_media(rows):
    out = []
    geos = [g for g, v in rows["M1"].items() if v["unstable"]]
    if geos: out.append("M1 (" + ", ".join(geos) + ")")
    if rows["M2"]["unstable"]: out.append("M2")
    if rows["M3"]["unstable"]: out.append("M3")
    if any(v["unstable"] for v in rows["M4"].values()): out.append("M4")
    return out

def verdict_keys(rows):
    v = {f"M1|{g}": rows["M1"][g]["Xi"] > 1 for g in rows["M1"]}
    v["M2"] = rows["M2"]["Xi"] > 1; v["M3"] = rows["M3"]["Xi"] > 1
    v.update({f"M4|{nm}": rows["M4"][nm]["worst"]["Xi"] > 1 for nm in rows["M4"]})
    return v

# ---------------- (c) MW rows by scaling ----------------
def Rkt(z): return Qnum(z) / z
def dRkt(z): return (nu(z ** 0.25) - Rkt(z)) / z
def mw_rows(f, Tst):
    a0 = A0[f]; ell = 3e3 * PC; p = 9 / 8
    BKT = {"canonical": -1445.066811, "alt": -1576.675991}[f]; NA = {"canonical": 350.131213 + 251.165653, "alt": 347.380466 + 293.184099}[f]
    worst = 0.0; tab = []
    for g in (5e-11, 1e-10, 1.5e-10):
        for TF in (1e-31, 1e-30, 1e-29):
            HH = 1.5 * TF ** 2; x = (g / a0) ** 2; s = ell ** 2 * HH / a0 ** 2; z = x + s ** p
            ckt = p * ell ** 2 * s ** (p - 1) * x * dRkt(z)
            tau = (TF + T_HOST) / Tst; cg = 0.5 * W_Q(g, a0) * (-1 / (Tst * (1 + tau) ** 2)) * C23 / TF
            r = cg / ckt; worst = max(worst, abs(r)); tab.append(dict(g=g, TF=TF, tau=tau, ratio=r, scaledB=r * BKT))
    # direct local estimate: B term / A term ~ W/(T* L^2) / ((nu-1) g / L), L = 0.3 kpc
    L = 0.3e3 * PC; g = 1.1e-10; dirr = W_Q(g, a0) / (Tst * L * L) / ((nu(g / a0) - 1) * g / L)
    # dwarf (Draco-like Plummer, M 6e5 Msun, a 0.2 kpc): central tau
    M = 6e5 * MSUN; a = 200 * PC; tau_d = (math.sqrt(2) * G * M / a ** 3 + T_HOST) / Tst
    return dict(ratio_max=worst, scaledB_max=worst * abs(BKT), newton_plus_A=NA, B_KT40=BKT, total_min=NA - worst * abs(BKT) * 1.0,
                toward_plane=bool(NA - worst * abs(BKT) > 0), negligible=bool(worst * abs(BKT) < 0.01 * NA), table=tab,
                direct_B_over_A=dirr, dwarf_tau0=tau_d, dwarf_virial_bound_kms2=3 * tau_d * 5.54923,
                tau_mw=(1e-30 + T_HOST) / Tst)

def finish(name):
    RES["checks"] = CHK; RES["peak_gb"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 ** 3
    json.dump(RES, open(os.path.join(HERE, name + ".json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, name + ".out"), "w").write("\n".join(OUT) + "\n")

def fmt_rows(f, Tst, rows):
    m1 = rows["M1"]
    for geo, v in m1.items():
        P(f"   M1 {geo:8s}: tau {v['tau']:.3f} qmax {v['qmax']:.3f} c* {v['cstar_kms']:+.4f} km/s vs c_s {v['cs_kms']:.4f} | Xi {v['Xi']:.4g} | t_g(kL=10) {v['tg_yr']:.4g} yr vs t_ff {v['tff_yr']:.4g}, t_sc {v['tsc_yr']:.4g}, line {v['tline_yr']:.4g} -> {'UNSTABLE' if v['unstable'] else 'stable'}")
    for M in ("M2", "M3"):
        v = rows[M]
        P(f"   {M} r {v['r_kAU']:.3f} kAU: tau {v['tau']:.3f} qmax {v['qmax']:.3f} g0 {v['g0']:.3e} N {v['N']:.4g} m^2 | Xi {v['Xi']:.4g} -> {'UNSTABLE' if v['unstable'] else 'stable'}  (c* if rho = T*/4piG: {v['cstar_if_rho_eq_Tstar_kms']:.4f} km/s)")
        for nm, c in v["comps"].items(): P(f"       {nm:18s}: c* {c['cstar_ms']:+.4g} m/s vs {c['kind']} {c['c_kms']:.4g} km/s (ratio^2 {c['ratio']:.3g})")
    for nm, v in rows["M4"].items():
        w = v["worst"]; nr = v["at_tau_closest_1"]
        P(f"   M4 {nm}: worst r/a {w['u']:.2f} tau {w['tau']:.3g} c* {w['cstar_kms']:+.4f} km/s vs sigma {w['sigma_kms']:.3f} (Xi {w['Xi']:.4g}); at tau~1 (r/a {nr['u']:.2f}, tau {nr['tau']:.3g}): c* {nr['cstar_kms']:+.4f} vs {nr['sigma_kms']:.3f} -> {'UNSTABLE' if v['unstable'] else 'stable'}")

if MODE in ("main", "mutate"):
    os.nice(0)
    P(f"GQS1 {MODE}  (W sign {SIGN_W:+.0f})")
    if MODE == "main": controls_and_symbolic()
    RES["a"] = {}; RES["b"] = {}; RES["c"] = {}; RES["KP"] = {}
    for f in ("canonical", "alt"):
        for Tst in TSTARS[f]:
            key = f"{f}|{Tst!r}"; a0 = A0[f]
            P(f"\n== {f}  T* {Tst:.3g}  (a0 {a0}) ==")
            if MODE == "main":
                P("  (a) c*^2_max(g0, T) [m^2/s^2] (rho = total, max over n and admissible H); c*_max [km/s]:")
                tabA = {}
                for gr in (0.1, 0.3, 1, 3, 10):
                    line = []
                    for tr in (0.01, 0.1, 0.3, 1, 3, 10, 100):
                        v, arg = cstar2_max(gr * a0, tr * Tst, Tst, a0); tabA[f"{gr}|{tr}"] = dict(c2=v, shape=arg)
                        line.append(f"{math.copysign(math.sqrt(abs(v)), v) / 1e3:+.3g}")
                    P(f"    g0 {gr:>4} a0: " + "  ".join(line) + "   (T/T* = 0.01 0.1 0.3 1 3 10 100)")
                RES["a"][key] = tabA
            rows = media(f, Tst); RES["b"][key] = rows; P("  (b) media:"); fmt_rows(f, Tst, rows)
            if MODE == "main":
                RES["c"][key] = c = mw_rows(f, Tst)
                P(f"  (c) MW R12 z0.3: |B_GQS/B_KT40| <= {c['ratio_max']:.3g}; scaled B term <= {c['scaledB_max']:.3g} (km/s)^2/kpc vs Newton + A {c['newton_plus_A']:.1f}; toward plane: {c['toward_plane']}; negligible (<1 %): {c['negligible']}; direct B/A estimate {c['direct_B_over_A']:.3g}; tau there ~ {c['tau_mw']:.2g}")
                P(f"      dwarf (Draco-like Plummer): central tau {c['dwarf_tau0']:.3g}; screen virial bound 3 tau |A| = {c['dwarf_virial_bound_kms2']:.3g} (km/s)^2 vs KT40's A 5.549, B -25.97")
                # KP planted convex screen
                kpmax = max(cstar2_max(gr * a0, tr * Tst, Tst, a0, Sform="lin")[0] for gr in (0.1, 1, 10) for tr in (0.01, 1, 100))
                rk = media(f, Tst, Sform="lin"); RES["KP"][key] = dict(maxc2=kpmax, unstable=unstable_media(rk))
                P(f"  KP planted convex: max c*^2 on grid {kpmax:.3g} (must be <= 0); unstable media {unstable_media(rk)}")
    if MODE == "main":
        check("KP", all(v["maxc2"] <= 0 and not v["unstable"] for v in RES["KP"].values()), "planted convex screen: no growth anywhere")
    finish("gqs1" if MODE == "main" else "gqs1_MUTATE")

if MODE == "grade":
    J = json.load(open(os.path.join(HERE, "gqs1.json"))); JM = json.load(open(os.path.join(HERE, "gqs1_MUTATE.json")))
    ok_ctrl = all(J["checks"].values()) and J["peak_gb"] < 1.0
    WORDS = {}; LEAN = {}
    for f in ("canonical", "alt"):
        keys = [k for k in J["b"] if k.startswith(f + "|")]
        mut_changes = any(verdict_keys(J["b"][k])[vk] != verdict_keys(JM["b"][k])[vk] for k in keys for vk in verdict_keys(J["b"][k]))
        P(f"[{f}] MUTATE changes a verdict: {mut_changes}"); CHK[f"MUTATE_{f}"] = mut_changes
        un = sorted(set(m for k in keys for m in unstable_media(J["b"][k])))
        if not (ok_ctrl and mut_changes): w = "NOT EVALUABLE"
        elif un: w = "UNSTABLE IN " + "; ".join(un)
        else: w = "STABILISED IN EVERY MEDIUM"
        WORDS[f] = w; P(f"[{f}] WORD: {w}")
        lr = []
        for k in keys:
            R = J["b"][k]
            for g_, v in R["M1"].items(): lr.append(("M1", g_, v["Xi"], v["tg_yr"] / v["tline_yr"]))
            for m in ("M2", "M3"): lr.append((m, "", R[m]["Xi"], R[m]["tg_yr"] / R[m]["tline_yr"]))
            for nm, v in R["M4"].items(): lr.append(("M4", nm, v["worst"]["Xi"], v["tg_yr"] / v["tline_yr"]))
        LEAN[f] = [dict(m=m, sub=s, xi=int(math.floor(xi * 1e6)) if xi > 0 else 0, tg=(int(math.ceil(t * 1e6)) if math.isfinite(t) else 10 ** 18)) for m, s, xi, t in lr]
    RES.update(words=WORDS, lean=LEAN, controls=dict(J["checks"], **{k: v for k, v in CHK.items()}))
    finish("gqs1_grade")
