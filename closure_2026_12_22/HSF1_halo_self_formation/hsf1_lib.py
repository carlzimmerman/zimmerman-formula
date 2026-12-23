"""HSF1: set-up, start, and reading of runs of hsf1_core.c. Rules FROZEN_CRITERIA.md sections 3 to 5. Adopts nothing."""
import sys, os, ctypes as C, subprocess, hashlib; sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.environ.get("HSF1_SCRATCH", "/tmp/hsf1"); os.makedirs(SC, exist_ok=True)
G = 4.300917270e-6; TU = 0.9777922; A0 = dict(canonical=9.3603e-11 * 3.0856775814913673e13, alt=1.1312e-10 * 3.0856775814913673e13)   # kpc (km/s)^2/Msun; Gyr per kpc/(km/s); (km/s)^2/kpc
h = 0.674; H0 = 0.1 * h; Ob = 0.0224 / h ** 2; SHARE = 5.41; Om = Ob * (1 + SHARE); OL = 1 - Om; rb0 = 3 * (H0) ** 2 / (8 * np.pi * G) * Ob                          # H0 in km/s/kpc; mean ordinary density today
HALF = {9: 2.0, 10: 4.0, 11: 8.0}; dbl = np.ctypeslib.ndpointer(float, flags="C")
PAR = "a0 theta mu0 mue zs zw npow muk H0 OL Om rhob0 Mb ah XR xR share tg Tg rmin reading expand cfl eps key mutf dtmax gap drag move maxit".split(); NC = 9
class Par(C.Structure): _fields_ = [(k, C.c_double) for k in PAR]
def lib():
    src = open(f"{HERE}/hsf1_core.c", "rb").read(); so = f"{SC}/hsf1_{hashlib.sha256(src).hexdigest()[:12]}.so"
    if not os.path.exists(so): tmp = f"{so}.{os.getpid()}"; subprocess.run(["cc", "-O3", "-shared", "-fPIC", "-o", tmp, f"{HERE}/hsf1_core.c", "-lm"], check=True); os.replace(tmp, so)
    L = C.CDLL(so); L.run.argtypes = [C.POINTER(Par), C.c_int, dbl, dbl, dbl, dbl, C.c_int, C.c_double, dbl, C.c_int, dbl, dbl, dbl, C.c_long]
    L.run_h.argtypes = [C.POINTER(Par), C.c_int, dbl, dbl, dbl, C.c_double, dbl, C.c_int, dbl, dbl, dbl, C.c_long]
    L.c_hold.argtypes = [C.c_int, dbl, dbl, C.c_double, C.c_double, C.c_double, C.c_int, C.c_double, dbl, dbl]
    for f in (L.c_finv, L.c_eta): f.restype = C.c_double; f.argtypes = [C.c_double] * 3
    L.c_u1.restype = C.c_double; L.c_u1.argtypes = [C.c_double] * 2; L.c_term.argtypes = [C.c_double] * 3 + [dbl]; return L
L = lib(); law = lambda y: y / 2 + np.sqrt(y * y / 4 + y)
def aoft(t): return (Om / OL) ** (1 / 3) * np.sinh(1.5 * np.sqrt(OL) * H0 * np.asarray(t, float)) ** (2 / 3)                                                      # t in code units
def tofa(a): return np.arcsinh((np.asarray(a, float)) ** 1.5 * np.sqrt(OL / Om)) / (1.5 * np.sqrt(OL) * H0)
TODAY = float(tofa(1.0))
def dust_delta(tg, ti):
    """growing-mode excess at time ti so that a dust ball of the mean universe plus that excess turns round at tg (code units)"""
    a = float(aoft(ti)); H = H0 * np.sqrt(Om / a ** 3 + OL)
    def tturn(d):
        r, v, t = 1 - d / 3, H * (1 - 2 * d / 3), ti; gm = 0.5 * Om * H0 ** 2 / a ** 3
        while v > 0 and t < 50 * tg:
            dt = 2e-3 * r / max(v, 0.03 * H * r) if v > 0 else 0; dt = min(dt, 0.01 * tg); k = lambda r_: -gm / r_ ** 2 + OL * H0 ** 2 * r_
            vm = v + dt / 2 * k(r); r2 = r + dt * vm; v2 = vm + dt / 2 * k(r2)
            if v2 <= 0: return t + dt * v / (v - v2)
            r, v, t = r2, v2, t + dt
        return t
    lo, hi = 1e-4, 1.5
    for _ in range(45):
        c = np.sqrt(lo * hi); lo, hi = (lo, c) if tturn(c) < tg else (c, hi)
    return np.sqrt(lo * hi)
def start(lgM, X, delta, zi, dl=0.03, coarse=0.08, xout=None, rmin=0.3):
    """shell radii, speeds, enclosed charge at redshift zi: Hubble flow with a growing-mode excess delta inside the region of X M_b, falling as 1/volume outside"""
    Mb = 10.0 ** lgM; xR = (3 * X * Mb / (4 * np.pi * rb0)) ** (1 / 3); xout = xout or max(5000.0, 4 * xR); rc = SHARE * rb0; Mx = lambda x: 4 * np.pi / 3 * rc * x ** 3; a = 1 / (1 + zi); lo = Mx(rmin / a) * 1.5; g = [lo]
    while g[-1] < Mx(xout): m = g[-1]; g.append(m * np.exp(dl if 0.003 * Mb * SHARE < m < 40 * Mb * SHARE else coarse))
    M = np.array(g); x = (M / (4 * np.pi / 3 * rc)) ** (1 / 3); d = delta * np.minimum(1, (xR / x) ** 3); H = H0 * np.sqrt(Om / a ** 3 + OL); r = a * x * (1 - d / 3); v = H * a * x * (1 - 2 * d / 3); v[-1] = H * r[-1]; return r, v, M, xR
MUCASE = {"4": (4, 0, 0), "6.3": (6.3, 0, 0), "10": (10, 0, 0), "STEP": (6.3, 1, 0), "POWER": (6.3, 2, 4), "2": (2, 0, 0)}; TODAYMU = lambda mu: MUCASE[mu][0] * 1e-3; RP = np.array([10.0, 20.0, 50.0])
def run(lgM, foot, mu, tg, Tg, start_kind, reading="S", theta=0.8, zi=20.0, X=None, dl=0.03, coarse=0.08, ng=300, cfl=0.3, body=1.0, nout=137, key=1, mutf=1.0, maxstep=6_000_000, half_delta=1.0, drag=0.0, gap=1e-4, eps=1e-4, xout=None, rmin=1.0, move=0.1, maxit=15):
    X = X or {"none": 1, "X1": 1, "X3": 3}[start_kind]; ti = float(tofa(1 / (1 + zi))); d = 0.0 if start_kind == "none" else half_delta * dust_delta(tg / TU, ti); r, v, M, xR = start(lgM, X, d, zi, dl, coarse, xout, rmin); m0, muk, npow = MUCASE[mu]
    p = Par(a0=A0[foot], theta=theta, mu0=m0 * 1e-3, mue=1.0, zs=2.0, zw=0.5, npow=npow, muk=muk, H0=H0, OL=OL, Om=Om, rhob0=rb0, Mb=10.0 ** lgM, ah=body * HALF[lgM] / (1 + np.sqrt(2)), XR=X, xR=xR, share=SHARE, tg=tg / TU, Tg=Tg / TU, rmin=rmin, reading={"S": 0, "H": 1, "M": 2}[reading], expand=1, cfl=cfl, eps=eps, key=key, mutf=mutf, dtmax=0.02, gap=gap, drag=drag, move=move, maxit=maxit)
    m = 0.5 * (np.append(M[1:], M[-1]) - np.append(0, M[:-1])) if reading == "S" else np.diff(np.append(0, M))
    tout = np.linspace(ti + 1e-9, TODAY, nout)
    if reading == "H":                                                            # the same start put on a fixed mesh that ends in the mean universe
        a = 1 / (1 + zi); re = 5000.0; f = np.geomspace(rmin, re, ng + 1); Mr = lambda x: 4 * np.pi / 3 * SHARE * rb0 * (x / a) ** 3; H = H0 * np.sqrt(Om / a ** 3 + OL); i = f > r[-1]; Mm = np.where(i, Mr(f), np.interp(f ** 3, np.append(0, r) ** 3, np.append(0, M))); vv = np.where(i, H * f, f * np.interp(f, r, v / r)); out = np.zeros((nout, ng + 1, NC)); diag = np.zeros((nout + 1, 8)); X0 = np.zeros(ng)
        rc = L.run_h(C.byref(p), ng + 1, f.copy(), vv, Mm, ti, tout, nout, out.reshape(-1), diag.reshape(-1), X0, maxstep); return dict(rc=rc, t=diag[:-1, 0] * TU, out=out, diag=diag[:-1], last=diag[-1], p=p, X=X0, n=int(diag[-1, 0]), xR=xR)
    R = go(p, r, v, M, m, ng, ti, tout, maxstep); R["xR"] = xR; return R
def go(p, r, v, M, m, ng, t, tout, maxstep=6_000_000, X0=None):
    N = len(r); out = np.zeros((len(tout), N, NC)); diag = np.zeros((len(tout) + 1, 8)); X = np.zeros(ng) if X0 is None else np.array(X0, float)
    rc = L.run(C.byref(p), N, r.copy(), v.copy(), M.copy(), m.copy(), ng, t, np.array(tout, float), len(tout), out.reshape(-1), diag.reshape(-1), X, maxstep)
    return dict(rc=rc, t=diag[:-1, 0] * TU, out=out, diag=diag[:-1], last=diag[-1], p=p, X=X, n=int(diag[-1, 0]))
def body(lgM, r, size=1.0, M=None): ah = size * HALF[lgM] / (1 + np.sqrt(2)); return (M or 10.0 ** lgM) * (r / (r + ah)) ** 2
def hold(rf, Mf, foot, mu, theta=0.8, key=1, eps=1e-4, X=None):
    """hold equation for a given charge: depth S and pull u at the faces, and X at the cells"""
    n = len(rf) - 1; X = np.full(n, 1e-3 * (G / A0[foot]) * Mf[-1] / rf[-1] + 1e-12) if X is None else X.copy(); P = np.zeros(n + 1); s = L.c_hold(n, rf, Mf, A0[foot], mu, theta, key, eps, X, P); D = (rf[2:] ** 3 - rf[:-2] ** 3) / (6 * rf[1:-1] ** 2); u = np.zeros(n + 1); u[1:-1] = (X[:-1] - X[1:]) / D; S = np.zeros(n + 1); S[1:-1] = mu * 0.5 * (X[1:] + X[:-1]); return s, u, S, X
def qlaw(lgM, r, foot, size=1.0, M=None): b = body(lgM, r, size, M); y = G * b / r ** 2 / A0[foot]; return (law(y) - y) * r ** 2 * A0[foot] / G      # the law's own charge inside r
_st = {}
def static(lgM, foot, mu, theta=0.8, size=1.0, M=None, n=1200, rin=2.0, rout=5000.0):
    """largest static halo of the term round the body (mu per kpc): R_s, Q_s. The law must hold, u >= u1(S), from rin to the edge"""
    k = (lgM, foot, mu, theta, size, M, n, rin)
    if k in _st: return _st[k]
    rf = np.geomspace(0.3, rout, n + 1)
    def ok(R):
        q = qlaw(lgM, np.minimum(rf, R), foot, size, M); q[0] = 0; s, u, S, X = hold(rf, q, foot, mu, theta); i = (rf >= rin) & (rf <= R); return s >= 0 and all(u[j] >= L.c_u1(S[j], theta) * (1 - 1e-3) for j in np.where(i)[0])
    lo, hi = 2.05 * rin / 2, 1000.0
    if not ok(lo): return 0.0, 0.0
    for _ in range(22):
        c = np.sqrt(lo * hi); lo, hi = (c, hi) if ok(c) else (lo, c)
    _st[k] = (lo, float(qlaw(lgM, np.array([lo]), foot, size, M)[0])); return _st[k]
EV = np.geomspace(2.0, 400.0, 160)
def profile(o, p, xR, foot, mu, theta, reading, X=None, n=500):
    """one output on a fixed mesh: charge between shells even in r^3, field solved again there. Returns M, v, u, u1, total pull (a0), law pull (a0) at EV"""
    o = o[np.argsort(o[:, 0])]; r = o[:, 0]; rf = np.geomspace(0.3, min(r[-1], 5000.0), n + 1); Mf = np.interp(rf ** 3, np.append(0, r) ** 3, np.append(0, o[:, 2])); Mf[0] = 0; s, u, S, X = hold(rf, Mf, foot, mu, theta, X=X)
    M = np.interp(EV, rf, Mf); b = p.Mb * (EV / (EV + p.ah)) ** 2; bg = 4 * np.pi / 3 * rb0 * EV ** 3 - p.Mb * np.minimum(1, (EV / xR) ** 3); g = G * (b + bg + M) / EV ** 2 / A0[foot]
    if reading == "M": m = np.diff(np.append(0, o[:, 2])); e = np.append(1.5, np.sqrt(EV[1:] * EV[:-1])); e = np.append(e, 450); k = np.digitize(r, np.geomspace(1.8, 440, 28)) ; c = np.sqrt(np.geomspace(1.8, 440, 28)[1:] * np.geomspace(1.8, 440, 28)[:-1]); v = np.interp(EV, c, [np.sqrt(np.mean(o[k == q + 1, 1] ** 2)) if np.any(k == q + 1) else 0 for q in range(27)])      # streams overlap: root mean square speed per bin
    else: v = np.interp(EV, r, o[:, 1])
    ui = np.interp(EV, rf, u); return s, X, M, v, ui, np.array([L.c_u1(q, theta) for q in np.interp(EV, rf, S)]), g, law(G * b / EV ** 2 / A0[foot])
def held(v, u, u1, g, foot):
    ok = (u > u1) & (np.abs(v) < 0.1 * np.sqrt(g * A0[foot] * EV)) & (np.abs(u / g - 1) < 0.1); return EV[-1] if ok.all() else (0.0 if not ok[0] else float(EV[np.argmin(ok) - 1]))
def measure(R, lgM, foot, mucase, tg, theta=0.8, reading="S", size=1.0):
    """the frozen quantities of section 5 and of addendum A1 for one run"""
    Rs, Qs = static(lgM, foot, TODAYMU(mucase), theta, size); q = dict(rc=int(R["rc"]), steps=int(R["last"][1]), fail=int(R["last"][2]), t=float(R["last"][4] * TU), Rs=Rs, Qs=Qs / 10.0 ** lgM, region=R["p"].XR * SHARE)
    if R["n"] < len(R["t"]): q["stopped"] = True; return q
    pr = []; X = None; a = [float(aoft(t / TU)) for t in R["t"]]
    for k in range(R["n"]):
        if R["t"][k] < 0.3 * tg: continue
        mu = L_mu(R["p"], a[k]); z = profile(R["out"][k], R["p"], R["xR"], foot, mu, theta, reading, X); X = z[1] if z[0] >= 0 else None; pr.append((R["t"][k],) + z[2:] + (z[0],))
    t = np.array([z[0] for z in pr]); last = [z for z in pr if z[0] > t[-1] - 0.5]; av = [np.mean([z[i] for z in last], 0) for i in range(1, 7)]; M, v, u, u1, g, gl = av; hr = np.array([held(z[2], z[3], z[4], z[5], foot) for z in pr]); ok = hr >= Rs / 4
    i = len(ok) - 1
    while i >= 0 and ok[i]: i -= 1
    q.update(A=float(np.interp(Rs, EV, M) / Qs), held=held(v, u, u1, g, foot), pull=[float(np.interp(x, EV, g / gl)) for x in RP], push=[float(np.interp(x, EV, u / gl)) for x in RP], M=[float(np.interp(x, EV, M) / 10.0 ** lgM) for x in (10, 20, 50, 100, 200)], vRs=float(np.interp(Rs, EV, v / np.sqrt(g * A0[foot] * EV))), tset=float(t[i + 1] - tg) if i + 1 < len(ok) else None, tcross=float(R["last"][5] * TU) if R["last"][5] > 0 else None, rcross=float(R["last"][6]), hold_fail=int(sum(z[-1] < 0 for z in pr)), heldnow=float(hr[-1]), Amax=float(max(np.interp(Rs, EV, z[1]) for z in pr) / Qs))
    w = [o[o[:, 0] < 100, 1] for o, x in zip(R["out"], R["t"]) if x > 1.0]; q["vout"] = float(max(x.max() if len(x) else 0 for x in w))      # largest outward speed inside 100 kpc after 1 Gyr: a watch for a numerical blast
    q["forms"] = bool(q["held"] >= Rs / 4)
    if reading == "S": o = R["out"][R["n"] - 1]; j = o[:, 0] < Rs; m = np.diff(np.append(0, o[:, 2]))[j]; w = float((m * o[j, 7]).sum()); q["loss"] = w / max(float(m.sum()), 1e-9); q["share"] = w / max(float((m * o[j, 8] ** 2 / 2).sum()), 1e-9)
    return q
def L_mu(p, a):
    z = 1 / a - 1; return p.mu0 if p.muk == 0 else p.mu0 * np.exp(np.log(p.mue / p.mu0) * 0.5 * (1 + np.tanh((z - p.zs) / p.zw))) if p.muk == 1 else p.mu0 * (1 + z) ** p.npow
