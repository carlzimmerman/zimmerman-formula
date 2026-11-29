#!/usr/bin/env python3
# PAY3 stage A (blind builder): the dust-to-halo energy ledger, built from FROZEN_CRITERIA.md only.
# kappa = 1/2 FITTED; not theory closed. Adopts nothing.
# Cold dark energy is a gravitating field component (never a particle).
# Units: r_M = sqrt(G M_b/a0), M_b, a0, eps0 = G M_b^2/r_M. Env PAY3_MUTATE=M1..M4 selects a mutation arm.
import os, sys, json, math, hashlib, time
import numpy as np
import mpmath as mp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
MUT = os.environ.get("PAY3_MUTATE", "").strip().upper()
if MUT not in ("", "M1", "M2", "M3", "M4"):
    sys.exit("unknown PAY3_MUTATE")
STEM = "pay3_ledger" + ("_MUTATE_" + MUT if MUT else "")
mp.mp.dps = 34
TAG = "kappa = 1/2 FITTED; not theory closed. Adopts nothing."
T0 = time.time()
LINES = []


def out(s=""):
    print(s)
    LINES.append(s)


# ---------------------------------------------------------------- seal
def check_seal():
    crit = open(os.path.join(HERE, "FROZEN_CRITERIA.md"), "rb").read()
    h = hashlib.sha256(crit).hexdigest()
    seal = open(os.path.join(HERE, "SEAL.md")).read()
    ok = h in seal
    return h, ok


# ---------------------------------------------------------------- model (section 1, 2)
def xt_of(Xs):
    Xs = mp.mpf(Xs)
    if MUT == "M4":
        return Xs  # mutation: x_t^2 = X_s^2
    return mp.sqrt(Xs * (1 + Xs))


def Xprof(x):  # X(x) = (sqrt(1+4x^2)-1)/2, written stably
    s = mp.sqrt(1 + 4 * x * x)
    return 2 * x * x / (1 + s)


def dXprof(x):
    return 2 * x / mp.sqrt(1 + 4 * x * x)


def w_in(x):  # X(x)/x^2 = 2/(1+s)
    return 2 / (1 + mp.sqrt(1 + 4 * x * x))


def omw_in(x):  # 1 - w inside = 4x^2/(1+s)^2
    s = mp.sqrt(1 + 4 * x * x)
    return 4 * x * x / (1 + s) ** 2


def phiW(w, omw):
    """support energy density per x^2 (eps0 units): -w - ln(1-w) (base); M1: w - ln(1+w)."""
    if MUT == "M1":
        if w < mp.mpf("0.01"):
            return mp.fsum((-1) ** n * w ** n / n for n in range(2, 60))
        return w - mp.log(1 + w)
    if w < mp.mpf("0.01"):
        return mp.fsum(w ** n / n for n in range(2, 60))
    return -w - mp.log(omw)


def Asup(w, omw=None):
    if MUT == "M1":
        return w / (1 + w)
    if omw is None:
        omw = 1 - w
    return w / omw


def geom_points(lo, hi, ratio=4):
    pts = [lo]
    while pts[-1] * ratio < hi:
        pts.append(pts[-1] * ratio)
    pts.append(hi)
    return pts


def inner_points(xt):
    lo = min(xt, mp.mpf(1)) * mp.mpf("1e-3")
    return [mp.mpf(0)] + geom_points(lo, xt)


def E_bh_quad(Xs, b=None):
    xt = xt_of(Xs)
    if b is None:
        f = lambda x: dXprof(x) / x
    else:
        b = mp.mpf(b)
        f = lambda x: dXprof(x) / mp.sqrt(x * x + b * b)
    return -mp.quad(f, inner_points(xt))


def E_bh_closed(Xs):
    return -mp.asinh(2 * xt_of(Xs))


def E_hhN_quad(Xs):
    Xs = mp.mpf(Xs)
    xt = xt_of(Xs)
    inside = mp.quad(lambda x: w_in(x) ** 2 * x * x, inner_points(xt))
    outside = mp.quad(lambda x: Xs ** 2 / (x * x), [xt, 10 * xt, mp.inf])
    return -(inside + outside) / 2


def E_hhN_closed(Xs):
    xt = xt_of(Xs)
    return -(xt - mp.asinh(2 * xt) / 2)


def E_W_quad(Xs):
    """section 2: Int_0^inf [-w - ln(1-w)] x^2 dx, split at x_t; outside in u = x - sqrt(X_s)."""
    Xs = mp.mpf(Xs)
    xt = xt_of(Xs)
    inside = mp.quad(lambda x: phiW(w_in(x), omw_in(x)) * x * x, inner_points(xt))
    a = mp.sqrt(Xs)
    if MUT == "M4":
        u0 = xt - a
    else:
        u0 = a * Xs / (mp.sqrt(1 + Xs) + 1)  # x_t - a, stable
    if u0 <= 0:
        return mp.nan  # w >= 1 outside: support undefined

    def fo(u):
        x = a + u
        w = Xs / (x * x)
        omw = u * (2 * a + u) / (x * x)
        if MUT != "M1" and omw <= 0:
            return mp.nan
        return phiW(w, omw) * x * x

    uend = max(xt, mp.mpf(1)) * mp.mpf("1e4")
    pts = geom_points(u0, uend)
    outside = mp.quad(fo, pts) + mp.quad(fo, [uend, mp.inf])
    return inside + outside


_LCACHE = {}


def ledger(Xs):
    key = mp.nstr(mp.mpf(Xs), 30)
    if key not in _LCACHE:
        _LCACHE[key] = _ledger(Xs)
    return _LCACHE[key]


def _ledger(Xs):
    Xs = mp.mpf(Xs)
    xt = xt_of(Xs)
    Ebh = E_bh_quad(Xs)
    EhN = E_hhN_quad(Xs)
    EW = E_W_quad(Xs)
    if MUT == "M2":
        EW_eff = mp.mpf(0)  # U_rep replaced by E_hhN
        Urep = EhN
    else:
        EW_eff = EW
        Urep = EW + EhN
    EH = Ebh + Urep
    Wn = Ebh + EhN
    if MUT == "M3":
        EF = abs(Wn) + Wn  # T = |W|
    else:
        EF = Wn / 2  # 2T + W = 0
    return dict(Xs=Xs, xt=xt, E_bh=Ebh, E_hhN=EhN, E_W=EW_eff, U_rep=Urep, E_H=EH, E_F=EF,
                D_fix=EH - Wn, D_vir=EH - EF)


def E_H(Xs):
    return ledger(Xs)["E_H"]


def D_vir(Xs):
    return ledger(Xs)["D_vir"]


def mu_closed(Xs):  # KA3 as written
    Xs = mp.mpf(Xs)
    xt = xt_of(Xs)
    a = mp.sqrt(Xs)
    if MUT == "M4":
        dm = xt - a
    else:
        dm = a * Xs / (mp.sqrt(1 + Xs) + 1)
    if dm <= 0:
        return mp.nan  # w >= 1 at the edge: undefined
    return -1 / xt + Xs * (mp.log((xt + a) / dm) / (2 * a) - 1 / xt)


def mu_fd(Xs, rel=mp.mpf("1e-6")):
    Xs = mp.mpf(Xs)
    h = Xs * rel
    return (E_H(Xs + h) - E_H(Xs - h)) / (2 * h)


def e_circ(Xs):
    xt = xt_of(Xs)
    return -(1 + mp.mpf(Xs)) / (2 * xt)


def label(d):
    if d is None or not (d == d) or isinstance(d, mp.mpc):
        return "UNDEFINED"
    if d < -0.01:
        return "RELEASES"
    if d > 0.01:
        return "ABSORBS"
    return "NEUTRAL"


def fmt(v, n=10):
    try:
        return mp.nstr(mp.mpf(v), n)
    except Exception:
        return str(v)


def F(v):
    try:
        return float(v)
    except Exception:
        return None


# ---------------------------------------------------------------- roots
def find_roots(fun, lo, hi, n=60, scanfun=None):
    """sign scan on a log grid of [lo, hi] (scanfun if given, else fun), then brentq on fun in log X."""
    xs = np.logspace(math.log10(lo), math.log10(hi), n)
    vals = [F((scanfun or fun)(x)) for x in xs]
    roots = []
    signs = []
    for i in range(len(xs)):
        signs.append(None if vals[i] is None or not math.isfinite(vals[i]) else (1 if vals[i] > 0 else -1))
    for i in range(len(xs) - 1):
        if signs[i] is None or signs[i + 1] is None:
            continue
        if signs[i] != signs[i + 1]:
            r = brentq(lambda lx: F(fun(10 ** lx)), math.log10(xs[i]), math.log10(xs[i + 1]),
                       xtol=1e-13, rtol=1e-14)
            roots.append(10 ** r)
    return roots, xs, vals


# ---------------------------------------------------------------- KA4 (b),(c): discrete held shells
def phiU_np(w):
    """phi_W - w^2/2 (numpy), base or M1."""
    w = np.asarray(w, dtype=float)
    if MUT == "M1":
        return w - np.log1p(w) - w * w / 2
    return -w - np.log1p(-w) - w * w / 2


def A_np(w):
    if MUT == "M1":
        return w / (1 + w)
    return w / (1 - w)


def P_mp(c, x):
    """antiderivative in x of [-w - ln(1-w) - w^2/2] x^2, w = c/x^2 (base form; zero at infinity)."""
    c = mp.mpf(c)
    x = mp.mpf(x)
    if c == 0:
        return mp.mpf(0)
    if x == mp.inf:
        return mp.mpf(0)
    a = mp.sqrt(c)
    return (-c * x / 3 - x ** 3 / 3 * mp.log(1 - c / (x * x))
            - a ** 3 / 3 * mp.log((x + a) / (x - a)) + c * c / (2 * x))


def shells(Xs, N):
    xt = float(xt_of(Xs))
    xk = xt * np.arange(1, N + 1) / N
    s = np.sqrt(1 + 4 * xk ** 2)
    M = 2 * xk ** 2 / (1 + s)
    if MUT != "M4":
        M[-1] = float(Xs)
    m = np.diff(np.concatenate([[0.0], M]))
    return xk, M, m


def energy_parts_mp(r, v, M, m):
    N = len(r)
    K = mp.fsum(mp.mpf(m[i]) * mp.mpf(v[i]) ** 2 / 2 for i in range(N))
    Ebh = -mp.fsum(mp.mpf(m[i]) / mp.mpf(r[i]) for i in range(N))
    U = mp.mpf(0)
    EN = mp.mpf(0)
    for k in range(N):
        rk = mp.mpf(r[k])
        rk1 = mp.inf if k == N - 1 else mp.mpf(r[k + 1])
        U += P_mp(M[k], rk1) - P_mp(M[k], rk)
        inv1 = mp.mpf(0) if k == N - 1 else 1 / rk1
        EN += mp.mpf(M[k]) ** 2 / 2 * (inv1 - 1 / rk)
    if MUT == "M2":
        Urep = EN  # mutation: U_rep replaced by E_hhN
    else:
        Urep = U
    return K, Ebh, Urep, EN


def ka4b(Xs=5.41, N=200, scale=1.1):
    xk, M, m = shells(Xs, N)
    r = xk * scale
    Mprev = np.concatenate([[0.0], M[:-1]])
    wp = M / r ** 2
    wm = Mprev / r ** 2
    # section 1 force, averaged over the shell's own mass (w runs from w- to w+ across the shell)
    gx, gw = np.polynomial.legendre.leggauss(40)
    Fs1 = np.empty(N)
    Fmid = np.empty(N)
    for k in range(N):
        ww = (wp[k] - wm[k]) / 2 * gx + (wp[k] + wm[k]) / 2
        Fs1[k] = -1 / r[k] ** 2 + np.sum(gw * (A_np(ww) - ww)) / 2
        wmid = (wp[k] + wm[k]) / 2
        Fmid[k] = -1 / r[k] ** 2 + A_np(wmid) - wmid
    # minus gradient of E_bh + U_rep by centred finite differences (mpmath, local terms)
    Fg = np.empty(N)
    with mp.workdps(50):
        for k in range(N):
            rk = mp.mpf(r[k])
            h = rk * mp.mpf("1e-15")

            def Eloc(x):
                e = -mp.mpf(m[k]) / x
                lo = mp.mpf(Mprev[k])
                hi = mp.mpf(M[k])
                if MUT == "M2":
                    e += lo ** 2 / (2 * x) - hi ** 2 / (2 * x)  # x-dependent E_hhN interval pieces
                else:
                    e += P_mp(lo, x) - P_mp(hi, x)
                return e

            Fg[k] = float(-(Eloc(rk + h) - Eloc(rk - h)) / (2 * h) / mp.mpf(m[k]))
    rel = np.abs(Fs1 - Fg) / np.abs(Fs1)
    relmid = np.abs(Fmid - Fg) / np.abs(Fg)
    return dict(Xs=Xs, N=N, scale=scale, max_rel=float(rel.max()), max_rel_midpoint_force=float(relmid.max()),
                passed=bool(rel.max() < 1e-4))


def ka4c(Xs=5.41, N=200, scale=1.1, tmax=50.0, wcap=1 - 1e-6):
    xk, M, m = shells(Xs, N)
    Mprev = np.concatenate([[0.0], M[:-1]])
    r0 = xk * scale

    def rhs(t, y):
        r = y[:N]
        v = y[N:]
        wp = M / r ** 2
        wm = Mprev / r ** 2
        dw = wp - wm
        if MUT == "M2":
            # M2 changes the energy, not the section 1 force
            acc = -1 / r ** 2 + (base_phiU(wp) - base_phiU(wm)) / dw
        else:
            acc = -1 / r ** 2 + (phiU_np(wp) - phiU_np(wm)) / dw
        return np.concatenate([v, acc])

    def ev(t, y):
        return wcap - np.max(M / y[:N] ** 2)
    ev.terminal = True
    ev.direction = -1
    y0 = np.concatenate([r0, np.zeros(N)])
    sol = solve_ivp(rhs, (0, tmax), y0, method="DOP853", rtol=1e-13, atol=1e-15, events=ev, dense_output=True)
    tend = float(sol.t[-1])
    ts = np.linspace(0, tend, 41)
    E1 = []
    E2 = []
    for t in ts:
        y = sol.sol(t)
        K, Ebh, Urep, EN = energy_parts_mp(y[:N], y[N:], M, m)
        E1.append(K + Ebh + Urep)
        E2.append(K + Ebh + EN)
    d1 = max(abs(e - E1[0]) for e in E1)
    d2 = max(abs(e - E2[0]) for e in E2)
    ratio = d2 / d1 if d1 > 0 else mp.inf
    stop = "cap g_h = a0 reached (w = 1 - 1e-6)" if sol.status == 1 else "t = 50"
    return dict(Xs=Xs, N=N, scale=scale, t_end=tend, stop=stop, E0=F(E1[0]), drift_Urep=F(d1),
                drift_rel_Urep=F(d1 / abs(E1[0])), drift_Newton=F(d2), ratio=F(ratio),
                passed=bool(d1 < 1e-8 and ratio >= 1e4))


def base_phiU(w):
    return -w - np.log1p(-w) - w * w / 2


# ---------------------------------------------------------------- main
def main():
    out(TAG)
    out("PAY3 stage A ledger (blind builder). Cold dark energy: a field component, not a particle.")
    out("mutation arm: " + (MUT if MUT else "none (baseline)"))
    h, ok = check_seal()
    out("seal: FROZEN_CRITERIA.md sha256 " + h + (" MATCHES SEAL.md" if ok else " DOES NOT MATCH SEAL.md"))
    if not ok:
        out("seal broken: stop")
        write_outputs({"seal_ok": False})
        sys.exit(2)
    R = {"tag": TAG, "mutation": MUT or None, "seal_sha256": h, "seal_ok": ok}
    KA = {}

    # C1: static balance of held charge is the law sourced by everything not held
    rng = np.random.default_rng(1)
    c1 = 0.0
    for gb in list(10 ** rng.uniform(-4, 4, 50)):
        gb = mp.mpf(gb)
        w = (-gb + mp.sqrt(gb * gb + 4 * gb)) / 2  # root of w/(1-w) = gb + w
        law = (gb + mp.sqrt(gb * gb + 4 * gb)) / 2
        bal = Asup(w) - (gb + w)
        c1 = max(c1, float(abs((gb + w) - law) / law), float(abs(bal) / gb))
    R["C1_max_rel"] = c1
    out("C1 balance A = g_N + g_f + g_h  <=>  g = law(a0, g_N + g_f) [simple law g = (g_b + sqrt(g_b^2 + 4 g_b a0))/2]:"
        " max rel residual %.2e (%s)" % (c1, "holds" if c1 < 1e-20 else "FAILS"))
    out("  with g_f = 0: g_h = X(x)/x^2, X = (sqrt(1+4x^2)-1)/2, x_t^2 = X_s(1+X_s) (rule 5's capped halo)")
    out("C2 (derived): moving dm outward at x changes w by -dm/x^2 just behind it, so d(U_rep)/dr = -dm [phi'(w) - w],"
        " phi(w) = -w - ln(1-w), phi' = w/(1-w) = A; force per mass from -grad(E_bh + U_rep) = A - g_h - g_N,"
        " which is section 1's force. Conserved: kinetic + E_bh + U_rep (checked in KA4).")

    table_X = [0.01, 0.1, 0.5, 1, 2, 5.41, 10, 20.96, 59.5, 100, 1000]

    # KA1
    ka1 = []
    for X in table_X + [1e-6, 1e4]:
        a1 = E_bh_quad(X)
        b1 = E_bh_closed(X)
        a2 = E_hhN_quad(X)
        b2 = E_hhN_closed(X)
        r1 = abs(a1 - b1) / abs(b1)
        r2 = abs(a2 - b2) / abs(b2)
        ka1.append(dict(Xs=X, E_bh_rel=F(r1), E_hhN_rel=F(r2)))
    m1 = max(max(d["E_bh_rel"], d["E_hhN_rel"]) for d in ka1)
    KA["KA1"] = dict(max_rel=m1, passed=bool(m1 < 1e-12), rows=ka1)
    out("KA1 closed forms E_bh = -asinh(2x_t), E_hhN = -[x_t - asinh(2x_t)/2] vs quadrature: max rel %.2e -> %s"
        % (m1, "PASS" if m1 < 1e-12 else "FAIL"))

    # KA2
    lim_s = mp.mpf(1) / 3 + mp.log(2)
    ka2 = []
    ok2 = True
    for X in [1e-6, 1e-8]:
        L = ledger(X)
        EW = L["E_W"]
        v = EW / abs(L["E_hhN"]) - mp.log(1 / mp.mpf(X)) / 2
        res = v - lim_s
        p = bool(abs(res) < 1e-3)
        ok2 &= p
        ka2.append(dict(Xs=X, kind="small", value=F(v), target=F(lim_s), residual=F(res), passed=p))
    for X in [1e4, 1e6]:
        L = ledger(X)
        v = L["U_rep"] - 2 * mp.asinh(mp.sqrt(X)) / 3
        res = v + mp.mpf(4) / 9
        q = L["E_W"] / abs(L["E_hhN"]) - 1
        p = bool(abs(res) < 1e-3 and abs(q) < 1e-3)
        ok2 &= p
        ka2.append(dict(Xs=X, kind="weak", value=F(v), target=-4 / 9, residual=F(res), ratio_minus_1=F(q), passed=p))
    KA["KA2"] = dict(passed=ok2, rows=ka2)
    for d in ka2:
        if d["kind"] == "small":
            out("KA2 small X_s=%g: E_W/|E_hhN| - ln(1/X_s)/2 = %.6f, target 1/3+ln2 = %.6f, residual %.2e %s"
                % (d["Xs"], d["value"], d["target"], d["residual"], "PASS" if d["passed"] else "FAIL"))
        else:
            out("KA2 weak  X_s=%g: U_rep - (2/3)asinh(sqrt X_s) = %.6f, target -4/9, residual %.2e;"
                " E_W/|E_hhN| - 1 = %.2e %s" % (d["Xs"], d["value"], d["residual"], d["ratio_minus_1"],
                                                 "PASS" if d["passed"] else "FAIL"))

    # main table
    rows = []
    for X in table_X:
        L = ledger(X)
        xt = L["xt"]
        Evac = 16 * mp.pi / 3 * xt ** 3
        mu = mu_closed(X)
        rows.append(dict(Xs=X, x_t=F(xt), E_bh=F(L["E_bh"]), E_hhN=F(L["E_hhN"]), E_W=F(L["E_W"]),
                         U_rep=F(L["U_rep"]), E_H=F(L["E_H"]), E_F=F(L["E_F"]), D_fix=F(L["D_fix"]),
                         D_vir=F(L["D_vir"]), mu_H=F(mu), e_circ=F(e_circ(X)), E_vac=F(Evac),
                         f_vac=F(L["D_vir"] / Evac), label=label(L["D_vir"]), _L=L))

    # KA3
    ka3 = []
    for rr in rows:
        X = rr["Xs"]
        fd = mu_fd(X)
        mc = mp.mpf(rr["mu_H"]) if rr["mu_H"] is not None else mp.nan
        mc = mu_closed(X)
        d = abs(fd - mc)
        tol = mp.mpf("1e-8") * max(1, abs(mc))
        ka3.append(dict(Xs=X, mu_closed=F(mc), mu_fd=F(fd), abs_diff=F(d), passed=bool(d < tol)))
    ok3 = all(d["passed"] for d in ka3)
    KA["KA3"] = dict(passed=ok3, max_abs=max(d["abs_diff"] for d in ka3 if d["abs_diff"] is not None)
                     if any(d["abs_diff"] is not None for d in ka3) else None, rows=ka3)
    out("KA3 mu_H closed form vs centred FD of E_H: max |diff| %s -> %s" % (fmt(KA["KA3"]["max_abs"], 3),
                                                                            "PASS" if ok3 else "FAIL"))

    # KA4 (a)
    ka4a = []
    for rr in rows:
        X = mp.mpf(rr["Xs"])
        L = rr["_L"]
        Imu = mp.quad(lambda u: mu_closed(u * u) * 2 * u, [0, mp.sqrt(X) / 8, mp.sqrt(X) / 2, mp.sqrt(X)])
        EW_shell = Imu - L["E_bh"] - L["E_hhN"]
        EWq = E_W_quad(X)
        rel = abs(EWq - EW_shell) / abs(EWq) if EWq == EWq else mp.nan
        if MUT == "M2":
            EWq = L["E_W"]  # zero under M2
            rel = abs(EWq - EW_shell) / abs(EW_shell)
        ka4a.append(dict(Xs=rr["Xs"], E_W_quad=F(EWq), E_W_shellsum=F(EW_shell), rel=F(rel),
                         passed=bool(rel == rel and rel < 1e-12)))
    ok4a = all(d["passed"] for d in ka4a)
    out("KA4a E_W quadrature vs Int mu_H dX - E_bh - E_hhN: max rel %s -> %s"
        % (fmt(max((d["rel"] for d in ka4a if d["rel"] is not None and math.isfinite(d["rel"])), default=float("nan")), 3),
           "PASS" if ok4a else "FAIL"))
    b4 = [ka4b(5.41, 200, 1.1), ka4b(59.5, 200, 1.3)]
    ok4b = all(d["passed"] for d in b4)
    for d in b4:
        out("KA4b X_s=%g N=%d shells at %.1f x equilibrium: section-1 force (shell mass-averaged) vs -grad(E_bh+U_rep)/m:"
            " max rel %.2e -> %s (info: force at the shell's mid mass, max rel %.2e)"
            % (d["Xs"], d["N"], d["scale"], d["max_rel"], "PASS" if d["passed"] else "FAIL",
               d["max_rel_midpoint_force"]))
    c4 = [ka4c(5.41, 200), ka4c(59.5, 120)]
    ok4c = all(d["passed"] for d in c4)
    for d in c4:
        out("KA4c X_s=%g N=%d released at 1.1x: run to t=%.4f (%s); drift of K+E_bh+U_rep %.2e (rel %.2e);"
            " drift with E_hhN %.3e; ratio %.2e -> %s" % (d["Xs"], d["N"], d["t_end"], d["stop"], d["drift_Urep"],
                                                        d["drift_rel_Urep"], d["drift_Newton"], d["ratio"],
                                                        "PASS" if d["passed"] else "FAIL"))
    KA["KA4"] = dict(passed=bool(ok4a and ok4b and ok4c), a=ka4a, b=b4, c=c4)

    # KA5
    m5 = mp.mpf(0)
    for X in [1, 5.41, 59.5, 1000]:
        xt = xt_of(X)
        for i in range(1, 201):
            x = xt * i / 200
            w = Xprof(x) / x ** 2
            gN = 1 / x ** 2
            res = Asup(w) - gN - w
            m5 = max(m5, abs(res) / gN)
    KA["KA5"] = dict(max_rel=F(m5), passed=bool(m5 < 1e-12))
    out("KA5 equilibrium: max |A - g_N - g_h|/g_N on 800 shells %.2e -> %s" % (F(m5), "PASS" if m5 < 1e-12 else "FAIL"))

    # KA6
    ka6 = []
    for rr in rows:
        X = rr["Xs"]
        xt = xt_of(X)
        L = rr["_L"]
        T = mp.quad(lambda x: (1 + Xprof(x)) / x * dXprof(x), inner_points(xt)) / 2
        Wn = L["E_bh"] + L["E_hhN"]
        v1 = abs(2 * T + Wn) / abs(Wn)
        v2 = abs(L["E_F"] - (T + Wn)) / abs(Wn)
        ka6.append(dict(Xs=X, virial_rel=F(v1), EF_vs_T_plus_W_rel=F(v2), passed=bool(v1 < 1e-10 and v2 < 1e-10)))
    ok6 = all(d["passed"] for d in ka6)
    KA["KA6"] = dict(passed=ok6, rows=ka6)
    out("KA6 virial 2T+W (circular orbits): max rel %.2e; ledger E_F vs T+W: max rel %.2e -> %s"
        % (max(d["virial_rel"] for d in ka6), max(d["EF_vs_T_plus_W_rel"] for d in ka6), "PASS" if ok6 else "FAIL"))
    all_ka = all(KA[k]["passed"] for k in KA) and c1 < 1e-20
    R["known_answers"] = KA
    R["all_known_answers_pass"] = all_ka

    out("")
    out("TABLE (eps0 = G M_b^2/r_M = M_b v_f^2; X_s in M_b; x_t in r_M)")
    out("%8s %10s %11s %11s %11s %11s %11s %11s %11s %11s %9s" % (
        "X_s", "x_t", "E_bh", "E_hhN", "E_W", "E_H", "E_F", "D_fix", "D_vir", "f_vac", "label"))
    for rr in rows:
        out("%8g %10.5g %11.5g %11.5g %11.5g %11.5g %11.5g %11.5g %11.5g %11.4g %9s" % (
            rr["Xs"], rr["x_t"], rr["E_bh"], rr["E_hhN"], nz(rr["E_W"]), nz(rr["E_H"]), nz(rr["E_F"]),
            nz(rr["D_fix"]), nz(rr["D_vir"]), nz(rr["f_vac"]), rr["label"]))
    out("%8s %11s %11s" % ("X_s", "mu_H", "e_circ"))
    for rr in rows:
        out("%8g %11.6g %11.6g" % (rr["Xs"], nz(rr["mu_H"]), rr["e_circ"]))
    for rr in rows:
        rr.pop("_L")
    R["table"] = rows
    slopes = {str(X): F(D_vir(X) / X) for X in [100, 1000]}
    R["slope_Dvir_per_Xs"] = slopes
    out("slope D_vir/X_s: X_s=100 -> %s, X_s=1000 -> %s (v_f^2 per unit held charge)" % (
        fmt(slopes["100"], 6), fmt(slopes["1000"], 6)))

    # roots
    roots0, xs0, v0 = find_roots(D_vir, 1e-8, 100.0, 41)
    pos_tail = [F(D_vir(x)) for x in [100.0]]
    R["D_vir_scan"] = [[float(a), b] for a, b in zip(xs0, v0)]
    R["X_0_roots_on_(0,100]"] = roots0
    X0 = roots0[0] if len(roots0) == 1 else None
    out("D_vir roots on (0,100]: %s" % (", ".join("%.10g" % r for r in roots0) if roots0 else "none"))
    def mdiff(X):
        return mu_fd(X) - e_circ(X)
    from scipy.interpolate import CubicSpline
    gx = np.logspace(-8, 6, 57)
    gE = np.array([F(E_H(x)) for x in gx], dtype=float)
    fin = np.isfinite(gE)
    gx, gE = gx[fin], gE[fin]
    spl = CubicSpline(np.log(gx), gE)
    scan_m = lambda X: (spl(math.log(X), 1) / X - F(e_circ(X))) if gx[0] <= X <= gx[-1] else float("nan")
    rootsm, _, vm = find_roots(mdiff, 1e-8, 1e6, 57, scanfun=scan_m)
    R["_spline"] = (gx, gE)
    R["X_marg_roots"] = rootsm
    out("X_marg (mu_H = dE_H/dX_s equals e_circ at x_t), roots on [1e-6, 1e4]: %s" % (
        ", ".join("%.10g" % r for r in rootsm) if rootsm else "none"))
    if X0 is not None:
        L0 = ledger(X0)
        R["X_0"] = X0
        R["at_X_0"] = dict(D_fix=F(L0["D_fix"]), mu_H=F(mu_closed(X0)), x_t=F(L0["xt"]))

    # BR-b
    brb = {}
    for b in [0.3, 1.0]:
        def Dvb(X, b=b):
            L = ledger(X)
            Ebp = E_bh_quad(X, b)
            EH = L["E_H"] - L["E_bh"] + Ebp
            Wn = Ebp + L["E_hhN"]
            EF = abs(Wn) + Wn if MUT == "M3" else Wn / 2
            return EH - EF
        def Dvb_proper(X, b=b):  # info: dust virialised in the Plummer + self field
            X = mp.mpf(X)
            L = ledger(X)
            xt = xt_of(X)
            bb = mp.mpf(b)
            Ebp = E_bh_quad(X, b)
            T = mp.quad(lambda x: (x * x / (x * x + bb * bb) ** mp.mpf(1.5) + Xprof(x) / x) * dXprof(x),
                        inner_points(xt)) / 2
            EH = L["E_H"] - L["E_bh"] + Ebp
            return EH - (T + Ebp + L["E_hhN"])
        rb, _, _ = find_roots(Dvb, 1e-8, 100.0, 41)
        d595 = F(Dvb(59.5))
        d595p = F(Dvb_proper(59.5))
        rbp, _, _ = find_roots(Dvb_proper, 1e-8, 100.0, 41)
        brb[str(b)] = dict(roots=rb, D_vir_59p5=d595, proper_virial_roots=rbp, proper_virial_D_vir_59p5=d595p)
        out("BR-b Plummer b=%.1f r_M: D_vir roots %s; D_vir(59.5) = %.6g | info, dust virialised in the Plummer field:"
            " roots %s, D_vir(59.5) = %.6g" % (b, ", ".join("%.8g" % r for r in rb) or "none", d595,
                                                ", ".join("%.8g" % r for r in rbp) or "none", d595p))
    R["BR_b"] = brb

    # vacuum
    loc = {str(w): F((-mp.mpf(w) - mp.log(1 - mp.mpf(w))) / (16 * mp.pi)) for w in ["0.1", "0.5", "0.9"]}
    if MUT == "M1":
        loc = {str(w): F((mp.mpf(w) - mp.log(1 + mp.mpf(w))) / (16 * mp.pi)) for w in ["0.1", "0.5", "0.9"]}
    R["local_W_over_rhoDEc2"] = loc
    out("local W/(rho_DE c^2) = [-w - ln(1-w)]/(16 pi): w=0.1 %.6g, w=0.5 %.6g, w=0.9 %.6g" % (
        loc["0.1"], loc["0.5"], loc["0.9"]))
    out("f_vac = D_vir/E_vac, E_vac = (16 pi/3) x_t^3 eps0 (kappa = 1/2; scales as kappa^2): " + ", ".join(
        "X_s=%g: %.4g" % (rr["Xs"], nz(rr["f_vac"])) for rr in rows))

    # D-ta
    R["D_ta"] = d_ta_block(R.pop("_spline"))

    # labels and word
    word, why = lane_word(R, X0, roots0, brb, all_ka)
    R["lane_word_stageA"] = word
    R["lane_word_reason"] = why
    out("")
    out("per-X_s labels (D_vir): " + ", ".join("%g %s" % (rr["Xs"], rr["label"]) for rr in rows))
    out("LANE WORD (stage A): " + word)
    out("  reason: " + why)
    out("stage B comparison: pending (lead)")
    out("runtime %.1f s" % (time.time() - T0))
    out(TAG)
    write_outputs(R)


def nz(v):
    return float("nan") if v is None else v


# D-ta (section 2)
G_SI = 6.6743e-11
MSUN = 1.98892e30
YEAR = 3.15576e7
FOOT = {"a0=9.3603e-11": 9.3603e-11, "a0=1.1312e-10": 1.1312e-10}
LOGM = [9.4, 10.45, 10.7, 10.9]
EPOCH = {"13.8 Gyr": 13.8e9 * YEAR, "2.6 Gyr": 2.6e9 * YEAR}
FSHARE = 1 + 1 / 5.41


def E_ta_eps0(Xs, logM, a0, t):
    Mb = 10 ** logM * MSUN
    rM = math.sqrt(G_SI * Mb / a0)
    Mc = Xs * Mb
    Mt = FSHARE * Xs * Mb
    Rta = (8 / math.pi ** 2 * G_SI * Mt * (t / 2) ** 2) ** (1 / 3)
    E = -0.6 * G_SI * Mc * Mt / Rta
    eps0 = G_SI * Mb ** 2 / rM
    return E / eps0


def d_ta_block(sp):
    from scipy.interpolate import CubicSpline
    gx, gE = sp
    spl = CubicSpline(np.log(gx), gE)
    res = []
    EH595 = E_H(59.5)
    for fk, a0 in FOOT.items():
        for ek, t in EPOCH.items():
            for lm in LOGM:
                fs = lambda X: (float(spl(math.log(X))) - E_ta_eps0(float(X), lm, a0, t)) if gx[0] <= X <= gx[-1] else float("nan")
                rs, _, _ = find_roots(fs, 1e-8, 1e6, 57)
                rts = []
                for r0 in rs:  # polish on the exact quadrature E_H (secant from the spline root)
                    fe = lambda X: F(E_H(X)) - E_ta_eps0(float(X), lm, a0, t)
                    x1, x2 = r0 * (1 - 1e-4), r0 * (1 + 1e-4)
                    f1, f2 = fe(x1), fe(x2)
                    xr = x1 - f1 * (x2 - x1) / (f2 - f1)
                    rts.append(xr)
                d595 = F(EH595 - E_ta_eps0(59.5, lm, a0, t))
                res.append(dict(footing=fk, epoch=ek, logM=lm, X_ta=rts, D_ta_59p5=d595,
                                E_ta_59p5=E_ta_eps0(59.5, lm, a0, t)))
                out("D-ta %s %-8s logM=%5.2f: X_ta = %s; D_ta(59.5) = %.5g eps0 (E_ta = %.5g)" % (
                    fk, ek, lm, ", ".join("%.6g" % r for r in rts) or "none", d595, res[-1]["E_ta_59p5"]))
    return res


def lane_word(R, X0, roots0, brb, all_ka):
    rows = R["table"]
    d595 = [rr["D_vir"] for rr in rows if rr["Xs"] == 59.5][0]
    if not all_ka:
        return "NO VERDICT", "a known answer fails"
    # mutation arms (only in the baseline run, read from their outputs)
    if not MUT:
        mut = {}
        for arm in ["M1", "M2", "M3", "M4"]:
            p = os.path.join(HERE, "pay3_ledger_MUTATE_%s.json" % arm)
            if not os.path.exists(p):
                mut[arm] = "missing"
                continue
            J = json.load(open(p))
            caught = not J.get("all_known_answers_pass", True)
            lab_b = [rr["label"] for rr in rows]
            lab_m = [rr["label"] for rr in J["table"]]
            rm = J.get("X_0_roots_on_(0,100]", [])
            root_changed = (len(rm) != len(roots0)) or any(abs(a - b) > 1e-6 * abs(b) for a, b in zip(rm, roots0))
            mm = J.get("X_marg_roots", [])
            mb = R.get("X_marg_roots", [])
            marg_changed = (len(mm) != len(mb)) or any(abs(a - b) > 1e-6 * abs(b) for a, b in zip(mm, mb))
            changed = (lab_b != lab_m) or root_changed or marg_changed
            mut[arm] = dict(caught=caught, label_changed=lab_b != lab_m, X0_changed=root_changed,
                            X_marg_changed=marg_changed, bites=bool(caught and changed),
                            arm_word=J.get("lane_word_stageA"),
                            failed_KAs=[k for k, v in J["known_answers"].items() if not v["passed"]])
        R["mutation_arms"] = mut
        for arm, v in mut.items():
            out("mutation %s: %s" % (arm, v if isinstance(v, str) else
                                     "caught=%s (fails %s), labels changed=%s, X_0 changed=%s, X_marg changed=%s,"
                                     " arm word '%s' -> %s" % (v["caught"], ",".join(v["failed_KAs"]) or "none",
                                                               v["label_changed"], v["X0_changed"],
                                                               v["X_marg_changed"], v["arm_word"],
                                                               "BITES" if v["bites"] else "DOES NOT BITE")))
        bad = [a for a, v in mut.items() if isinstance(v, str) or not v["bites"]]
        if bad:
            return "NO VERDICT", "mutation arm(s) %s missing or not biting" % ",".join(bad)
    if X0 is not None:
        Ds = R["D_vir_scan"]
        below = all(v < 0 for x, v in Ds if v is not None and x < X0 * (1 - 1e-9))
        above = all(v > 0 for x, v in Ds if v is not None and x > X0 * (1 + 1e-9))
        if below and above and X0 < 5.41:
            fr = []
            for b, v in brb.items():
                if len(v["roots"]) != 1 or v["roots"][0] > 5.41 or v["D_vir_59p5"] <= 0:
                    fr.append(b)
            w = "ENDOTHERMIC BEYOND X_0" + (" FRAGILE (BR-b)" if fr else "")
            return w, ("one root X_0 = %.8g on (0,100], D_vir < 0 below and > 0 above, X_0 < 5.41; D_vir(59.5) = %.6g"
                       % (X0, d595) + ("; Plummer b=%s moves it" % ",".join(fr) if fr else
                                       "; both Plummer brackets keep X_0 < 5.41 and D_vir(59.5) > 0"))
    if d595 <= 0:
        return "EXOTHERMIC", "D_vir(59.5) = %.6g <= 0" % d595
    pat = "".join("+" if (v is not None and v > 0) else "-" for x, v in R["D_vir_scan"])
    return "MIXED", "roots %s; sign pattern on the log grid 1e-8..100: %s" % (roots0, pat)


def write_outputs(R):
    def clean(o):
        if isinstance(o, dict):
            return {k: clean(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [clean(v) for v in o]
        if isinstance(o, (mp.mpf,)):
            return float(o)
        if isinstance(o, (np.floating,)):
            return float(o)
        if isinstance(o, float) and not math.isfinite(o):
            return str(o)
        return o
    R = clean(R)
    with open(os.path.join(HERE, STEM + ".json"), "w") as f:
        json.dump(R, f, indent=1)
    with open(os.path.join(HERE, STEM + ".out"), "w") as f:
        f.write("\n".join(LINES) + "\n")


if __name__ == "__main__":
    main()
