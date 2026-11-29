#!/usr/bin/env python3
"""PAY1 stage A ledger (FROZEN_CRITERIA.md sha256 4138713125..., sections 2, 3, 4, 5, 6).

Units: lengths r_M = sqrt(G M_b / a0), masses M_b, accelerations a0, energies eps0 = G M_b^2 / r_M (G = M_b = r_M = a0 = 1).
Held charge X_s M_b in rule 5's capped profile: M_h(<x) = X(x) = (sqrt(1 + 4 x^2) - 1) / 2 for x <= x_t, x_t^2 = X_s (1 + X_s);
w = g_h / a0 = X / x^2 inside, X_s / x^2 outside. Point-mass baryons (bracket BR-b: Plummer b = 0.3, 1.0).

Energies (section 2): E_bh = -Int_0^xt X'/x dx; E_hhN = -(1/2) Int_0^inf w^2 x^2 dx; E_W = Int_0^inf [-w - ln(1 - w)] x^2 dx;
U_rep = E_W + E_hhN; E_H = E_bh + E_hhN + E_W; mu_H = dE_H/dX_s; E_F = (E_bh + E_hhN)/2; D_fix = E_W; D_vir = E_H - E_F.

  python3 -I pay1_ledger.py                       -> pay1_ledger.json / .out
  PAY1_MUTATE=M1|M2|M3|M4 python3 -I pay1_ledger.py -> pay1_ledger_MUTATE_<arm>.json / .out (compared with pay1_ledger.json)
kappa = 1/2 FITTED; not theory closed. Adopts nothing."""
import os, sys, json, math, time, warnings
warnings.filterwarnings("ignore")
import numpy as np
from scipy.integrate import quad as squad
import mpmath as mpm
from mpmath import mp, mpf
import sympy as sp

mp.dps = 40
HERE = os.path.dirname(os.path.abspath(__file__))
ARM = os.environ.get("PAY1_MUTATE", "").strip() or None
if ARM not in (None, "M1", "M2", "M3", "M4"):
    raise SystemExit(f"unknown PAY1_MUTATE {ARM}")
STEM = "pay1_ledger" if ARM is None else f"pay1_ledger_MUTATE_{ARM}"
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
T0 = time.time()

XS_LIST = [0.5, 1, 2, 3, 5.41, 20.96, 59.5, 100, 1000]
ARMS_ALL = ("M1", "M2", "M3", "M4")

# ------------------------------------------------------------------ model, per arm
def xt_of(Xs, arm, M=mp):
    Xs = M.mpf(Xs) if M is mp else float(Xs)
    if arm == "M4": return Xs                               # M4: x_t^2 = X_s^2
    return (mpm.sqrt(Xs * (1 + Xs)) if M is mp else math.sqrt(Xs * (1 + Xs)))

def support_energy_integrand(w, l1mw, arm, M=mp):
    """the support's energy density per x^2 dx: Phi_W(w) with Phi_W' = A(w) - w; l1mw = ln(1 - w) computed stably."""
    if arm == "M2": return 0 * w                           # M2: U_rep -> E_hhN (no support energy)
    if arm == "M1":                                        # M1: A = w / (1 + w)  ->  Phi_W = w - ln(1 + w)
        return w - (mpm.log1p(w) if M is mp else math.log1p(w))
    return -w - l1mw                                       # law: A = w / (1 - w) ->  Phi_W = -w - ln(1 - w)

# --- mpmath (precise) pieces
def mp_s(x): return mpm.sqrt(1 + 4 * x * x)
def mp_X(x): return 2 * x * x / (mp_s(x) + 1)             # = (sqrt(1+4x^2) - 1)/2 without cancellation
def mp_Xp(x): return 2 * x / mp_s(x)                       # X'(x)

def mp_pieces(Xs, arm=None):
    Xs = mpf(Xs); xt = xt_of(Xs, arm)
    brk = [mpf(0)] + [mpf(v) for v in (0.5, 2, 10, 50, 200) if v < xt] + [xt]
    Ebh = -mpm.quad(lambda x: mp_Xp(x) / x, brk)
    EhN = -(mpm.quad(lambda x: mp_X(x) ** 2 / x ** 2, brk) + mpm.quad(lambda x: Xs ** 2 / x ** 2, [xt, mpm.inf])) / 2
    def fin(x):
        s = mp_s(x); w = 2 / (s + 1); l = mpm.log(4 * x * x) - 2 * mpm.log(s + 1)   # 1 - w = 4x^2/(s+1)^2
        return support_energy_integrand(w, l, arm) * x * x
    if Xs / xt ** 2 >= 1:                                   # w >= 1 just outside x_t: support undefined (only M4, X_s <= 1)
        EW = mpf("nan")
    else:
        def fout(x):
            w = Xs / x ** 2; return support_energy_integrand(w, mpm.log1p(-w), arm) * x * x
        EW = mpm.quad(fin, brk) + mpm.quad(fout, [xt, 2 * xt, 10 * xt, mpm.inf])
    return dict(Xs=Xs, xt=xt, Ebh=Ebh, EhN=EhN, EW=EW)

def E_F_of(Ebh, EhN, arm):
    W = Ebh + EhN
    return W + (abs(W) if arm == "M3" else abs(W) / 2)       # T_ref = |W|/2 (virial); M3: T_ref = |W|

def mp_EH(Xs, arm=None):
    p = mp_pieces(Xs, arm); return p["Ebh"] + p["EhN"] + p["EW"]

def mu_closed(Xs, arm=None):
    Xs = mpf(Xs); xt = xt_of(Xs, arm); a = mpm.sqrt(Xs)
    d = (Xs ** 2 if arm != "M4" else Xs ** 2 - Xs) / (xt + a)   # x_t - a written without cancellation (x_t^2 - a^2 exactly)
    if d <= 0: return mpf("nan")
    return -1 / xt + Xs * (mpm.log((xt + a) / d) / (2 * a) - 1 / xt)

def mu_fd(Xs, arm=None, rel=mpf("1e-6")):
    Xs = mpf(Xs); h = Xs * rel
    return (mp_EH(Xs + h, arm) - mp_EH(Xs - h, arm)) / (2 * h)

def e_circ(Xs, arm=None):
    Xs = mpf(Xs); return -(1 + Xs) / (2 * xt_of(Xs, arm))

def word(D):
    if D != D: return "UNDEFINED"
    return "RELEASES" if D < -0.01 else ("ABSORBS" if D > 0.01 else "NEUTRAL")

# --- float64 pieces (scans only; roots refined with mpmath)
def f_pieces(Xs, arm=None, b=None):
    xt = xt_of(Xs, arm, M=math)
    s = lambda x: math.sqrt(1 + 4 * x * x)
    X = lambda x: 2 * x * x / (s(x) + 1); Xp = lambda x: 2 * x / s(x)
    q = lambda f, a, c: squad(f, a, c, limit=400, epsabs=0, epsrel=1e-12)[0]
    pts = [0.0] + [v for v in (0.5, 2, 10, 50, 200) if v < xt] + [xt]
    seg = lambda f: sum(q(f, pts[i], pts[i + 1]) for i in range(len(pts) - 1))
    Ebh = -math.asinh(2 * xt) if b is None else -seg(lambda x: Xp(x) / math.sqrt(x * x + b * b))
    EhN = -(seg(lambda x: X(x) ** 2 / x ** 2) + Xs ** 2 / xt) / 2
    def fin(x):
        if x == 0: return 0.0
        sx = s(x); w = 2 / (sx + 1); l = math.log(4 * x * x) - 2 * math.log(sx + 1)
        return support_energy_integrand(w, l, arm, M=math) * x * x
    if Xs / xt ** 2 >= 1:
        EW = float("nan")
    else:
        def fu(u):                                          # x = xt/u, x^2 dx = xt^3 du / u^4
            if u == 0: return 0.0
            w = Xs * u * u / xt ** 2
            return support_energy_integrand(w, math.log1p(-w), arm, M=math) * xt ** 3 / u ** 4
        EW = seg(fin) + q(fu, 0.0, 1.0)
    out = dict(xt=xt, Ebh=Ebh, EhN=EhN, EW=EW)
    if b is not None:
        out["T"] = 0.5 * (seg(lambda x: x * x / (x * x + b * b) ** 1.5 * Xp(x)) + seg(lambda x: X(x) * Xp(x) / x))
    return out

def f_Dvir(Xs, arm=None):
    p = f_pieces(Xs, arm); EH = p["Ebh"] + p["EhN"] + p["EW"]
    W = p["Ebh"] + p["EhN"]; EF = W + (abs(W) if arm == "M3" else abs(W) / 2)
    return EH - EF
def f_EH(Xs, arm=None):
    p = f_pieces(Xs, arm); return p["Ebh"] + p["EhN"] + p["EW"]
def f_mu_minus_ec(Xs, arm=None):
    h = Xs * 1e-4; mu = (f_EH(Xs + h, arm) - f_EH(Xs - h, arm)) / (2 * h)
    return mu + (1 + Xs) / (2 * xt_of(Xs, arm, M=math))
def f_DvirP(Xs, b):
    p = f_pieces(Xs, None, b=b); return p["EW"] - p["T"]   # E_H(P) - [T + W(P)]

# --- Plummer, precise
def mp_plummer(Xs, b):
    Xs = mpf(Xs); b = mpf(b); xt = xt_of(Xs, None)
    brk = [mpf(0)] + [mpf(v) for v in (0.5, 2, 10, 50, 200) if v < xt] + [xt]
    Ebh = -mpm.quad(lambda x: mp_Xp(x) / mpm.sqrt(x * x + b * b), brk)
    T = (mpm.quad(lambda x: x * x / (x * x + b * b) ** mpf(1.5) * mp_Xp(x), brk) + mpm.quad(lambda x: mp_X(x) * mp_Xp(x) / x, brk)) / 2
    return Ebh, T

# --- root finding: fine log scan in float64, sign changes refined by mpmath bisection/secant on the precise function
GRID = np.unique(np.concatenate([np.logspace(-6, 0, 500), np.logspace(0, math.log10(100), 1000)]))
def scan_roots(ffun, mpfun, grid=GRID):
    vals = []
    for x in grid:
        try: vals.append(float(ffun(float(x))))
        except Exception: vals.append(float("nan"))
    vals = np.array(vals); roots = []; pattern = []
    for i in range(len(grid) - 1):
        a, c = vals[i], vals[i + 1]
        if not (np.isfinite(a) and np.isfinite(c)): continue
        if a == 0: roots.append(float(grid[i])); continue
        if a * c < 0:
            r = mpm.findroot(lambda X: mpfun(X), (mpf(grid[i]), mpf(grid[i + 1])), solver="anderson", tol=mpf(10) ** -28)
            roots.append(r)
    fin = vals[np.isfinite(vals)]
    signs = "".join("+" if v > 0 else "-" for v in fin)
    pat = signs[0] if len(signs) else ""
    for ch in signs[1:]:
        if ch != pat[-1]: pat += ch
    return roots, pat, int(np.isfinite(vals).sum())

def nstr(v, n=12):
    try:
        if v != v: return "nan"
    except Exception: pass
    return mpm.nstr(v, n)
def fl(v):
    try: return float(v)
    except Exception: return None

# ------------------------------------------------------------------ one arm: everything that labels or roots depend on
def run_arm(arm, full):
    R = dict(arm=arm or "main")
    pre = f"[{arm}] " if arm else ""
    P(f"{pre}=== arm {arm or 'MAIN (no mutation)'} ===")
    # ---------- known answers first
    KA = {}
    # KA1 closed forms vs quadrature
    worst = mpf(0); rows = []
    for Xs in XS_LIST:
        p = mp_pieces(Xs, arm); xt = p["xt"]
        cb = -mpm.asinh(2 * xt); cn = -(xt - mpm.asinh(2 * xt) / 2)
        rb = abs(cb - p["Ebh"]) / abs(cb); rn = abs(cn - p["EhN"]) / abs(cn); worst = max(worst, rb, rn)
        rows.append(dict(Xs=Xs, Ebh_quad=nstr(p["Ebh"], 20), Ebh_closed=nstr(cb, 20), rel_Ebh=fl(rb), EhN_quad=nstr(p["EhN"], 20), EhN_closed=nstr(cn, 20), rel_EhN=fl(rn)))
    KA["KA1"] = dict(pass_=bool(worst <= mpf("1e-12")), residual=fl(worst), rows=rows)
    P(f"{pre}KA1 closed forms E_bh = -asinh(2 x_t), E_hhN = -[x_t - asinh(2 x_t)/2] vs quadrature, max rel residual {nstr(worst, 3)} (tol 1e-12) -> {'PASS' if KA['KA1']['pass_'] else 'FAIL'}")
    # KA2 small-charge limit
    rows = []
    for Xs in ("1e-2", "1e-4", "1e-6", "1e-8"):
        p = mp_pieces(mpf(Xs), arm); ratio = p["EW"] / abs(p["EhN"]); urep = (p["EW"] + p["EhN"]) / mpf(Xs) ** 2
        rows.append(dict(Xs=Xs, ratio=fl(ratio), Urep_over_Xs2=fl(urep)))
    r8, r6 = rows[-1], rows[-2]
    ok_ratio = r8["ratio"] is not None and abs(r8["ratio"] - 1) <= 1e-2
    ok_fin = r8["Urep_over_Xs2"] is not None and r6["Urep_over_Xs2"] not in (None, 0) and abs(r8["Urep_over_Xs2"] / r6["Urep_over_Xs2"]) <= 2
    KA["KA2"] = dict(pass_=bool(ok_ratio and ok_fin), residual=(abs(r8["ratio"] - 1) if r8["ratio"] is not None else None), rows=rows,
                     test="|E_W/|E_hhN| - 1| <= 1e-2 at X_s = 1e-8, and U_rep/X_s^2 at 1e-8 within a factor 2 of its value at 1e-6")
    P(f"{pre}KA2 small-charge limit: " + "; ".join(f"X_s {r['Xs']}: E_W/|E_hhN| {r['ratio']:.6g}, U_rep/X_s^2 {r['Urep_over_Xs2']:.6g}" if r['ratio'] is not None else f"X_s {r['Xs']}: undefined" for r in rows)
      + f" -> {'PASS' if KA['KA2']['pass_'] else 'FAIL'} (residual |ratio - 1| at 1e-8 = {KA['KA2']['residual']})")
    if full and not KA["KA2"]["pass_"]:
        big = []
        for Xs in (1e2, 1e3, 1e4):
            p = mp_pieces(Xs, arm); big.append((Xs, fl(p["EW"] / abs(p["EhN"])), fl((p["EW"] + p["EhN"]) / mpf(Xs) ** 2)))
        KA["KA2"]["large_Xs_information"] = big
        P(f"{pre}KA2 information only (not a substitute test): at large X_s the ratio reads " + "; ".join(f"X_s {a:g}: {r:.6g} (U_rep/X_s^2 {u:.3g})" for a, r, u in big)
          + ". At small X_s the held charge sits inside x_t ~ sqrt(X_s) where w = 2/(sqrt(1+4x^2)+1) ~ 1 (strong field, g_h ~ a0), so the support energy is not"
          " the weak-field w^2/2 there: E_W/|E_hhN| grows like ln(1/X_s) and U_rep ~ X_s^(3/2) ln(1/X_s). The criteria's KA2 premise (weak field as X_s -> 0) does not hold for this profile.")
    # KA3 mu_H closed form vs centred FD
    worst = mpf(0); rows = []
    for Xs in XS_LIST:
        try:
            mc = mu_closed(Xs, arm); mf = mu_fd(Xs, arm); r = abs(mc - mf) / max(mpf(1), abs(mf))
        except Exception:
            mc = mf = r = mpf("nan")
        if r != r: worst = mpf("inf")
        else: worst = max(worst, r)
        rows.append(dict(Xs=Xs, mu_closed=nstr(mc, 20), mu_fd=nstr(mf, 20), resid=fl(r)))
    KA["KA3"] = dict(pass_=bool(worst <= mpf("1e-8")), residual=fl(worst), rows=rows, test="|closed - FD| / max(1, |FD|) <= 1e-8, FD step h = 1e-6 X_s, mp.dps 40")
    P(f"{pre}KA3 mu_H closed form vs centred FD of E_H, max residual {nstr(worst, 3)} (tol 1e-8) -> {'PASS' if KA['KA3']['pass_'] else 'FAIL'}")
    # KA5 equilibrium on every shell of the capped profile (direct X(x)/x^2, not simplified)
    worst = mpf(0)
    for Xs in XS_LIST:
        xt = xt_of(Xs, arm)
        for k in range(1, 401):
            x = xt * mpf(k) / 400
            w = ((mpm.sqrt(1 + 4 * x * x) - 1) / 2) / x ** 2
            A = w / (1 + w) if arm == "M1" else w / (1 - w)
            F = -1 / x ** 2 - w + A
            worst = max(worst, abs(F) * x ** 2)
    KA["KA5"] = dict(pass_=bool(worst <= mpf("1e-12")), residual=fl(worst), test="max over 400 shells per X_s in the list of |A - g_N - g_h| / g_N")
    P(f"{pre}KA5 equilibrium, max |A - g_N - g_h| / g_N over 400 shells x {len(XS_LIST)} charges {nstr(worst, 3)} (tol 1e-12) -> {'PASS' if KA['KA5']['pass_'] else 'FAIL'}")
    # KA6 virial: circular-orbit T of the same profile as ordinary matter; 2T + W = 0 and the reference's T equals it
    worst = mpf(0)
    for Xs in XS_LIST:
        p = mp_pieces(Xs, arm); xt = p["xt"]
        brk = [mpf(0)] + [mpf(v) for v in (0.5, 2, 10, 50, 200) if v < xt] + [xt]
        Tc = mpm.quad(lambda x: x * (1 + mp_X(x)) / x ** 2 * mp_Xp(x), brk) / 2
        if xt_of(Xs, arm) != xt_of(Xs, None):
            # M4: held mass inside x_t is X(x_t) != X_s; the outer w uses X_s; the Newtonian W is the one the ledger uses
            pass
        W = p["Ebh"] + p["EhN"]; Tref = E_F_of(p["Ebh"], p["EhN"], arm) - W
        worst = max(worst, abs(2 * Tc + W) / abs(W), abs(Tref - Tc) / abs(W))
    KA["KA6"] = dict(pass_=bool(worst <= mpf("1e-10")), residual=fl(worst), test="max(|2T_circ + W|, |T_ref - T_circ|) / |W|, T_circ = (1/2) Int x g_N,total dM")
    P(f"{pre}KA6 virial, max residual {nstr(worst, 3)} (tol 1e-10) -> {'PASS' if KA['KA6']['pass_'] else 'FAIL'}")
    R["KA"] = KA
    ka_fail = [k for k, v in KA.items() if not v["pass_"]]
    if ka_fail:
        P(f"{pre}KNOWN ANSWER FAILURE: {', '.join(ka_fail)} -> this run is NO VERDICT; the numbers below are printed for the record only.")

    # ---------- the table
    tab = []
    P(f"{pre}table (units eps0 = G M_b^2 / r_M; mu_H in v_f^2):")
    P(f"{pre}{'X_s':>8} {'x_t':>12} {'E_bh':>13} {'E_hhN':>13} {'E_W':>13} {'U_rep':>13} {'E_H':>13} {'mu_H':>12} {'E_F':>13} {'D_fix':>13} {'D_vir':>13} {'word':>9} {'f_vac':>11}")
    for Xs in XS_LIST:
        p = mp_pieces(Xs, arm); EH = p["Ebh"] + p["EhN"] + p["EW"]; EF = E_F_of(p["Ebh"], p["EhN"], arm)
        Dv = EH - EF; Ev = 16 * mpm.pi / 3 * p["xt"] ** 3
        try: mu = mu_closed(Xs, arm) if arm is None else mu_fd(Xs, arm)
        except Exception: mu = mpf("nan")
        row = dict(Xs=Xs, xt=fl(p["xt"]), E_bh=fl(p["Ebh"]), E_bh_closed=fl(-mpm.asinh(2 * p["xt"])), E_hhN=fl(p["EhN"]), E_hhN_closed=fl(-(p["xt"] - mpm.asinh(2 * p["xt"]) / 2)),
                   E_W=fl(p["EW"]), U_rep=fl(p["EW"] + p["EhN"]), E_H=fl(EH), mu_H=fl(mu), mu_H_source=("closed form (KA3)" if arm is None else "FD of the arm's E_H"),
                   E_F=fl(EF), D_fix=fl(p["EW"]), D_vir=fl(Dv), word=word(Dv), E_vac=fl(Ev), f_vac=fl(Dv / Ev), D_vir_str=nstr(Dv, 20))
        tab.append(row)
        P(f"{pre}{Xs:>8g} {nstr(p['xt'],10):>12} {nstr(p['Ebh'],10):>13} {nstr(p['EhN'],10):>13} {nstr(p['EW'],10):>13} {nstr(p['EW']+p['EhN'],10):>13} {nstr(EH,10):>13} {nstr(mu,9):>12} {nstr(EF,10):>13} {nstr(p['EW'],10):>13} {nstr(Dv,10):>13} {word(Dv):>9} {nstr(Dv/Ev,6):>11}")
    R["table"] = tab
    if full:
        P(f"{pre}closed forms beside quadrature (E_bh, E_hhN): " + "; ".join(f"X_s {r['Xs']:g}: {r['E_bh']:.15g} / {r['E_bh_closed']:.15g}, {r['E_hhN']:.15g} / {r['E_hhN_closed']:.15g}" for r in tab))
        # E_W by an independent route: E_H(X_s) = Int_0^X_s mu_H(closed) dX  ->  E_W = that - E_bh - E_hhN
        P(f"{pre}E_W two ways (direct quadrature; Int_0^X_s mu_H dX - E_bh - E_hhN, the second uses KA3's closed form and E_H(0) = 0):")
        ew2 = []
        for Xs in XS_LIST:
            if arm is not None: break
            p = mp_pieces(Xs, arm); I = mpm.quad(lambda X: mu_closed(X), [0, min(mpf(Xs), 1)] + ([mpf(Xs)] if Xs > 1 else []))
            alt = I - p["Ebh"] - p["EhN"]; ew2.append(dict(Xs=Xs, direct=nstr(p["EW"], 20), via_mu=nstr(alt, 20), rel=fl(abs(alt - p["EW"]) / abs(p["EW"]))))
            P(f"{pre}   X_s {Xs:>7g}: {nstr(p['EW'], 16)}  {nstr(alt, 16)}  rel diff {nstr(abs(alt - p['EW']) / abs(p['EW']), 3)}")
        R["E_W_two_ways"] = ew2
        sl = {}
        for Xs in (100, 1000):
            Dv = next(r["D_vir"] for r in tab if r["Xs"] == Xs); sl[str(Xs)] = Dv / Xs
        R["slope_Dvir_over_Xs"] = sl
        P(f"{pre}slope D_vir / X_s (v_f^2 per unit held mass): X_s 100: {sl['100']:.10g}; X_s 1000: {sl['1000']:.10g}")

    # ---------- roots
    def mpD(X): p = mp_pieces(X, arm); return (p["Ebh"] + p["EhN"] + p["EW"]) - E_F_of(p["Ebh"], p["EhN"], arm)
    r0, pat0, nfin = scan_roots(lambda x: f_Dvir(x, arm), mpD)
    R["X0_roots"] = [fl(r) for r in r0]; R["Dvir_sign_pattern"] = pat0; R["scan_points_defined"] = nfin
    P(f"{pre}roots of D_vir on (0, 100] (log scan of {len(GRID)} points from 1e-6, {nfin} defined; refined at mp.dps 40): "
      + (", ".join(nstr(r, 15) for r in r0) if r0 else "none") + f"; sign pattern in X_s order: {pat0}")
    if arm is None:
        mpM = lambda X: mu_closed(X) - e_circ(X)
    else:
        mpM = lambda X: mu_fd(X, arm) - e_circ(X, arm)
    rm, patm, _ = scan_roots(lambda x: f_mu_minus_ec(x, arm), mpM)
    R["Xmarg_roots"] = [fl(r) for r in rm]; R["mu_minus_ecirc_sign_pattern"] = patm
    P(f"{pre}roots of mu_H = e_circ (e_circ = -(1 + X_s)/(2 x_t)) on (0, 100]: " + (", ".join(nstr(r, 15) for r in rm) if rm else "none") + f"; sign pattern of mu_H - e_circ: {patm}")
    if arm is None and rm:
        chk = [fl(abs(mu_fd(r) - e_circ(r))) for r in rm]
        P(f"{pre}   check: |FD mu_H - e_circ| at those roots: {chk}")
    R["word_rule"] = lane_pattern(r0, pat0, tab)
    P(f"{pre}D_vir pattern by the section 3 rule (point mass, before KA / mutation / stage B conditions): {R['word_rule']}")
    R["seconds"] = round(time.time() - T0, 1)
    return R

def lane_pattern(roots, pat, tab):
    D595 = next(r["D_vir"] for r in tab if r["Xs"] == 59.5)
    if len(roots) == 1 and pat == "-+" and float(roots[0]) < 5.41:
        return "ENDOTHERMIC BEYOND X_0"
    if D595 is not None and D595 == D595 and D595 <= 0:
        return "EXOTHERMIC"
    return f"MIXED (sign pattern {pat}, roots {[round(float(r), 6) for r in roots]})"

def summary_of(R):
    return dict(words=[r["word"] for r in R["table"]], X0=R["X0_roots"], Xmarg=R["Xmarg_roots"], KA={k: v["pass_"] for k, v in R["KA"].items()}, pattern=R["word_rule"])

def compare(S_main, S_arm):
    why = []
    if S_main["words"] != S_arm["words"]: why.append(f"labels {S_main['words']} -> {S_arm['words']}")
    for key in ("X0", "Xmarg"):
        a, c = S_main[key], S_arm[key]
        if len(a) != len(c) or any(abs(x - y) > 1e-6 * max(1, abs(x)) for x, y in zip(a, c)):
            why.append(f"{key} roots {a} -> {c}")
    for k in S_main["KA"]:
        if S_main["KA"][k] != S_arm["KA"].get(k): why.append(f"{k} {'PASS' if S_main['KA'][k] else 'FAIL'} -> {'PASS' if S_arm['KA'][k] else 'FAIL'}")
    if S_main["pattern"] != S_arm["pattern"]: why.append(f"D_vir rule {S_main['pattern']} -> {S_arm['pattern']}")
    return ("BITES" if why else "DOES NOT BITE"), why

# ------------------------------------------------------------------ main
P(f"PAY1 stage A ledger{' MUTATE ' + ARM if ARM else ''}. kappa = 1/2 FITTED; not theory closed. Adopts nothing. mp.dps = {mp.dps}")
RES = dict(lane="PAY1", stage="A", script="pay1_ledger.py", criteria_sha256="4138713125b429c4235cfd7925eb2ae1579a2e3ed302906c2d7b46f26a1bd0d8",
           mutate=ARM, note="kappa = 1/2 FITTED; not theory closed. Adopts nothing.")

if ARM is None:
    # ---------- C1 and C2 (symbolic)
    gN, gf, gh, a0, w = sp.symbols("g_N g_f g_h a0 w", positive=True)
    A = gh / (1 - gh / a0)
    g = A                                                    # balance: A = g_N + g_f + g_h  ->  total g = A
    src = g - gh                                             # = g_N + g_f at balance
    law_src = sp.simplify(g ** 2 / (g + a0))                 # the law's source for total g: g_N = g^2/(g + a0)
    c1 = sp.simplify(src - law_src)
    P(f"C1: at balance the total field is g = A = g_h/(1 - g_h/a0); the source it implies, g - g_h, minus the law's source g^2/(g + a0): {c1} "
      + ("-> C1 HOLDS (identically: held balance is the law with everything not held as source; with no free charge, rule 4)" if c1 == 0 else "-> C1 FAILS"))
    Phi = -w ** 2 / 2 - w - sp.log(1 - w)
    c2 = sp.simplify(sp.diff(Phi, w) - (-w + w / (1 - w)))
    P("C2 derivation: let U = Int_0^inf Phi(w) x^2 dx with w = M_h(<x)/x^2. Moving a thin held shell of mass dm outward by dr removes dm from the enclosed mass"
      " on (r, r + dr): delta w = -dm/r^2 there, so dU = -Phi'(w) dm dr: the force per unit mass on the shell is +Phi'(w). The section 1 net self force on held charge"
      " is -g_h + A = -w + w/(1 - w) (per a0). Hence Phi' = -w + w/(1 - w), Phi(0) = 0  ->  Phi = -w^2/2 - w - ln(1 - w) = [Newtonian -w^2/2] + [support -w - ln(1 - w)],"
      f" i.e. U = E_hhN + E_W = U_rep; with the baryons' potential the conserved energy is kinetic + E_bh + U_rep. sympy check d Phi/dw - (-w + w/(1-w)) = {c2} -> {'C2 HOLDS' if c2 == 0 else 'C2 FAILS'}."
      " (Thin-shell average: across a finite shell w runs from w_- to w_+, so the exact force per unit mass is [Phi(w_+) - Phi(w_-)]/(w_+ - w_-), used in KA4.)")
    ser = sp.series(-w - sp.log(1 - w), w, 0, 5).removeO()
    P(f"   positivity: -w - ln(1 - w) = {ser} + ... > 0 for 0 < w < 1 (all series coefficients positive)")
    RES["C1"] = dict(holds=bool(c1 == 0)); RES["C2"] = dict(holds=bool(c2 == 0), Phi=str(Phi))

    R = run_arm(None, full=True); RES["main"] = R
    # ---------- BR-b Plummer bracket
    P("BR-b: Plummer baryons, potential -1/sqrt(x^2 + b^2), held profile kept as the point-mass law's; E_H(P) = E_bh(P) + E_hhN + E_W;"
      " virial reference E_F(P) = T + E_bh(P) + E_hhN with T = (1/2) Int x g_total dM, g_total = x/(x^2+b^2)^(3/2) + X/x^2; D_vir(P) = E_H(P) - E_F(P) = E_W - T")
    BR = {}
    for b in (0.3, 1.0):
        rows = []
        for Xs in XS_LIST:
            p = mp_pieces(Xs); Eb, T = mp_plummer(Xs, b); EH = Eb + p["EhN"] + p["EW"]; EF = T + Eb + p["EhN"]; Dv = EH - EF
            rows.append(dict(Xs=Xs, E_bh_P=fl(Eb), T=fl(T), E_H=fl(EH), E_F=fl(EF), D_vir=fl(Dv), word=word(Dv)))
        def mpDP(X, b=b):
            p = mp_pieces(X); Eb, T = mp_plummer(X, b); return p["EW"] - T
        rr, pat, _ = scan_roots(lambda x, b=b: f_DvirP(x, b), mpDP)
        BR[str(b)] = dict(rows=rows, roots=[fl(r) for r in rr], sign_pattern=pat)
        P(f"BR-b b = {b}: " + "; ".join(f"X_s {r['Xs']:g}: D_vir {r['D_vir']:.10g} {r['word']}" for r in rows))
        P(f"BR-b b = {b}: roots of D_vir on (0, 100]: " + (", ".join(nstr(r, 12) for r in rr) if rr else "none") + f"; sign pattern {pat}")
    RES["BR_b"] = BR
    # ---------- D-ta history bound
    G, MSUN, GYR = 6.6743e-11, 1.98892e30, 3.15576e16
    FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
    fshare = 1 + 1 / 5.41
    P("D-ta: E_ta = -(3/5) G M_c M / R_ta, M_c = X_s M_b, M = (1 + 1/5.41) X_s M_b, R_ta = [(8/pi^2) G M t_ta^2]^(1/3), t_ta = t/2; D_ta = E_H - E_ta (eps0)")
    EH_grid_x = np.unique(np.concatenate([np.logspace(-6, 0, 400), np.logspace(0, math.log10(200), 900)]))
    EH_grid = np.array([f_EH(float(x)) for x in EH_grid_x])
    DTA = []
    for ft, a0v in FOOT.items():
        for lM in (9.4, 10.45, 10.7, 10.9):
            for tg in (13.8, 2.6):
                Mb = 10 ** lM * MSUN; rM = math.sqrt(G * Mb / a0v); tta = tg * GYR / 2
                def Rta_over_rM(Xs): return (8 / math.pi ** 2 * G * fshare * Xs * Mb * tta ** 2) ** (1 / 3) / rM
                def Eta(Xs): return -0.6 * Xs * fshare * Xs / Rta_over_rM(Xs)
                def mpEta(Xs):
                    Xs = mpf(Xs); R_ = (8 / mpm.pi ** 2 * mpf(G) * fshare * Xs * mpf(Mb) * mpf(tta) ** 2) ** (mpf(1) / 3) / mpm.sqrt(mpf(G) * mpf(Mb) / mpf(a0v))
                    return -mpf(3) / 5 * Xs * fshare * Xs / R_
                vals = EH_grid - np.array([Eta(float(x)) for x in EH_grid_x]); roots = []
                for i in range(len(vals) - 1):
                    if vals[i] * vals[i + 1] < 0:
                        roots.append(fl(mpm.findroot(lambda X: mp_EH(X) - mpEta(X), (mpf(EH_grid_x[i]), mpf(EH_grid_x[i + 1])), solver="anderson", tol=mpf(10) ** -25)))
                at = {}
                for Xs in (5.41, 20.96, 59.5):
                    at[str(Xs)] = fl(mp_EH(Xs) - mpEta(Xs))
                row = dict(footing=ft, logMb=lM, t_Gyr=tg, r_M_kpc=rM / 3.0856775814913673e19, Rta_over_rM_at_59p5=Rta_over_rM(59.5), D_ta=at, X_ta_roots=roots)
                DTA.append(row)
                P(f"D-ta [{ft}] log M_b {lM} t {tg} Gyr: r_M {row['r_M_kpc']:.3f} kpc, R_ta/r_M at 59.5 {row['Rta_over_rM_at_59p5']:.3f}; D_ta at 5.41 / 20.96 / 59.5: "
                  f"{at['5.41']:.6g} / {at['20.96']:.6g} / {at['59.5']:.6g}; X_ta on (0, 200]: " + (", ".join(f"{r:.8g}" for r in roots) if roots else "none"))
    RES["D_ta"] = DTA
    # ---------- local vacuum ratio
    loc = {str(wv): fl((-mpf(wv) - mpm.log(1 - mpf(wv))) / (16 * mpm.pi)) for wv in ("0.1", "0.5", "0.9")}
    RES["local_W_over_rhoDEc2"] = loc
    P("local W / (rho_DE c^2) = [-w - ln(1 - w)] / (16 pi): " + "; ".join(f"w {k}: {v:.10g}" for k, v in loc.items()))
    tab = R["table"]
    P("f_vac = D_vir / E_vac, E_vac = (16 pi/3) x_t^3 eps0 (kappa = 1/2): X_s 59.5: {:.10g}; X_s 20.96: {:.10g}".format(
        next(r["f_vac"] for r in tab if r["Xs"] == 59.5), next(r["f_vac"] for r in tab if r["Xs"] == 20.96)))
    # ---------- mutation arms in-process (so the lane word can apply the 'arm does not bite' clause)
    S_main = summary_of(R); RES["summary"] = S_main; MUT = {}
    for arm in ARMS_ALL:
        Ra = run_arm(arm, full=False); Sa = summary_of(Ra); v, why = compare(S_main, Sa)
        MUT[arm] = dict(verdict=v, why=why, summary=Sa)
        P(f"[{arm}] -> {v}: " + ("; ".join(why) if why else "no label, root or known answer changes"))
    RES["mutation_in_process"] = MUT
    # ---------- lane word (section 3)
    reasons = []
    for k, v in R["KA"].items():
        if not v["pass_"]: reasons.append(f"{k} FAIL (residual {v['residual']})")
    dpath = os.path.join(HERE, "pay1_dynamics.json")
    if os.path.exists(dpath):
        d = json.load(open(dpath)); ka4 = d.get("KA4_pass")
        r12 = d.get("part1_KA4_as_stated", {}).get("runs", {}).get("1.2", {})
        P(f"KA4 (read from pay1_dynamics.json): {'PASS' if ka4 else 'FAIL'}; amplitude 1.2 run: stop {r12.get('stop')}, outer periods {r12.get('n_periods')},"
          f" drift {d.get('drift_main')}, twin drift {d.get('drift_twin')}")
        if not ka4: reasons.append("KA4 FAIL")
    else:
        reasons.append("KA4 not run (pay1_dynamics.json missing)")
    for arm, m in MUT.items():
        if m["verdict"] != "BITES": reasons.append(f"mutation {arm} does not bite")
    pattern = R["word_rule"]
    if pattern.startswith("ENDOTHERMIC"):
        frag = []; info = []
        for b, d in BR.items():
            rts = d["roots"]; D595 = next(r["D_vir"] for r in d["rows"] if r["Xs"] == 59.5)
            if any(r > 5.41 for r in rts) or D595 <= 0: frag.append(f"b = {b}: roots {rts}, D_vir(59.5) {D595:.6g}")
            info.append(f"b = {b}: roots {[round(r, 6) for r in rts]} (sign pattern {d['sign_pattern']}), D_vir(59.5) {D595:.6g}")
        if frag: pattern += " FRAGILE (BR-b): " + "; ".join(frag)
        P("BR-b clause (literal: FRAGILE only if a bracket moves X_0 above 5.41 or makes D_vir(59.5) <= 0): " + ("FRAGILE" if frag else "not triggered")
          + "; the brackets do change the root structure below 5.41: " + "; ".join(info))
        RES["BR_b_clause"] = dict(fragile=bool(frag), info=info)
    lane = "NO VERDICT" if reasons else pattern
    RES["lane_word"] = lane; RES["lane_word_reasons"] = reasons; RES["Dvir_pattern_with_BRb"] = pattern
    P(f"lane word (stage A, section 3): {lane}" + (f"; reasons: {'; '.join(reasons)}" if reasons else ""))
    P(f"the D_vir pattern alone (with the BR-b clause), which the rule would give if no NO VERDICT condition applied: {pattern}")
    P("stage B comparison: pending (lead)")
else:
    mpath = os.path.join(HERE, "pay1_ledger.json")
    if not os.path.exists(mpath): raise SystemExit("run the main ledger first (pay1_ledger.json missing)")
    S_main = json.load(open(mpath))["summary"]
    Ra = run_arm(ARM, full=True); Sa = summary_of(Ra); v, why = compare(S_main, Sa)
    RES["arm_result"] = Ra; RES["summary"] = Sa; RES["verdict"] = v; RES["why"] = why
    P(f"MUTATE {ARM} vs stored pay1_ledger.json: {v}: " + ("; ".join(why) if why else "no label, root or known answer changes"))

P(f"wall time {time.time() - T0:.1f} s")
P("kappa = 1/2 FITTED; not theory closed. Adopts nothing.")
def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, (mpm.mpf,)): return float(o)
    if isinstance(o, float) and (o != o): return None
    return o
json.dump(clean(RES), open(os.path.join(HERE, STEM + ".json"), "w"), indent=1)
open(os.path.join(HERE, STEM + ".out"), "w").write("\n".join(OUT) + "\n")
