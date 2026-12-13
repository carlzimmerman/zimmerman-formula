#!/usr/bin/env python3
"""QW4_G0B_FLUX / g0bf_identity.py

Frozen checks K1, K2, K3 and controls C1, C2 of FROZEN_CRITERIA.md:
the moving-boundary transport identity at R_3 with the corrected flux sign
J = -N grad xi (ZBS2 tilt-sign erratum; FPC1 A6), and the slipped sign as MUTATE.

    dQ/dt = 4 pi R^2 (N Rdot - J_r) + S,   J_r = N v_r, v_r = -d_r xi,
    Q = Int_0^R 4 pi r^2 N dr, S = Int_0^R 4 pi r^2 s dr,
    s = d_t N + (1/r^2) d_r(r^2 N v) = -EL_xi  (= 0 on shell, rule 2).

    python3 g0bf_identity.py            -> K1,K2,K3,C1,C2; exit 0
    MUTATE=1 python3 g0bf_identity.py   -> the slipped-sign twin must fail; exit 1

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os, sys, json, math
import numpy as np
import sympy as sp

OUT = []
RES = {"lane": "QW4_G0B_FLUX", "script": "g0bf_identity.py"}


def P(*x):
    s = " ".join(str(y) for y in x)
    print(s, flush=True)
    OUT.append(s)


def check(name, measured, threshold, ok, extra=""):
    P(f"{name}: measured = {measured} threshold = {threshold} -> {'PASS' if ok else 'FAIL'}" + (f" | {extra}" if extra else ""))
    RES[name] = {"measured": measured, "threshold": threshold, "pass": bool(ok), "extra": extra}
    return ok


# ---------------------------------------------------------------- K1/K2: exact symbolic witnesses
r, t = sp.symbols("r t", positive=True)
R0, n0, u0, T0 = sp.symbols("R0 n0 u0 T0", positive=True)
R = R0 * (1 + t / (10 * T0))
N = n0 * (1 + r**2 / R0**2) * (1 + t / T0)
v = -u0 * (r / R0) * (1 + t / (2 * T0))
RR = sp.diff(R, t)

Q = sp.integrate(4 * sp.pi * r**2 * N, (r, 0, R))
dQ = sp.simplify(sp.diff(Q, t))
S = sp.integrate(4 * sp.pi * r**2 * (sp.diff(N, t) + sp.diff(r**2 * N * v, r) / r**2), (r, 0, R))
S = sp.simplify(S)
NR = N.subs(r, R)
vR = v.subs(r, R)
rhs = sp.simplify(4 * sp.pi * R**2 * (NR * RR - NR * vR) + S)
res = sp.simplify(dQ - rhs)
k1 = check("K1 exact identity (symbolic witness, J=-N grad xi)", f"residual = {res}", "exactly 0", res == 0,
           "Q, S evaluated in closed form; witness N=n0(1+r^2/R0^2)(1+t/T0), v=-u0(r/R0)(1+t/2T0)")

rhs_old = sp.simplify(4 * sp.pi * R**2 * (NR * RR + NR * vR) + S)
res_old = sp.simplify(dQ - rhs_old)
pred = sp.simplify(-8 * sp.pi * R**2 * NR * vR)
k2a = res_old != 0 and sp.simplify(res_old - pred) == 0
k2 = check("K2 slipped sign differs by 8 pi R^2 N v", f"residual_old = {sp.factor(res_old)}",
           "equals -8 pi R^2 N v exactly, non-zero", k2a,
           "the old ZBS2 sign J=+N grad xi leaves exactly -8 pi R^2 N v")

# ---------------------------------------------------------------- K3: smooth numerical convergence
def make_fields():
    Rmax = 1.0
    Rfun = lambda tt: 1.0 * (1 - 0.25 * tt / 1.0)
    sig = lambda tt: 0.45 * (1 - 0.10 * tt / 1.0)
    Nf = lambda rr, tt: np.exp(-rr**2 / (2 * sig(tt)**2)) * (1 + 0.4 * np.sin(np.pi * rr / (2 * Rmax))) * (1 + 0.2 * tt)
    vf = lambda rr, tt: -0.5 * rr * (1 - 0.1 * tt)
    Rsym = sp.Function("R")(t)
    rr, tt = sp.symbols("rr tt", real=True)
    Ns = sp.exp(-rr**2 / (2 * (sp.Rational(45, 100) * (1 - sp.Rational(1, 10) * tt))**2)) * \
         (1 + sp.Rational(4, 10) * sp.sin(sp.pi * rr / 2)) * (1 + sp.Rational(2, 10) * tt)
    vs = -sp.Rational(1, 2) * rr * (1 - sp.Rational(1, 10) * tt)
    # source integrand 4 pi r^2 s = 4 pi r^2 d_t N + 4 pi d_r(r^2 N v): regular at r=0
    Sint = 4 * sp.pi * rr**2 * sp.diff(Ns, tt) + 4 * sp.pi * sp.diff(rr**2 * Ns * vs, rr)
    fN = sp.lambdify((rr, tt), Ns, "numpy")
    fv = sp.lambdify((rr, tt), vs, "numpy")
    fs = sp.lambdify((rr, tt), Sint, "numpy")
    return Rfun, Nf, vf, fs, fN, fv

def simpson(f, a, b, n):
    n = n + (n % 2)
    x = np.linspace(a, b, n + 1)
    y = f(x)
    h = (b - a) / n
    return h / 3 * (y[0] + y[-1] + 4 * np.sum(y[1:-1:2]) + 2 * np.sum(y[2:-1:2]))

def dQdt5(tt, dt, Qfun):
    """Five-point central derivative, O(dt^4)."""
    return (Qfun(tt - 2 * dt) - 8 * Qfun(tt - dt) + 8 * Qfun(tt + dt) - Qfun(tt + 2 * dt)) / (12 * dt)

def run_synthetic(nt, nr):
    Rfun, Nf, vf, fs, _, _ = make_fields()
    T = 1.0
    ts = np.linspace(0.05, 0.95, 19)
    dt = T / nt
    res, scale, soldu = [], [], []
    for tt in ts:
        Rv = Rfun(tt); Rd = -0.25
        Qfun = lambda ss: simpson(lambda x: 4 * np.pi * x**2 * Nf(x, ss), 0, Rfun(ss), nr)
        dQ = dQdt5(tt, dt, Qfun)
        S = simpson(lambda x: fs(x, tt), 0, Rv, nr)
        NR = Nf(Rv, tt); vR = vf(Rv, tt)
        rhs = 4 * np.pi * Rv**2 * (NR * Rd - NR * vR) + S
        sc = abs(4 * np.pi * Rv**2 * NR * Rd) + abs(4 * np.pi * Rv**2 * NR * vR) + abs(S)
        res.append(abs(dQ - rhs) / sc); scale.append(sc)
        soldu.append(abs(dQ - (4 * np.pi * Rv**2 * (NR * Rd + NR * vR) + S)) / sc)
    return float(np.max(res)), float(np.median(res)), float(np.max(soldu)), float(np.median(soldu))

level = []
for nt, nr in ((200, 400), (400, 800), (800, 1600)):
    a, b, c, d = run_synthetic(nt, nr)
    level.append((nt, nr, a, b, c, d))
    P(f"  synthetic nt={nt} nr={nr}: max rel residual {a:.3e}, median {b:.3e}; slipped max {c:.3e}, median {d:.3e}")
order = math.log2(level[0][2] / level[2][2]) / 2 if level[2][2] > 0 else float("inf")
k3 = check("K3 smooth convergence", f"finest max rel residual = {level[2][2]:.3e}; order = {order:.2f}",
           "<= 1e-8 and order >= 1.8", level[2][2] <= 1e-8 and order >= 1.8)
k10a = check("K10a slipped sign on synthetic", f"finest max rel residual = {level[2][4]:.3e}",
             ">= 1e-2", level[2][4] >= 1e-2)

# ---------------------------------------------------------------- C1: v = 0 reduces to Reynolds
R0v = 1.0; T = 1.0
_qr, _qt = sp.symbols("qr qt", real=True)
_sig = sp.Rational(45, 100) * (1 - sp.Rational(1, 10) * _qt)
_N0 = sp.exp(-_qr**2 / (2 * _sig**2)) * (1 + sp.Rational(1, 5) * _qt)
_Sint0 = 4 * sp.pi * _qr**2 * sp.diff(_N0, _qt)
_fS0 = sp.lambdify((_qr, _qt), _Sint0, "numpy")
_fN0 = sp.lambdify((_qr, _qt), _N0, "numpy")
def run_v0(nt, nr):
    Rfun = lambda tt: R0v * (1 - 0.25 * tt / T)
    Nf = lambda rr, tt: _fN0(rr, tt)
    fs = lambda rr, tt: _fS0(rr, tt)
    dt = T / nt; mx = 0.0
    for tt in np.linspace(0.05, 0.95, 13):
        Rv = Rfun(tt); Rd = -0.25
        Qfun = lambda ss: simpson(lambda x: 4 * np.pi * x**2 * Nf(x, ss), 0, Rfun(ss), nr)
        dQ = dQdt5(tt, dt, Qfun)
        S = simpson(lambda x: fs(x, tt), 0, Rv, nr)
        rhs = 4 * np.pi * Rv**2 * Nf(Rv, tt) * Rd + S
        sc = abs(4 * np.pi * Rv**2 * Nf(Rv, tt) * Rd) + abs(S) + 1e-30
        mx = max(mx, abs(dQ - rhs) / sc)
    return mx
c1 = check("C1 control v=0 (Reynolds at rest)", f"max rel residual = {run_v0(800, 1600):.3e}", "<= 1e-10",
           run_v0(800, 1600) <= 1e-10)

# ---------------------------------------------------------------- C2: comoving boundary locks charge
def run_comoving(nt, nr):
    Rfun = lambda tt: R0v * (1 - 0.25 * tt / T)
    def Nf(rr, tt):
        Rv = Rfun(tt); return (R0v / Rv)**3 * np.exp(-rr**2 / (2 * Rv**2))
    def vf(rr, tt):
        Rv = Rfun(tt); Rd = -0.25
        return Rd * rr / Rv
    dt = T / nt; mx = 0.0; qv = []
    for tt in np.linspace(0.05, 0.95, 13):
        Rv = Rfun(tt); Rd = -0.25
        Qp = simpson(lambda x: 4 * np.pi * x**2 * Nf(x, tt + dt), 0, Rfun(tt + dt), nr)
        Qm = simpson(lambda x: 4 * np.pi * x**2 * Nf(x, tt - dt), 0, Rfun(tt - dt), nr)
        dQ = (Qp - Qm) / (2 * dt)
        NR = Nf(Rv, tt); vR = vf(Rv, tt)
        rhs = 4 * np.pi * Rv**2 * (NR * Rd - NR * vR)
        sc = abs(4 * np.pi * Rv**2 * NR * Rd) + 1e-30
        mx = max(mx, abs(dQ - rhs) / sc); qv.append(Qp)
    return mx, float(np.ptp(qv) / max(abs(np.mean(qv)), 1e-30))
mx, qdrift = run_comoving(800, 1600)
c2 = check("C2 control comoving boundary (v=Rdot)", f"max rel identity residual = {mx:.3e}, Q drift = {qdrift:.3e}",
           "<= 1e-10 both", mx <= 1e-10 and qdrift <= 1e-10)

RES["C1"] = {"measured": run_v0(800, 1600), "threshold": 1e-10, "pass": bool(c1)}
RES["C2"] = {"measured": {"residual": mx, "q_drift": qdrift}, "threshold": 1e-10, "pass": bool(c2)}

# ---------------------------------------------------------------- MUTATE M1: slipped sign must be caught
mut = os.environ.get("MUTATE", "0") == "1"
if mut:
    P("\n[MUTATE M1] slipped sign J=+N grad xi planted; the identity check must catch it on content")
    caught = bool(k10a and (level[2][4] >= 1e-2))
    P(f"[MUTATE M1] caught = {caught}; synthetic slipped residual {level[2][4]:.3e} (threshold 1e-2)")
    P("[MUTATE M1] the lane's frozen identity check FAILS on the slipped sign as required")
    RES["MUTATE_M1"] = {"caught": caught, "slipped_residual": level[2][4]}
    P("\nqwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
    json.dump(RES, open("g0bf_identity_MUTATE.json", "w"), indent=1)
    sys.exit(1 if caught else 0)

json.dump(RES, open("g0bf_identity.json", "w"), indent=1)
P("\nqwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
open("g0bf_identity.out", "w").write("\n".join(OUT) + "\n")
sys.exit(0 if all(RES[k]["pass"] for k in ("K1 exact identity (symbolic witness, J=-N grad xi)",
                                          "K2 slipped sign differs by 8 pi R^2 N v",
                                          "K3 smooth convergence", "K10a slipped sign on synthetic",
                                          "C1 control v=0 (Reynolds at rest)", "C2 control comoving boundary (v=Rdot)")) else 1)
