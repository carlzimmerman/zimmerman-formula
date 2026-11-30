#!/usr/bin/env python3
"""HZN2 numbers for Q1 (homogeneous background with baryons), Q2 (z ~ 1100 perturbations: dynamical e-folds and the
quasi-static well on a tight-coupling fluid), Q3 (growth numbers). Criteria: CRITERIA.md (frozen, 8639145fbf).
Derivations: hzn2_sym.py (its closed-form dispersion roots are re-derived here from the same matrix, not copied).
Units: H0 = 1 and 8 pi G = 1 in the background (rho_crit0 = 3); the perturbation solver uses Mpc and 8 pi G = 1 as
CMB2's Model (d1_khronon.py, imported read-only; the B2 fit parameters are read from F1A's parts as d1 reads them).
One process, numpy/scipy/sympy. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing."""
import os, sys, json, math, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
CMB2 = os.path.join(REPO, "closure_2026_11_07", "CMB2_prerecombination_dof")
sys.path.insert(0, CMB2)
import d1_khronon as D1                                    # Model class, fl(), constants (main() not run)
F1A = os.path.join(REPO, "closure_2026_11_07", "F1A_primary_cmb_audit", "parts")
OUT = {"note": "kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing"}; LOG = []; FAIL = []
def P(*s):
    t_ = " ".join(str(x) for x in s); print(t_, flush=True); LOG.append(t_)
def check(name, ok, detail=""):
    P(f"  [{'PASS' if ok else 'FAIL'}] {name}  {detail}")
    if not ok: FAIL.append(name)

C = 2.99792458e8; MPC = 3.0857e22; G = 6.674e-11
FOOT_A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
OL_REC, H0KMS = 0.685, 67.4
WALL = float(os.environ.get("HZN2_WALL", "60"))   # A6: the NOT EVALUABLE data were re-run with 900 s
HL = H0KMS * 1e3 / MPC * math.sqrt(OL_REC)

# ------------------------------------------------------------------ KA1, KA2 (HZN1's numbers)
RHO_DE = OL_REC * 3 * (H0KMS * 1e3 / MPC) ** 2 / (8 * math.pi * G); RHO_C = RHO_DE / OL_REC
a_ceg = 1.05 * C * HL / 6
k_can = a_ceg / (C * math.sqrt(G * RHO_DE)); k_alt = a_ceg / (C * math.sqrt(G * RHO_C))
check("KA1 HZN1 kappa for 1.05 c H_Lambda/6: 0.5065 / 0.4192", abs(k_can - 0.5065) < 1e-3 and abs(k_alt - 0.4192) < 1e-3, f"{k_can:.4f} / {k_alt:.4f}")
check("KA2 HM18 a0~ 0.96e-10 within 10 %", abs(a_ceg / 0.96e-10 - 1) < 0.10, f"{a_ceg:.4e} m/s^2")
OUT["KA1"] = [k_can, k_alt]; OUT["KA2"] = a_ceg

# ------------------------------------------------------------------ dispersion roots (from the same Hermitian matrix as hzn2_sym S3)
xs_ = sp.Symbol("x", real=True)
c2 = sp.Symbol("c2")
det_poly = (17 * xs_ ** 2 + 96 * xs_ + 108) - c2 * (4 * xs_ ** 2 + 174 * xs_ + 264) + c2 ** 2 * (2 * xs_ ** 2 + 48 * xs_ + 171)   # det/k^6 (hzn2_sym.out)
roots_f = sp.lambdify(xs_, sp.solve(det_poly, c2), "numpy")
def gamma_over_k(x):
    r = np.array(roots_f(complex(x)), dtype=complex)
    return float(np.max(np.abs(np.sqrt(r).imag)))
def chi_hat(x): return (x * x + 24 * x + 27) / 3.0            # chi_b / (H U)^2
# cross-check against hzn2_sym.json's stored S17 scalar det
SYM = json.load(open(os.path.join(HERE, "hzn2_sym.json")))
dstr = SYM["perturbations"]["S17_scalar"]["det"]
dexpr = sp.sympify(dstr, locals={"omega": sp.Symbol("omega", positive=True), "k": sp.Symbol("k", positive=True), "x": xs_, "H": sp.Symbol("H", positive=True), "U": sp.Symbol("U", positive=True)})
om_, k_ = sp.Symbol("omega", positive=True), sp.Symbol("k", positive=True)
chk = sp.simplify(sp.expand(dexpr.subs(om_, sp.sqrt(c2) * k_) / (sp.Symbol("H", positive=True) ** 2 * sp.Symbol("U", positive=True) ** 2 * k_ ** 6 / 8)) - det_poly)
check("dispersion polynomial identical to hzn2_sym's determinant", chk == 0)
check("Gamma/k at x = 0 is 0.1067 (hzn2_sym)", abs(gamma_over_k(0.0) - 0.10675) < 1e-4, f"{gamma_over_k(0.0):.5f}")

# ------------------------------------------------------------------ Q1 minisuperspace (sympy -> lambdify)
a_, ad_, f_, fd_, N_ = sp.symbols("a ad f fd N", positive=True)
sA, K, muH, muD, sc, rhL, Ob_, Or_ = sp.symbols("sA K muH muD sc rhoL Ob Or", real=True)
chiN = (sp.Rational(1, 3) * fd_ ** 2 + 8 * (ad_ / a_) * f_ * fd_ + 9 * (ad_ / a_) ** 2 * f_ ** 2) / N_ ** 2
rho_c_of_a = 3 * Ob_ / a_ ** 3 + 3 * Or_ / a_ ** 4         # coupled matter (reading C-all; C-b sets Or_ coupled part to 0 via cR)
cR = sp.Symbol("cR", real=True)                            # 1: radiation coupled, 0: baryons only coupled
Lms = (-3 * a_ * ad_ ** 2 / N_ + N_ * a_ ** 3 * (sA * K * chiN ** sp.Rational(3, 2) + muH * f_ ** 2 + muD * f_ ** 4)
       - N_ * a_ ** 3 * (rhL + 3 * Ob_ / a_ ** 3 * (1 + sc * f_) + 3 * Or_ / a_ ** 4 * (1 + cR * sc * f_)))
constraint = sp.diff(Lms, N_).subs(N_, 1)                  # = 0
add_, fdd_ = sp.symbols("add fdd")
def EL(q, qd):
    p = sp.diff(Lms, qd).subs(N_, 1)
    dp = sum(sp.diff(p, s) * d for s, d in ((a_, ad_), (ad_, add_), (f_, fd_), (fd_, fdd_)))
    return sp.simplify(dp - sp.diff(Lms, q).subs(N_, 1))
E_a, E_f = EL(a_, ad_), EL(f_, fd_)
Msys = sp.Matrix([[sp.diff(E_a, add_), sp.diff(E_a, fdd_)], [sp.diff(E_f, add_), sp.diff(E_f, fdd_)]])
rhs = -sp.Matrix([E_a.subs({add_: 0, fdd_: 0}), E_f.subs({add_: 0, fdd_: 0})])
PARS = (sA, K, muH, muD, sc, rhL, Ob_, Or_, cR)
fM = sp.lambdify((a_, ad_, f_, fd_) + PARS, Msys, "numpy"); fR = sp.lambdify((a_, ad_, f_, fd_) + PARS, rhs, "numpy")
fC = sp.lambdify((a_, ad_, f_, fd_) + PARS, constraint, "numpy")
rho_u_expr = sp.simplify(-sp.diff(N_ * a_ ** 3 * (sA * K * chiN ** sp.Rational(3, 2) + muH * f_ ** 2 + muD * f_ ** 4), N_).subs(N_, 1) / a_ ** 3)
fRu = sp.lambdify((a_, ad_, f_, fd_, sA, K, muH, muD), rho_u_expr, "numpy")
P("rho_u (per 8 pi G = 1, H0 = 1) =", rho_u_expr)

def load_b2(foot):
    pr = json.load(open(os.path.join(F1A, f"fit_B2_{foot}_cold.json")))["pars"]
    h = pr["h"]; Ob = pr["ob"] / h ** 2; Od = pr["oc"] / h ** 2; Or = D1.OMR / h ** 2; Og = D1.OMG / h ** 2
    return dict(h=h, Ob=Ob, Od=Od, Or=Or, Og=Og, On=Or - Og)

def background(foot, phi0, mass, s_c, s_A, norm, cRv=1.0, zmax=1e5, forward=False, dphi0=0.0, tmax=None):
    B = load_b2(foot); h = B["h"]
    H0si = h * 1e5 / MPC; Lh = C * H0si / (6 * FOOT_A0[foot])            # L in c/H0 units, a0~ = c^2/(6L)
    Kv = (8 * math.sqrt(2) if norm == "N1" else 0.5) * Lh                  # A L^3 in these units, per sign
    HLam = math.sqrt(1 - B["Ob"] - B["Od"] - B["Or"]) if False else math.sqrt(OL_REC)   # tuning point H_Lambda (record's Omega_Lambda)
    if mass == "H17": mH, mD = 13.5 * s_A * Kv * HLam ** 3 * phi0, 0.0
    elif mass == "DS17": mH, mD = 0.0, 6.75 * s_A * Kv * HLam ** 3 / phi0
    else: mH, mD = 0.0, 0.0
    Ob, Or = B["Ob"], B["Or"]
    # today: H = 1 by choice of rho_L
    ru0 = float(fRu(1.0, 1.0, phi0, dphi0, s_A, Kv, mH, mD))
    rL = 3.0 - 3 * Ob * (1 + s_c * phi0) - 3 * Or * (1 + cRv * s_c * phi0) - ru0
    pars = (s_A, Kv, mH, mD, s_c, rL, Ob, Or, cRv)
    # the constraint at a = 1 fixes ad given rho_L: check
    c0 = float(fC(1.0, 1.0, phi0, dphi0, *pars))
    def rhs_t(t, y):
        a, ad, f, fd = y
        if (fd * fd) / 3 + 8 * (ad / a) * f * fd + 9 * (ad / a) ** 2 * f * f <= 0: raise FloatingPointError("chi_b crossed 0 between steps")
        M = np.array(fM(a, ad, f, fd, *pars), dtype=float); R = np.array(fR(a, ad, f, fd, *pars), dtype=float).ravel()
        s = np.linalg.solve(M, R); return [ad, s[0], fd, s[1]]
    def ev_chi(t, y):
        a, ad, f, fd = y; H = ad / a; return ((fd * fd) / 3 + 8 * H * f * fd + 9 * H * H * f * f) / max(H * H * f * f, 1e-300) - 1e-6
    ev_chi.terminal = True
    def ev_z(t, y): return y[0] - 1.0 / (1 + zmax)
    ev_z.terminal = True
    def ev_det(t, y):
        a, ad, f, fd = y; return float(np.linalg.det(np.array(fM(a, ad, f, fd, *pars), dtype=float)))
    ev_det.terminal = True
    def ev_H(t, y): return y[1] - 1e-6          # H -> 0 going back: a bounce, the history never reaches early times
    ev_H.terminal = True
    import time as _t
    T0 = _t.time()
    def ev_wall(t, y):
        if _t.time() - T0 > WALL: raise TimeoutError(f"wall-time {WALL:.0f} s")
        return 1.0
    ev_wall.terminal = True
    span = (0.0, tmax) if forward else (0.0, -200.0)
    try:
        sol = solve_ivp(rhs_t, span, [1.0, 1.0, phi0, dphi0], method="Radau", rtol=1e-9, atol=1e-14, events=[ev_chi, ev_z, ev_det, ev_H, ev_wall], dense_output=True, max_step=0.01 if forward else np.inf)
    except TimeoutError as e:
        return dict(status="NOT EVALUABLE", err=str(e) + " (wall-time guard)", constraint0=c0)
    except FloatingPointError as e:
        return dict(status="CHI0", err=str(e), constraint0=c0)
    except Exception as e:      # noqa
        return dict(status="NOT EVALUABLE", err=str(e), constraint0=c0)
    a, ad, f, fd = sol.y; H = ad / a; x = fd / (H * f)
    ru = np.array([float(fRu(a[i], ad[i], f[i], fd[i], s_A, Kv, mH, mD)) for i in range(len(a))])
    share = ru / (3 * H * H)
    zend = 1 / a[-1] - 1
    chi_end = float(chi_hat(x[-1]))
    why = "reached z_max" if len(sol.t_events[1]) else ("chi_b -> 0 (strong coupling)" if len(sol.t_events[0]) else ("singular system (det -> 0)" if len(sol.t_events[2]) else ("H -> 0 (bounce)" if len(sol.t_events[3]) else ("wall-time 60 s (NOT EVALUABLE)" if len(sol.t_events[4]) else (f"integrator stopped at chi_b/(H U)^2 = {chi_end:.2e} (approach to chi_b = 0)" if chi_end < 0.05 else f"integrator: {sol.message}")))))
    return dict(sol=sol, a=a, H=H, f=f, x=x, share=share, zend=zend, why=why, chi_end=chi_end, Lh=Lh, Kv=Kv, pars=pars, h=h, constraint0=c0, B=B)

def at_z(bg, z):
    a = 1 / (1 + z)
    if bg["a"].min() > a: return None
    i = np.argsort(bg["a"]); return {k: float(np.interp(a, bg["a"][i], bg[k][i])) for k in ("H", "f", "x", "share")}

P("=" * 100); P("Q1 homogeneous background with baryons (+ radiation) and Lambda"); P("=" * 100)
PHI0 = [1e-6, 1e-4, 1e-2, 0.1, (1 / 3) * 6 ** (1 / 3), 1.0]
Q1 = {}
FOOTS_RUN = tuple(sys.argv[1:]) or ("canonical", "alt")
SUB_PHI = (1e-2, (1 / 3) * 6 ** (1 / 3))
for foot in FOOTS_RUN:
    Q1[foot] = {}
    for s_A, rd, norms in ((-1, "N", ("N1", "N2")), (+1, "P", ("N1",))):
        for norm in norms:
            for mass in ("H17", "DS17", "none"):
                for s_c in (+1, -1):
                    for phi0 in PHI0:
                        if not (rd == "N" and norm == "N1") and (mass != "H17" or phi0 not in SUB_PHI): continue   # reported readings: a subset
                        bg = background(foot, phi0, mass, s_c, s_A, norm)
                        key = f"{rd}|{norm}|{mass}|sc{s_c:+d}|phi0={phi0:.3g}"
                        if bg.get("status") in ("NOT EVALUABLE", "CHI0"):
                            Q1[foot][key] = dict(status=bg["status"], err=bg["err"], admissible=False)
                            if rd == "N" and norm == "N1": P(f"[{foot}] {key:32s} {bg['status']}: {bg['err']}")
                            continue
                        rows = {z: at_z(bg, z) for z in (0, 1, 10, 1100, 3400)}
                        reach = bg["zend"] >= 3399.0
                        ok_share = reach and all(abs(s_) <= 0.1 for s_, z_ in zip(bg["share"], 1 / bg["a"] - 1) if z_ >= 1100)
                        chi_pos = bool(np.all(chi_hat(bg["x"]) > 0))
                        Q1[foot][key] = dict(zend=float(bg["zend"]), why=bg["why"], admissible=bool(reach and ok_share and chi_pos),
                                             rows={str(z): r for z, r in rows.items()}, max_share_z_ge_1100=float(np.max(np.abs(bg["share"][(1 / bg["a"] - 1) >= 1100]))) if reach else None,
                                             constraint0=float(bg["constraint0"]))
                        if rd == "N" and norm == "N1":
                            r11 = rows[1100]
                            P(f"[{foot}] {key:32s} z_end {bg['zend']:10.1f} ({bg['why']}); admissible {Q1[foot][key]['admissible']}; "
                              f"rho_u/rho_tot z0 {rows[0]['share']:+.3e}" + (f", z1100 {r11['share']:+.3e}, x(1100) {r11['x']:+.3f}, phi(1100) {r11['f']:.3e}" if r11 else ""))
    adm = [k_ for k_, v in Q1[foot].items() if v.get("admissible") and k_.startswith("N|N1")]
    adm_all = [k_ for k_, v in Q1[foot].items() if v.get("admissible")]
    notev = [k_ for k_, v in Q1[foot].items() if k_.startswith("N|N1") and (v.get("status") == "NOT EVALUABLE" or ("why" in v and ("wall-time" in v["why"] or v["why"].startswith("integrator:"))))]
    word = "HOMOGENEOUS SOLUTION EXISTS" if adm else ("NOT EVALUABLE" if notev else "NO HOMOGENEOUS SOLUTION")
    Q1[foot]["not_evaluable_data"] = notev
    from collections import Counter
    Q1[foot]["why_count_N_N1"] = dict(Counter((v.get("why") or v.get("status")).split(" (")[0] for k_, v in Q1[foot].items() if k_.startswith("N|N1") and isinstance(v, dict)))
    P(f"[{foot}] endings (reading N, N1): {Q1[foot]['why_count_N_N1']}; not evaluable: {notev}")
    Q1[foot]["WORD_operative_N_N1"] = word; Q1[foot]["admissible_N_N1"] = adm; Q1[foot]["admissible_any"] = adm_all
    P(f"[{foot}] Q1 word (reading N, norm N1): {word}; admissible data: {len(adm)} of {sum(1 for k_ in Q1[foot] if k_.startswith('N|N1'))}; any reading: {len(adm_all)}")
OUT["Q1"] = Q1

# a0(z): theory's own scale a0~ = c^2/(6L), L a Lagrangian constant -> flat; G2 through CSA1's weights (HZN1's code path)
MZ = np.array([0.502, 0.824, 1.046, 1.274]); MA = np.array([1.99, 2.200, 2.572, 2.71]); ME = np.array([0.086, 0.105, 0.112, 0.136])
MT = np.array([0.0, 0.005, 0.005, 0.0]); MS = np.sqrt((ME / MA) ** 2 + (MT / MA) ** 2); MUSE, MSIG = 0.4262, 0.0806
def wslope(z, y, s):
    w = 1 / s ** 2; S, Sx, Sy, Sxx, Sxy = w.sum(), (w * z).sum(), (w * y).sum(), (w * z * z).sum(), (w * z * y).sum()
    return (S * Sxy - Sx * Sy) / (S * Sxx - Sx * Sx)
sl = float(wslope(MZ, np.zeros_like(MZ), MS)); pull = (MUSE - sl) / MSIG
P(f"a0(z) = c^2/(6L), L constant: ln-slope {sl:.4f}, MUSE pull {pull:+.2f} -> {'PASSES' if abs(pull) <= 2 else 'FAILS'} [FRAGILE: MDZ1's brackets span both words]")
check("KA (HZN1 KA4) flat slope pull 5.29", abs(pull - 5.29) < 0.01, f"{pull:.3f}")
E = lambda z: np.sqrt(0.315 * (1 + z) ** 3 + 0.685)
slH = float(wslope(MZ, np.log(E(MZ)), MS))
P(f"  bracket reported (HZN1): c H(z) slope {slH:.3f} pull {(MUSE - slH) / MSIG:+.2f}; event horizon +2.76 (HZN1)")
OUT["G2"] = dict(slope=sl, pull=pull, word="FAILS [FRAGILE: MDZ1's brackets span both words]", cH_bracket=[slH, (MUSE - slH) / MSIG])

# KA8 (reported): homogeneous growth about de Sitter with DS17's mass term (no matter), reading N and P, norm N1
P("KA8 (reported): homogeneous perturbation about the tuned de Sitter point, no matter")
KA8 = {}
for s_A, rd in ((-1, "N"), (+1, "P")):
    for mass in ("H17", "DS17"):
        B = load_b2("canonical"); h = B["h"]; Lh = C * h * 1e5 / MPC / (6 * FOOT_A0["canonical"]); Kv = 8 * math.sqrt(2) * Lh
        HLam = 1.0; phi0 = 0.1
        mH, mD = (13.5 * s_A * Kv * phi0, 0.0) if mass == "H17" else (0.0, 6.75 * s_A * Kv / phi0)
        ru0 = float(fRu(1.0, HLam, phi0, 0.0, s_A, Kv, mH, mD)); rL = 3 * HLam ** 2 - ru0
        pars = (s_A, Kv, mH, mD, 0.0, rL, 0.0, 0.0, 0.0)
        def rhs_t(t, y, pars=pars):
            a, ad, f, fd = y; M = np.array(fM(a, ad, f, fd, *pars), dtype=float); R = np.array(fR(a, ad, f, fd, *pars), dtype=float).ravel()
            s = np.linalg.solve(M, R); return [ad, s[0], fd, s[1]]
        eps = 1e-9
        sol = solve_ivp(rhs_t, (0, 3.0), [1.0, HLam, phi0, eps * phi0], method="Radau", rtol=1e-11, atol=1e-18, dense_output=True)
        tt = np.linspace(0.5, 3.0, 26); yy = sol.sol(tt); dev = np.abs(yy[3] / yy[2])
        rate = float(np.polyfit(tt, np.log(np.maximum(dev, 1e-300)), 1)[0])
        KA8[f"{rd}_{mass}"] = rate
        P(f"  reading {rd}, mass {mass}: growth rate of phi'/phi about de Sitter {rate:+.3f} H_Lambda (DS17 eq. 34 quotes +10 / L* for its own mass term; not graded)")
OUT["KA8"] = KA8

P("=" * 100); P("Q2 / Q3 at z ~ 1100"); P("=" * 100)
KS = [0.01, 0.03, 0.1, 0.2]; aZ = 1 / 1101.0
zwin = np.linspace(700.0, 3000.0, 160); awin = np.sort(1 / (1 + zwin)); xw = np.log(awin)
class ModelV(D1.Model):
    """CMB2's Model with the vector's direct force: the coupled fluids' Euler equations get + k^2 dphi, with
    dphi = beta(a) * [-a^2 D_c / (2 k^2)] (the Newtonian potential of the coupled matter's comoving density, times beta),
    quasi-static (the authors' static limit). mode 'all': photon-baryon fluid and neutrinos coupled; 'b': baryons only."""
    def __init__(self, h, comps, beta, mode="all"):
        super().__init__(h, comps); self.beta = beta; self.mode = mode
    def run(self, k, a_out, ai=1e-6, rtol=1e-8, atol=1e-12, ic="f1a"):
        H0 = self.H0; c = self.c; beta = self.beta; mode = self.mode
        lay = []; n = 1
        for comp in c:
            if comp["kind"] == "fluid": lay.append(("fluid", n)); n += 2
            elif comp["kind"] == "gb": lay.append(("gb", n)); n += 3
            else: lay.append(("bgonly", None))
        def dens(a, y, Hc):
            rr, rL = self.rho_bg(a); S = 0.0; Dc = 0.0
            for (kd, j), comp, r in zip(lay, c, rr):
                if kd == "fluid":
                    w = comp["w"](a); S += r * (1 + w) * y[j + 1]
                    if mode == "all" and comp.get("coupled", False): Dc += r * (y[j] + 3 * Hc * (1 + w) * y[j + 1] / k ** 2)
                elif kd == "gb":
                    rg = 3 * H0 ** 2 * comp["Omg"] / a ** 4; rb = 3 * H0 ** 2 * comp["Omb"] / a ** 3; S += (4 / 3 * rg + rb) * y[j + 2]
                    Dc += rb * (y[j + 1] + 3 * Hc * y[j + 2] / k ** 2) + (rg * (y[j] + 4 * Hc * y[j + 2] / k ** 2) if mode == "all" else 0.0)
            return rr, rL, S, Dc
        def rhs(xx, y):
            a = math.exp(xx); rr, rL = self.rho_bg(a); Hc = a * math.sqrt((sum(rr) + rL) / 3.0)
            _, _, S, Dc = dens(a, y, Hc)
            ph = y[0]; dph = -Hc * ph + a ** 2 * S / (2 * k ** 2)
            dphi = beta(a) * (-a ** 2 * Dc / (2 * k ** 2))
            d = np.zeros_like(y); d[0] = dph
            for (kd, j), comp in zip(lay, c):
                if kd == "fluid":
                    w, cs2, ca2 = comp["w"](a), comp["cs2"](a), comp["ca2"](a); dl, th = y[j], y[j + 1]
                    dpr = cs2 * dl + 3 * Hc * (1 + w) * (cs2 - ca2) * th / k ** 2; wp = -3 * Hc * (1 + w) * (ca2 - w)
                    d[j] = -(1 + w) * (th - 3 * dph) - 3 * Hc * (dpr - w * dl)
                    d[j + 1] = -Hc * (1 - 3 * w) * th - wp / (1 + w) * th + k ** 2 * dpr / (1 + w) + k ** 2 * ph + (k ** 2 * dphi if (mode == "all" and comp.get("coupled", False)) else 0.0)
                elif kd == "gb":
                    Rb = 0.75 * comp["Omb"] / comp["Omg"] * a; dg, db, th = y[j], y[j + 1], y[j + 2]
                    d[j] = -4 / 3 * (th - 3 * dph); d[j + 1] = -(th - 3 * dph)
                    force = k ** 2 * dphi if mode == "all" else k ** 2 * dphi * Rb / (1 + Rb)
                    d[j + 2] = (-Hc * Rb * th + k ** 2 * dg / 4) / (1 + Rb) + k ** 2 * ph + force
            return d / Hc
        Orad = sum(cc["Om"] for cc in c if cc["kind"] == "fluid" and abs(cc["w"](1.0) - 1 / 3) < 1e-12) + sum(cc["Omg"] for cc in c if cc["kind"] == "gb")
        th0 = 0.5 * k ** 2 * ai / (H0 * math.sqrt(Orad))
        y0 = [1.0]
        for (kd, j), comp in zip(lay, c):
            if kd == "fluid": w = comp["w"](ai); y0 += [-1.5 * (1 + w), th0]
            elif kd == "gb": y0 += [-2.0, -1.5, th0]
        xs = np.log(np.atleast_1d(a_out))
        s = solve_ivp(rhs, (math.log(ai), xs.max()), y0, method="LSODA", rtol=rtol, atol=atol, t_eval=np.sort(xs))
        if not s.success: raise RuntimeError(s.message)
        res = []
        for ii, xx in enumerate(s.t):
            a = math.exp(xx); y = s.y[:, ii]; rr, rL = self.rho_bg(a); Hc = a * math.sqrt((sum(rr) + rL) / 3)
            _, _, _, Dc = dens(a, y, Hc)
            row = dict(a=a, Phi=y[0], dphi=beta(a) * (-a ** 2 * Dc / (2 * k ** 2)), comp={})
            for (kd, j), comp, r in zip(lay, c, rr):
                if kd == "fluid":
                    w = comp["w"](a); Dd = r * (y[j] + 3 * Hc * (1 + w) * y[j + 1] / k ** 2)
                    row["comp"][comp["name"]] = dict(delta=y[j], PhiW=-a ** 2 * Dd / (2 * k ** 2))
                elif kd == "gb":
                    row["comp"][comp["name"]] = dict(delta_g=y[j], delta_b=y[j + 1])
            res.append(row)
        return res

def osc(sv):
    c_ = np.polyfit(xw, sv, 2); r_ = sv - np.polyval(c_, xw); return r_, np.sqrt(np.mean(r_ ** 2)) / max(np.sqrt(np.mean(sv ** 2)), 1e-300)
def label(sv, rg, sg):
    r_, s_ = osc(sv); O = s_ / sg; corr = float(np.corrcoef(r_, rg)[0, 1]) if np.std(r_) > 0 else 0.0
    return dict(O=float(O), corr=corr, label="still" if O < 0.1 else ("follows" if (O >= 0.5 and abs(corr) >= 0.5) else "mixed"))

Q2 = {}
for foot in FOOTS_RUN:
    B = load_b2(foot); h = B["h"]; Ob, Od, Og, On = B["Ob"], B["Od"], B["Og"], B["On"]
    nu = dict(D1.fl("nu", On, 1 / 3, 1 / 3)); nu["coupled"] = True
    base = lambda: [dict(kind="gb", name="gb", Omg=Og, Omb=Ob), dict(nu)]
    zero = lambda a: 0.0
    R = {"KA": {}, "k": {}}
    # ---------- dynamical e-folds on each admissible operative background (reading N, N1), z 1e5 (or z_end) to 1100
    dyn = {}
    for key in Q1[foot]["admissible_N_N1"] + Q1[foot]["admissible_any"][:0]:
        rd, norm, mass, scs, ph0 = key.split("|"); s_c = int(scs[2:]); phi0 = float(ph0.split("=")[1])
        bg = background(foot, phi0, mass, s_c, -1, norm, zmax=1e5)
        sol = bg["sol"]; tt = np.sort(sol.t); yy = sol.sol(tt); a = yy[0]; H = yy[1] / a; x = yy[3] / (H * yy[2])
        g_ = np.array([gamma_over_k(xv) for xv in x])
        m = a <= aZ
        # conformal time d eta = dt / a, in Mpc: t in 1/H0, c/H0 = 2997.92458/h Mpc
        order = np.argsort(a); a_o = a[order]; t_o = tt[order]; g_o = g_[order]
        sel = a_o <= aZ
        eta_int = np.trapezoid(g_o[sel] / a_o[sel], t_o[sel]) * 2997.92458 / h if sel.sum() > 2 else float("nan")
        efold = {kk: float(kk * eta_int) for kk in KS}
        xr = np.interp(aZ, a_o, x[order])
        dyn[key] = dict(z_from=float(1 / a_o.min() - 1), x_z1100=float(xr), Gamma_over_k_z1100=gamma_over_k(xr), efolds=efold)
        P(f"[{foot}] dynamical {key}: integrated from z {1 / a_o.min() - 1:.0f}; x(1100) {xr:+.3f}, Gamma/k(1100) {gamma_over_k(xr):.4f}; e-folds by z 1100 at k " +
          ", ".join(f"{kk}: {efold[kk]:.2f}" for kk in KS))
    R["dynamical"] = dyn
    # conditional (reported, not the frozen word): any background with constant x and chi_b > 0, from horizon entry (eta = 1/k) to z 1100
    H0m = h / 2997.92458
    def Hm(a): return H0m * math.sqrt(B["Or"] / a ** 4 + (B["Ob"] + B["Od"]) / a ** 3 + (1 - B["Or"] - B["Ob"] - B["Od"]))
    from scipy.integrate import quad
    eta1100 = quad(lambda a: 1 / (a * a * Hm(a)), 1e-9, aZ, limit=200)[0]
    cond = {}
    for xv in (-30.0, 0.0, 0.5, 0.9, 2.0, 5.0, 20.0):
        gk = gamma_over_k(xv); cond[str(xv)] = {str(kk): float(gk * max(kk * eta1100 - 1.0, 0.0)) for kk in KS}
    R["conditional_efolds"] = dict(eta_z1100_Mpc=eta1100, by_x=cond, note="B2 background with its cold dust for eta only; Gamma/k from the sub-horizon dispersion")
    P(f"[{foot}] conditional e-folds by z 1100 (eta(1100) = {eta1100:.1f} Mpc, from horizon entry): " + "; ".join(f"x {xv}: " + ", ".join(f"{kk} {v:.2f}" for kk, v in d.items()) for xv, d in cond.items()))
    unstable_all = bool(dyn) and all(max(v["efolds"].values()) > 1.0 for v in dyn.values())
    R["dynamical_unstable_every_admissible"] = unstable_all
    # ---------- quasi-static well
    # beta(a) on the most favourable admissible background (largest beta at z 1100), and the forced best case beta = 5.41
    best = None
    for key in Q1[foot]["admissible_N_N1"]:
        rd, norm, mass, scs, ph0 = key.split("|"); s_c = int(scs[2:]); phi0 = float(ph0.split("=")[1])
        bg = background(foot, phi0, mass, s_c, -1, norm, zmax=1e5)
        r = at_z(bg, 1100)
        bz = 1 / (6 * math.sqrt(2) * bg["Lh"] * r["H"] * r["f"] * math.sqrt(chi_hat(r["x"])))
        if best is None or bz > best[1]: best = (key, bz, bg)
    betas = {}
    if best:
        key, bz, bg = best; order = np.argsort(bg["a"])
        aa, HH, ff, xx_ = bg["a"][order], bg["H"][order], bg["f"][order], bg["x"][order]
        bvals = 1 / (6 * math.sqrt(2) * bg["Lh"] * HH * ff * np.sqrt(np.maximum(chi_hat(xx_), 1e-300)))
        lb = np.log(bvals); la = np.log(aa)
        betas[f"background {key}"] = (lambda a, la=la, lb=lb: float(np.exp(np.interp(math.log(a), la, lb))) if a >= math.exp(la[0]) else float(np.exp(lb[0])))
        P(f"[{foot}] quasi-static beta on the most favourable admissible background ({key}): beta(z 1100) = {bz:.3e}")
        R["beta_best_background"] = dict(key=key, beta_z1100=bz)
    betas["forced beta = 5.41 (best case)"] = (lambda a: 5.41)
    for k in KS:
        row = {}
        dust = D1.Model(h, base() + [D1.fl("d", Od)]).run(k, list(awin) + [aZ], ic="f1a", rtol=1e-9, atol=1e-14)
        def atZ(rr): return [r for r in rr if abs(r["a"] - aZ) < 1e-12][0]
        Pd = atZ(dust)["comp"]["d"]["PhiW"]
        dg = np.array([r["comp"]["gb"]["delta_g"] for r in dust if abs(r["a"] - aZ) > 1e-12]); rg, sg = osc(dg)
        dser = np.array([r["comp"]["d"]["PhiW"] for r in dust if abs(r["a"] - aZ) > 1e-12])
        row["dust"] = dict(PhiW=Pd, **label(dser, rg, sg))
        # KA6: this lane's solver with beta = 0 plus dust equals Model
        mine = ModelV(h, base() + [D1.fl("d", Od)], zero).run(k, list(awin) + [aZ], rtol=1e-9, atol=1e-14)
        ka6 = abs(atZ(mine)["comp"]["d"]["PhiW"] / Pd - 1)
        # KA5: vanishing coupling: baryons-only, beta = 0, equals Model's baryons-only run
        bo = D1.Model(h, base()).run(k, [aZ], ic="f1a", rtol=1e-9, atol=1e-14)[0]["Phi"]
        bo2 = ModelV(h, base(), zero).run(k, [aZ], rtol=1e-9, atol=1e-14)[0]["Phi"]
        row["KA5_dev"] = abs(bo2 / bo - 1); row["KA6_dev"] = ka6
        # MT2: planted still well (the dust's own series) and a planted phase-locked source
        planted = dg / np.max(np.abs(dg)) * np.max(np.abs(dser))
        row["MT2_still"] = dict(label=row["dust"]["label"], ratio=1.0, pass_=row["dust"]["label"] == "still")
        lp = label(planted, rg, sg); row["MT2_phase"] = dict(**lp, pass_=bool(lp["label"] == "still"))
        for mode in ("all", "b"):
            for bn, bf in betas.items():
                rr = ModelV(h, base(), bf, mode=mode).run(k, list(awin) + [aZ], rtol=1e-9, atol=1e-14)
                ser = np.array([r["dphi"] for r in rr if abs(r["a"] - aZ) > 1e-12]); v = atZ(rr)["dphi"]
                lab = label(ser, rg, sg); ratio = abs(v / Pd)
                row[f"{mode}|{bn}"] = dict(ratio=ratio, **lab, prescreen=bool(lab["label"] == "still" and ratio >= 0.5))
        R["k"][str(k)] = row
        P(f"[{foot}] k {k}: dust PhiW {Pd:.4e} ({row['dust']['label']}, O {row['dust']['O']:.3f}); KA5 dev {row['KA5_dev']:.1e}; KA6 dev {ka6:.1e}; MT2 phase {lp['label']} (O {lp['O']:.2f})")
        for kk, vv in row.items():
            if "|" in kk: P(f"      {kk:70s} ratio {vv['ratio']:.3e}  {vv['label']:8s} O {vv['O']:.3f} corr {vv['corr']:+.2f}  pre-screen {'PASS' if vv['prescreen'] else 'FAIL'}")
    band = [str(k) for k in KS if 0.03 <= k <= 0.2]
    qs_pass = {mb: any(R["k"][k][mb]["prescreen"] for k in band) for mb in R["k"][band[0]] if "|" in mb}
    R["quasi_static_prescreen"] = qs_pass
    check(f"KA5 vanishing coupling = GR + baryons ({foot}) to 1e-4", all(R["k"][str(k)]["KA5_dev"] < 1e-4 for k in KS))
    check(f"KA6 dust reference agrees with CMB2's Model ({foot}) to 1e-3 and reads still", all(R["k"][str(k)]["KA6_dev"] < 1e-3 and R["k"][str(k)]["dust"]["label"] == "still" for k in (0.03, 0.1)))
    check(f"MT2 planted still passes, phase-locked reads follows and fails ({foot})", all(R["k"][k]["MT2_still"]["pass_"] and R["k"][k]["MT2_phase"]["label"] == "follows" for k in band))
    if unstable_all: w2 = "NO STILL WELLS (FAILS CMB) [UNSTABLE]"
    elif not Q1[foot]["admissible_N_N1"]: w2 = "NOT EVALUABLE"
    else:
        w2 = "HOLDS STILL WELLS (CANDIDATE)" if any(v for kk, v in qs_pass.items() if kk.startswith("all|background") or kk.startswith("b|background")) else "NO STILL WELLS (FAILS CMB)"
    R["WORD"] = w2
    P(f"[{foot}] Q2 word: {w2}; dynamical unstable on every admissible background: {unstable_all}; quasi-static pre-screen: {qs_pass}")
    Q2[foot] = R
OUT["Q2"] = Q2
OUT["FAIL"] = FAIL
TAG = "_".join(FOOTS_RUN)
json.dump(OUT, open(os.path.join(HERE, f"hzn2_num_{TAG}.json"), "w"), indent=1, default=lambda o: float(o) if isinstance(o, (np.floating, np.integer)) else str(o))
open(os.path.join(HERE, f"hzn2_num_{TAG}.out"), "w").write("\n".join(LOG) + "\nkappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.\n")
P("FAILED:", FAIL if FAIL else "none")
sys.exit(1 if FAIL else 0)
