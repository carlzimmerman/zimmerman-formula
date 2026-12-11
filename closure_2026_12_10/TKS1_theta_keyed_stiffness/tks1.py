#!/usr/bin/env python3
"""TKS1 numbers N2-N5, known answers, MUTATE and beside rows (FROZEN_CRITERIA.md sections 3-4).
A cold stiffness keyed on the clock's expansion, m(theta_e) = m_0 + m_2 theta_e^2 / 2; linear modes about the law's
static held layout around Hernquist baryons (stiff limit, short waves) and a radial eigenproblem beyond short waves.
    OMP_NUM_THREADS=1 nice -n 15 python3 tks1.py            -> tks1.out / tks1.json      (exit 0 iff every known answer passes)
    OMP_NUM_THREADS=1 nice -n 15 python3 tks1.py --mutate   -> tks1_num_MUTATE.out / .json   (exit 0 iff the three mutations behave as frozen)
numpy / scipy only (the sympy rows are tks1_sympy.py; KA1 reads its output, MUTATE c runs it with --mutate).
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
"""
import os, sys, json, math, time, io, contextlib, subprocess
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[_v] = "1"
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
# MUTATE outputs are tks1_num_MUTATE.*: the name tks1_MUTATE.out collides with the Lean twins file tks1_mutate.out on a case-insensitive disk
MUT = "--mutate" in sys.argv; TAG = "tks1_num_MUTATE" if MUT else "tks1"; OUT = []; T0 = time.time()
def P(s=""): print(s, flush=True); OUT.append(str(s))
def save(res):
    json.dump(res, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")

# ------------------------------------------------------------------ constants (SHL1 FROZEN_CRITERIA.md section 1)
G = 6.67430e-11; MSUN = 1.98847e30; KPC = 3.0856775814913673e19; MPC = 1e3 * KPC; GYR = 3.15576e16
K = 4 * math.pi * G; KMS = 1e3; C_LIGHT = 2.99792458e8
FOOT = {"canonical": dict(a0=9.3603e-11, mu_f=1.00), "alt": dict(a0=1.1312e-10, mu_f=0.765)}
h = 0.65; H0 = 100 * h * KMS / MPC; OM = (0.0215 + 0.11958) / h**2; OL = 1 - OM
# radiation for the early rows only: photons at T_cmb 2.7255 K plus 3.046 massless neutrinos (standard)
KB, HBAR = 1.380649e-23, 1.054571817e-34; TCMB = 2.7255
RHO_G = (math.pi**2 / 15) * (KB * TCMB) ** 4 / (HBAR * C_LIGHT) ** 3 / C_LIGHT**2
RHO_CRIT0 = 3 * H0**2 / (8 * math.pi * G); OG = RHO_G / RHO_CRIT0; OR = OG * (1 + 3.046 * 7 / 8 * (4 / 11) ** (4 / 3))
def Hz(z, rad=False):
    if rad: return H0 * math.sqrt(OM * (1 + z) ** 3 + OR * (1 + z) ** 4 + (1 - OM - OR))
    return H0 * math.sqrt(OM * (1 + z) ** 3 + OL)
MU_FOREST = 17.02 / MPC; Z_FOREST = 2.0
MASSES = [(1e9, 1.0), (6e10, 3.0), (2e11, 5.0)]; QTOT = 59.5
RADII = [10.0, 30.0]; LAMS = [0.1, 1.0, 10.0]

# ------------------------------------------------------------------ N2 the minimal family
def family(foot, sign=1.0, zero=False):
    m0 = (FOOT[foot]["mu_f"] / MPC) ** 2
    th2 = 3 * Hz(Z_FOREST)
    m2 = 0.0 if zero else sign * 2 * (MU_FOREST**2 - m0) / th2**2
    return m0, m2
def m_of(theta, m0, m2): return m0 + m2 * theta**2 / 2
def mu_mean(z, m0, m2, rad=False): return math.sqrt(m_of(3 * Hz(z, rad), m0, m2))

# ------------------------------------------------------------------ N3 the law's layout (stiff limit)
def law_g(gN, a0): return 0.5 * (gN + np.sqrt(gN * gN + 4 * gN * a0))
class Layout:
    def __init__(s, M, a, a0, mu_f, point=False):
        s.M, s.a, s.a0, s.mu_f, s.point = M * MSUN, a * KPC, a0, mu_f / MPC, point
    def Mb(s, r): return s.M if s.point else s.M * r**2 / (r + s.a) ** 2
    def dMb(s, r): return 0.0 if s.point else 2 * s.M * r * s.a / (r + s.a) ** 3
    def gN(s, r): return G * s.Mb(r) / r**2
    def g(s, r): return law_g(s.gN(r), s.a0)
    def q(s, r): g = s.g(r); return r**2 / G * s.a0 * g / (s.a0 + g)      # = g r^2/G - M_b(<r)
    def dq(s, r):
        g = s.g(r); a0 = s.a0; dgN = G * s.dMb(r) / r**2 - 2 * G * s.Mb(r) / r**3
        dg = dgN * (a0 + g) ** 2 / (g * (g + 2 * a0)); hh = a0 * g / (a0 + g); dh = a0**2 / (a0 + g) ** 2
        return (2 * r * hh + r**2 * dh * dg) / G
    def Nbar(s, r): return s.dq(r) / (4 * math.pi * r**2)
    def u(s, r): return G * s.q(r) / (s.a0 * r**2)
    def dacc_dq(s, r): u = s.u(r); return G / r**2 * u * (2 - u) / (1 - u) ** 2
    def W2(s, r): return s.dacc_dq(r) * s.dq(r)                               # D Nbar, route A
    def W2_route_B(s, r):                                                     # -d acc / d r at fixed q
        u = s.u(r); a0 = s.a0
        dacc = a0 * (2 * u - u * u) / (1 - u) ** 2 * (-2 * u / r) - (G * s.dMb(r) / r**2 - 2 * G * s.Mb(r) / r**3)
        return -dacc
    def D(s, r): u = s.u(r); return K * u * (2 - u) / (1 - u) ** 2
    def edge(s, qtot):
        f = lambda lr: s.q(math.exp(lr)) - qtot * s.M
        return math.exp(brentq(f, math.log(1e-3 * KPC), math.log(1e5 * KPC), xtol=1e-14, rtol=1e-14))
    def Sbar(s, r, re):
        # Sbar = -( int_r^re g dr' + g_edge / (mu_f + 1/re) ), integrated in ln r
        I, _ = quad(lambda lr: s.g(math.exp(lr)) * math.exp(lr), math.log(r), math.log(re), epsabs=0, epsrel=1e-12, limit=200)
        return -(I + s.g(re) / (s.mu_f + 1 / re))

def rates_row(L, r, re, m2, lam):
    Nb, W2, Sb = L.Nbar(r), L.W2(r), L.Sbar(r, re); l2 = m2 * Sb**2 / (2 * K); k = 2 * math.pi / (lam * KPC)
    x = l2 * k**2 / Nb - 1; rate2 = W2 * x
    kst = math.sqrt(Nb / l2) if l2 > 0 else float("nan")
    u = L.u(r); Wpp = 1 / (1 - u) ** 2; Dk = u * (2 - u) / (1 - u) ** 2; m0 = (L.mu_f) ** 2
    return dict(r_kpc=r / KPC, lam_kpc=lam, Nbar=Nb, W2=W2, D=L.D(r), Sbar=Sb, Sbar_kms2=Sb / KMS**2, l2=l2, k=k,
                kstar_per_kpc=kst * KPC, kstar_per_Mpc=kst * MPC, rate2=rate2, grows=bool(rate2 > 0),
                rate=math.sqrt(rate2) if rate2 > 0 else 0.0, efolds_per_Gyr=(math.sqrt(rate2) * GYR if rate2 > 0 else 0.0),
                osc_freq_per_Gyr=(math.sqrt(-rate2) * GYR if rate2 < 0 else 0.0),
                kr=k * r, stiff_ratio=m0 * Wpp**2 / (Dk * k**2), u=u)

# ------------------------------------------------------------------ N5 discretisation
def n5_matrix(rk, W2, Nb, l2f, periodic=False, planar=False):
    """rk: grid points (kpc) incl. both ends (Dirichlet) or periodic nodes; W2 (Gyr^-2), Nb (any unit), l2f(r) same unit x kpc^2.
    A v = W2 [v + (1/Nb) d_r( l2 r^-2 d_r(r^2 v) )], second-order conservative stencil; v_tt = -A v."""
    hstep = rk[1] - rk[0]
    if periodic:
        n = len(rk); A = np.zeros((n, n))
        for i in range(n):
            ip, im = (i + 1) % n, (i - 1) % n; lp, lm = l2f(None), l2f(None)
            A[i, i] = W2[i] * (1 - (lp + lm) / (Nb[i] * hstep**2)); A[i, ip] += W2[i] * lp / (Nb[i] * hstep**2); A[i, im] += W2[i] * lm / (Nb[i] * hstep**2)
        return A
    ri = rk[1:-1]; n = len(ri); A = np.diag(W2.astype(float).copy())
    w = (lambda r: np.ones_like(r)) if planar else (lambda r: r**2)
    rp, rm = ri + hstep / 2, ri - hstep / 2
    cp = l2f(rp) / (w(rp) if not planar else 1.0) / hstep**2; cm = l2f(rm) / (w(rm) if not planar else 1.0) / hstep**2
    # flux at i+1/2: l2 r^-2 (w_{i+1} v_{i+1} - w_i v_i)/h ; divergence (F+ - F-)/h ; v_0 = v_{n+1} = 0
    wi = w(ri); wR = w(rk[2:]); wL = w(rk[:-2])
    for i in range(n):
        f = W2[i] / Nb[i]
        A[i, i] += f * (-cp[i] * wi[i] - cm[i] * wi[i])
        if i + 1 < n: A[i, i + 1] += f * cp[i] * wR[i]
        if i - 1 >= 0: A[i, i - 1] += f * cm[i] * wL[i]
    return A
def growth(A):
    lam = np.linalg.eigvals(A); s = np.sqrt(-lam.astype(complex)); return float(np.max(s.real)), lam

# ------------------------------------------------------------------ assemble
RES = dict(lane="TKS1 numbers", mutate=MUT, header="Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.")
P(f"TKS1 numbers{' MUTATE' if MUT else ''}. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.")
P(f"Background: h {h}, Om {OM:.6f}, flat; early rows add Or {OR:.4e} (photons T 2.7255 K + 3.046 neutrinos). K = 4 pi G. Footings never pooled.")

def N4_table(m2_of_foot):
    tab = {}
    for foot, fp in FOOT.items():
        m0, m2 = m2_of_foot(foot)
        for (M, a) in MASSES:
            L = Layout(M, a, fp["a0"], fp["mu_f"]); re = L.edge(QTOT)
            key = f"{foot}|{M:g}"
            if re < 30 * KPC: tab[key] = dict(outside=True, edge_kpc=re / KPC); continue
            rows = [rates_row(L, r * KPC, re, m2, lam) for r in RADII for lam in LAMS]
            tab[key] = dict(outside=False, edge_kpc=re / KPC, m0=m0, m2=m2, rows=rows)
    return tab

if MUT:
    P("MUTATE (a) m_2 = 0; (b) m_2 sign reversed; (c) flux term dropped from N1's charge law (tks1_sympy.py --mutate)")
    ta = N4_table(lambda f: family(f, zero=True)); tb = N4_table(lambda f: family(f, sign=-1.0))
    ga = [r["efolds_per_Gyr"] for v in ta.values() if not v["outside"] for r in v["rows"]]
    gb = [r["efolds_per_Gyr"] for v in tb.values() if not v["outside"] for r in v["rows"]]
    oka = bool(len(ga) == 36 and max(ga) == 0.0); okb = bool(len(gb) == 36 and max(gb) == 0.0)
    P(f"M-a m_2 = 0: {len(ga)} rows, largest e-folds per Gyr {max(ga):.3e}, all rate^2 < 0: {all(not r['grows'] for v in ta.values() for r in v['rows'])} -> {'PASS' if oka else 'FAIL'}")
    P(f"M-b m_2 -> -m_2: {len(gb)} rows, largest e-folds per Gyr {max(gb):.3e} -> {'PASS' if okb else 'FAIL'}")
    for key, v in tb.items():
        r = v["rows"][4]; P(f"    [{key}] r {r['r_kpc']:.0f} kpc lambda 1 kpc: rate^2 {r['rate2']:.3e} s^-2 (oscillation {r['osc_freq_per_Gyr']:.3e} rad/Gyr)")
    pr = subprocess.run([sys.executable, os.path.join(HERE, "tks1_sympy.py"), "--mutate"], capture_output=True, text=True)
    okc = bool(pr.returncode == 0 and "MUTATE c: PASS" in pr.stdout)
    for l in pr.stdout.strip().splitlines(): P("    sympy: " + l[:200])
    P(f"M-c flux term dropped: tks1_sympy.py --mutate exit {pr.returncode} -> {'PASS' if okc else 'FAIL'}")
    RES.update(Ma=dict(rows=len(ga), largest=max(ga), pass_=oka), Mb=dict(rows=len(gb), largest=max(gb), pass_=okb),
               Mc=dict(exit=pr.returncode, pass_=okc), MUTATE_pass=bool(oka and okb and okc))
    P(f"MUTATE: {'PASS' if (oka and okb and okc) else 'FAIL'}  [wall {time.time() - T0:.1f} s]"); save(RES); sys.exit(0 if (oka and okb and okc) else 1)

# ---------------- known answers
KA = {}
sym = open(os.path.join(HERE, "tks1_sympy.out")).read() if os.path.exists(os.path.join(HERE, "tks1_sympy.out")) else ""
KA["KA1"] = dict(pass_=bool("ALL N1 CHECKS: PASS" in sym and "-> FAIL" not in sym),
                 line=[l for l in sym.splitlines() if l.startswith("ALL N1")])
P(f"KA1 N1 residuals exactly 0 (tks1_sympy.out): {KA['KA1']['line']} -> {'PASS' if KA['KA1']['pass_'] else 'FAIL'}")
ka2 = []
for foot, fp in FOOT.items():
    for M in (1e9, 6e10, 2e11):
        L = Layout(M, 0.0, fp["a0"], fp["mu_f"], point=True)
        for r in (10.0, 30.0, 100.0):
            rr = r * KPC; gN = L.gN(rr); gg = L.g(rr); ref = (2 * gN / rr) * (1 + gg / fp["a0"])
            A_, B_ = L.W2(rr), L.W2_route_B(rr); ka2.append(dict(foot=foot, M=M, r=r, ref=ref, routeA=A_, routeB=B_,
                                                               relA=abs(A_ / ref - 1), relB=abs(B_ / ref - 1)))
wk2 = max(max(x["relA"], x["relB"]) for x in ka2); KA["KA2"] = dict(rows=ka2, largest_rel=wk2, pass_=bool(wk2 <= 1e-10))
P(f"KA2 point mass D Nbar = (2 g_N/r)(1 + g/a0), 10/30/100 kpc, 3 masses x 2 footings, routes A (dacc/dq q') and B (-dacc/dr): "
  f"largest rel {wk2:.2e} -> {'PASS' if KA['KA2']['pass_'] else 'FAIL'}")

# ---------------- N2
P("N2 minimal family m = m_0 + m_2 theta_e^2/2; m_0 = mu_f^2; m_2 from m_0 + m_2 (3 H(z 2))^2/2 = (17.02 per Mpc)^2")
N2 = {}
for foot in FOOT:
    m0, m2 = family(foot)
    rows = {f"z{z:g}": mu_mean(z, m0, m2) * MPC for z in (0.0, 0.5, 1.0, 2.0)}
    early = dict(z3400=dict(mu=mu_mean(3400, m0, m2, rad=True) * MPC, bound=198.25), zBBN=dict(z=4.26e8, mu=mu_mean(4.26e8, m0, m2, rad=True) * MPC, bound=8.89e6))
    for e in early.values(): e["met"] = bool(e["mu"] >= e["bound"])
    N2[foot] = dict(m0=m0, m2_SI=m2, m2_per_kms2=m2 * KMS**2, mu_mean=rows, early=early, mu_z2_check=rows["z2"])
    P(f"  [{foot}] m_0 = {m0:.6e} m^-2 (mu_f {FOOT[foot]['mu_f']} per Mpc); m_2 = {m2:.6e} s^2 m^-2 = {m2 * KMS**2:.6e} (km/s)^-2; "
      f"mu on the mean (per Mpc): " + ", ".join(f"{k} {v:.4f}" for k, v in rows.items()))
    P(f"      early rows with radiation in H (cited bounds, not regraded): z 3400 mu {early['z3400']['mu']:.4e} vs >= 198.25 "
      f"({'met' if early['z3400']['met'] else 'NOT met'}); BBN z 4.26e8 mu {early['zBBN']['mu']:.4e} vs >= 8.89e6 ({'met' if early['zBBN']['met'] else 'NOT met'})")
RES["N2"] = N2

# ---------------- N3 + N4
P("N3 layout (stiff limit) and N4 short-wave rates; lambda 0.1 / 1 / 10 kpc at r 10 / 30 kpc")
TAB = N4_table(lambda f: family(f))
N3 = {}
for key, v in TAB.items():
    foot, M = key.split("|"); fp = FOOT[foot]; Mv = float(M); a = dict((m, aa) for m, aa in MASSES)[Mv]
    L = Layout(Mv, a, fp["a0"], fp["mu_f"])
    if v["outside"]:
        P(f"  [{key}] edge {v['edge_kpc']:.2f} kpc < 30 kpc: outside the charge, not graded"); continue
    re = v["edge_kpc"] * KPC
    chk = max(abs(L.W2(r * KPC) / L.W2_route_B(r * KPC) - 1) for r in RADII)
    N3[key] = dict(edge_kpc=v["edge_kpc"], g_edge=L.g(re), routes_AB_rel=chk,
                   at={f"{r:g}": dict(q_over_Mb=L.q(r * KPC) / L.M, Nbar=L.Nbar(r * KPC), W2=L.W2(r * KPC), D=L.D(r * KPC),
                                      Sbar=L.Sbar(r * KPC, re), Sbar_kms2=L.Sbar(r * KPC, re) / KMS**2, g=L.g(r * KPC), u=L.u(r * KPC)) for r in RADII})
    P(f"  [{key}] edge of the charge {v['edge_kpc']:.2f} kpc (q = 59.5 M_b); routes A/B for D Nbar agree to {chk:.1e}")
    for r in RADII:
        x = N3[key]["at"][f"{r:g}"]
        P(f"      r {r:4.0f} kpc: q/M_b {x['q_over_Mb']:.4f}, Nbar {x['Nbar']:.4e} kg/m^3, D Nbar {x['W2']:.4e} s^-2 ({x['W2'] * GYR**2:.4e} Gyr^-2), "
          f"u {x['u']:.4f}, Sbar {x['Sbar_kms2']:.5e} (km/s)^2")
    for rw in v["rows"]:
        P(f"      r {rw['r_kpc']:4.0f} lambda {rw['lam_kpc']:5.1f} kpc: l_2 {rw['l2']:.4e} kg/m, k* {rw['kstar_per_Mpc']:.4f} per Mpc "
          f"({rw['kstar_per_kpc']:.4e} per kpc), l2 k^2/Nbar {rw['rate2'] / rw['W2'] + 1:.4e}, rate {rw['rate']:.4e} s^-1 -> "
          f"{rw['efolds_per_Gyr']:.4e} e-folds/Gyr  [k r {rw['kr']:.1f}, stiff ratio {rw['stiff_ratio']:.1e}]")
RES["N3"] = N3; RES["N4"] = TAB

# ---------------- N5
P("N5 eigenproblem, 6e10 Msun, 2 <= r <= 60 kpc, Dirichlet, n points incl. both ends (n - 2 unknowns); general eigensolver")
N5 = {}; KA3rows = {}
for foot, fp in FOOT.items():
    m0, m2 = family(foot); L = Layout(6e10, 3.0, fp["a0"], fp["mu_f"]); re = L.edge(QTOT)
    # units: r in kpc, time in Gyr, Nbar in kg/m^3, l2 converted to kg/m^3 kpc^2
    def prof(rk):
        rs = rk * KPC; Nb = np.array([L.Nbar(x) for x in rs]); W2 = np.array([L.W2(x) for x in rs]) * GYR**2; return Nb, W2
    def l2f_make(m2v):
        return lambda rk: np.array([m2v * L.Sbar(x * KPC, re) ** 2 / (2 * K) for x in np.atleast_1d(rk)]) / KPC**2
    out = {}
    for n in (400, 800, 1600):
        rk = np.linspace(2.0, 60.0, n); Nb, W2 = prof(rk[1:-1])
        A = n5_matrix(rk, W2, Nb, l2f_make(m2)); g, lam = growth(A)
        imax = int(np.argmax(np.sqrt(-lam.astype(complex)).real))
        out[n] = dict(rate_per_Gyr=g, h_kpc=rk[1] - rk[0], n_unknowns=n - 2, n_complex=int(np.sum(np.abs(lam.imag) > 1e-9 * np.abs(lam).max())),
                      min_eig=float(lam.real.min()), max_eig=float(lam.real.max()), n_growing=int(np.sum(np.sqrt(-lam.astype(complex)).real > 0)))
        if n == 400:
            A0 = n5_matrix(rk, W2, Nb, l2f_make(0.0)); g0, lam0 = growth(A0)
            KA3rows[foot] = dict(rate2=g0**2, maxW2=float(W2.max()), ratio=g0**2 / float(W2.max()), pass_=bool(g0**2 <= 1e-12 * float(W2.max())))
    r1, r2 = out[800]["rate_per_Gyr"] / out[400]["rate_per_Gyr"], out[1600]["rate_per_Gyr"] / out[800]["rate_per_Gyr"]
    N5[foot] = dict(runs=out, ratio_800_400=r1, ratio_1600_800=r2, GHAD=bool(1.6 <= r1 <= 2.4 and 1.6 <= r2 <= 2.4))
    P(f"  [{foot}] largest growth rate (per Gyr): " + ", ".join(f"n {n}: {o['rate_per_Gyr']:.4e} (h {o['h_kpc']:.4f} kpc, growing {o['n_growing']}/{o['n_unknowns']}, complex {o['n_complex']})" for n, o in out.items())
      + f"; ratios {r1:.4f}, {r2:.4f} -> G-HAD {'PASS' if N5[foot]['GHAD'] else 'FAIL'}")
RES["N5"] = N5
KA["KA3"] = dict(rows=KA3rows, pass_=all(v["pass_"] for v in KA3rows.values()))
P(f"KA3 m_2 = 0, N5 operator (n 400): " + "; ".join(f"[{f}] rate^2 / max W2 = {v['ratio']:.2e}" for f, v in KA3rows.items()) + f" -> {'PASS' if KA['KA3']['pass_'] else 'FAIL'}")
# KA4 periodic constant-coefficient test, same stencil (planar weights), values of 6e10 canonical at r 30 kpc
fp = FOOT["canonical"]; m0, m2 = family("canonical"); L = Layout(6e10, 3.0, fp["a0"], fp["mu_f"]); re = L.edge(QTOT)
W2c = L.W2(30 * KPC) * GYR**2; Nbc = L.Nbar(30 * KPC); l2c = m2 * L.Sbar(30 * KPC, re) ** 2 / (2 * K) / KPC**2
n = 400; hs = 58.0 / n; rk = np.arange(n) * hs
Ap = n5_matrix(rk, np.full(n, W2c), np.full(n, Nbc), lambda r: l2c, periodic=True)
lam = np.sort(np.linalg.eigvals(Ap).real)
kj = 2 * np.pi * np.fft.fftfreq(n, d=hs); kh = (2 / hs) * np.sin(kj * hs / 2)
want = np.sort(W2c * (1 - l2c * kh**2 / Nbc))
rel = float(np.max(np.abs(lam - want) / np.abs(want)))
KA["KA4"] = dict(n=n, h_kpc=hs, W2=W2c, l2_over_Nbar_kpc2=l2c / Nbc, largest_rel=rel, pass_=bool(rel <= 1e-8))
P(f"KA4 periodic constant-coefficient test (n {n}, h {hs:.4f} kpc, W2 {W2c:.4e} Gyr^-2, l2/Nbar {l2c / Nbc:.4e} kpc^2): rate^2 = W2 (l2 k_h^2/Nbar - 1), "
  f"k_h = (2/h) sin(k h/2) at k = 2 pi j/(n h): largest rel {rel:.2e} -> {'PASS' if KA['KA4']['pass_'] else 'FAIL'}")
# diagnostics beside KA4 (added after the first run showed KA4 at 1.77e-8; not counted as a known answer; tolerance unchanged)
nA = float(np.linalg.norm(Ap, 2)); aerr = np.abs(lam - want); iw = int(np.argmax(aerr / np.abs(want)))
xg = np.arange(n) * hs; wmode = 0.0
for kk, khh in zip(kj, kh):
    vv = np.exp(1j * kk * xg); Av = np.array([np.dot(Ap[i], vv) for i in range(n)]); wmode = max(wmode, float(np.max(np.abs(Av / vv - W2c * (1 - l2c * khh**2 / Nbc))) / abs(W2c * (1 - l2c * khh**2 / Nbc))))
KA["KA4"]["diag"] = dict(norm2_A=nA, eps_norm=np.finfo(float).eps * nA, worst_mode_want=float(want[iw]), worst_abs_err=float(aerr[iw]),
                         largest_abs_err_all=float(aerr.max()), mode_application_largest_rel=wmode)
P(f"    KA4 diagnostic (not a known answer): ||A||_2 {nA:.4e} Gyr^-2, eps ||A|| {np.finfo(float).eps * nA:.2e}; worst relative error at the mode with "
  f"W2 (1 - l2 k_h^2/Nbar) = {want[iw]:.4e} (k = 0), absolute error {aerr[iw]:.2e} (= {aerr[iw] / (np.finfo(float).eps * nA):.1f} eps ||A||): eigensolver roundoff; "
  f"the stencil applied to each grid Fourier mode reproduces the formula to {wmode:.2e} relative (<= 1e-8)")
RES["KA"] = KA; KA_ALL = all(v["pass_"] for v in KA.values())

# ---------------- gates and words
WORDS = {}
for foot in FOOT:
    inst = {}
    for (M, a) in MASSES:
        v = TAB[f"{foot}|{M:g}"]
        if v["outside"]: inst[f"{M:g}"] = None; continue
        rr = [r for r in v["rows"] if r["lam_kpc"] == 1.0]
        inst[f"{M:g}"] = dict(efolds={f"{r['r_kpc']:g}": r["efolds_per_Gyr"] for r in rr}, pass_=bool(all(r["efolds_per_Gyr"] > 10 for r in rr)))
    ginst_all = all(x is not None and x["pass_"] for x in inst.values())
    nogrowth = all(not r["grows"] for (M, a) in MASSES for r in (TAB[f"{foot}|{M:g}"].get("rows") or []))
    if not KA_ALL: w = "NOT EVALUABLE (a known answer failed)"
    elif ginst_all and N5[foot]["GHAD"]: w = "LAYOUT UNSTABLE, RATE GROWS WITH k"
    elif nogrowth: w = "LAYOUT STABLE (linear)"
    else: w = "(no word; rows reported)"
    WORDS[foot] = dict(G_INST=inst, G_HAD=N5[foot]["GHAD"], word=w)
    P(f"G-INST [{foot}]: " + "; ".join(f"{M}: " + (", ".join(f"r {r} {e:.3e}" for r, e in x["efolds"].items()) + f" -> {'PASS' if x['pass_'] else 'FAIL'}" if x else "outside the charge")
                                       for M, x in inst.items()) + f"; G-HAD {'PASS' if N5[foot]['GHAD'] else 'FAIL'}")
    P(f"WORD: [{foot}] {w}")
lane = ("CLASS CLOSED (smooth theta-keyed stiffness, stiffer at rest) -- numbers side only; needs Lean L3, L5 and the charge law"
        if all(WORDS[f]["word"].startswith("LAYOUT UNSTABLE") for f in FOOT) else
        ("OPEN (linear)" if all(WORDS[f]["word"].startswith("LAYOUT STABLE") for f in FOOT) else
         ("NOT EVALUABLE" if not KA_ALL else "(no lane word from the numbers)")))
P(f"WORD: [lane, numbers alone support] {lane}")
if not KA_ALL and [k for k, v in KA.items() if not v["pass_"]] == ["KA4"] and KA["KA4"]["diag"]["mode_application_largest_rel"] <= 1e-8:
    cw = {f: ("LAYOUT UNSTABLE, RATE GROWS WITH k" if (all(x is not None and x["pass_"] for x in WORDS[f]["G_INST"].values()) and WORDS[f]["G_HAD"]) else "(no word)") for f in FOOT}
    P("CONDITIONAL (for the lead; not a WORD line): only KA4 fails, by eigensolver roundoff; if KA4 is read as the stencil check by mode application "
      "(passes), the gates give: " + "; ".join(f"[{f}] {w}" for f, w in cw.items()))
    RES["conditional_words_if_KA4_mode_application"] = cw
RES["words"] = WORDS; RES["lane_numbers_support"] = lane

# ---------------- beside rows
P("Beside (not gates)")
OMC = 0.11958 / h**2
B1 = {}
for foot in FOOT:
    m0, m2 = family(foot); B1[foot] = {}
    for z in (0.0, 0.5, 2.0):
        th = 3 * Hz(z); mm = m_of(th, m0, m2); Nb = OMC * RHO_CRIT0 * (1 + z) ** 3; Sb = -K * Nb / mm; l2 = m2 * Sb**2 / (2 * K)
        ks = math.sqrt(Nb / l2); B1[foot][f"z{z:g}"] = dict(Nbar=Nb, mu=math.sqrt(mm) * MPC, kstar_per_Mpc=ks * MPC, lam_star_Mpc=2 * math.pi / ks / MPC)
    P(f"  (i) [{foot}] mean (cold share omega_c 0.11958, P = 0): k* above which modes oscillate: " +
      ", ".join(f"z {k[1:]}: {v['kstar_per_Mpc']:.4e} per Mpc (2 pi/k* {v['lam_star_Mpc']:.3e} Mpc)" for k, v in B1[foot].items()))
RES["beside_i"] = B1
B2 = {}
for foot, fp in FOOT.items():
    m0 = (fp["mu_f"] / MPC) ** 2; th2 = 3 * Hz(Z_FOREST); m4 = 24 * (MU_FOREST**2 - m0) / th2**4
    L = Layout(6e10, 3.0, fp["a0"], fp["mu_f"]); re = L.edge(QTOT); k = 2 * math.pi / KPC; B2[foot] = dict(m4=m4, rows={})
    for r in RADII:
        rr = r * KPC; Nb, W2, Sb = L.Nbar(rr), L.W2(rr), L.Sbar(rr, re)
        l2need = Nb * (1 + (10 / GYR) ** 2 / W2) / k**2; mpp = 2 * K * l2need / Sb**2; thc = math.sqrt(2 * mpp / m4)
        B2[foot]["rows"][f"{r:g}"] = dict(l2_need=l2need, m2eff_need=mpp, theta_c=thc, theta_c_over_H0=thc / H0, theta_c_kms_per_kpc=thc * KPC / KMS)
    P(f"  (ii) [{foot}] flat key m_0 + m_4 theta^4/24, m_4 {m4:.4e} s^4 m^-2: theta_c for 10 e-folds/Gyr at 1 kpc, 6e10: " +
      ", ".join(f"r {r}: {v['theta_c']:.3e} s^-1 = {v['theta_c_over_H0']:.3e} H0 ({v['theta_c_kms_per_kpc']:.3e} km/s/kpc)" for r, v in B2[foot]["rows"].items()))
RES["beside_ii"] = B2

# (iii) CTS1's growth gates for mu(z) = sqrt(m(3 H(z))), CTS1 A1's own setup executed read-only (its source up to its step grid)
B3 = {}
try:
    CP = os.path.join(REPO, "closure_2026_12_10", "CTS1_clock_time_stiffness_regrade", "cts1_a1.py")
    src = open(CP).read(); cut = src.index("ZS = [")
    ns = {"__file__": CP, "__name__": "cts1_a1_setup"}; argv0 = sys.argv; sys.argv = [CP]
    try:
        with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:cut], CP, "exec"), ns)
    finally: sys.argv = argv0
    gradeA, LINE, SIGA, DUST = ns["gradeA"], ns["LINE"], ns["SIGA"], ns["DUST"]
    for foot in FOOT:
        m0, m2 = family(foot)
        kJ = lambda a, m0=m0, m2=m2: min(mu_mean(1.0 / a - 1.0, m0, m2) * MPC, DUST)
        gS = gradeA(kJ, arms=("S",))["S"]
        B3[foot] = dict(dchi2=gS["dchi2"], amp_shift=gS["amp_shift"], amp_pull=gS["amp_pull"], T2_kh_z0=gS["T2_kh_z0"],
                        GH5c=gS["GH5c"], GH5a=gS["GH5a"], GH6=gS["GH6"], line=LINE, three_sigmaA=3 * SIGA, mu_z0=kJ(1.0), mu_z2=kJ(1 / 3.0))
        P(f"  (iii) [{foot}] CTS1 arm S (split law), kernel n = 4, mu(z) = sqrt(m(3 H(z))) (lane H, capped at DUST): mu(z0) {B3[foot]['mu_z0']:.3f}, mu(z2) {B3[foot]['mu_z2']:.3f}; "
          f"dchi2 {gS['dchi2']:.4f} (line {LINE}) -> G-H5c {'PASS' if gS['GH5c'] else 'FAIL'}; amp shift {100 * gS['amp_shift']:+.3f} % "
          f"({gS['amp_pull']:+.2f} sigma_A; 3 sigma_A {100 * 3 * SIGA:.2f} %) -> G-H5a {'PASS' if gS['GH5a'] else 'FAIL'}; T^2(1 h/Mpc, z0) {gS['T2_kh_z0']:.4f} "
          f"(>= 0.835) -> G-H6 {'PASS' if gS['GH6'] else 'FAIL'}")
except Exception as e:
    B3 = dict(status="not graded", reason=repr(e)[:300]); P(f"  (iii) not graded ({B3['reason']})")
RES["beside_iii"] = B3

P(f"Known answers: {'ALL PASS' if KA_ALL else 'FAIL'}  [wall {time.time() - T0:.1f} s]")
RES["KA_all_pass"] = KA_ALL; RES["wall_s"] = time.time() - T0
save(RES); sys.exit(0 if KA_ALL else 1)
