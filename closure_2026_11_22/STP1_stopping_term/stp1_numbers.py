"""STP1 numbers (FROZEN_CRITERIA.md, sha256 in FROZEN_SHA256.txt): T2' beta_max (local and cosmic lines) for C-C, T3 second
variation (delta P, delta psi) around the static law, T4(a) C-B0 sizes (Delta psi_pay, cosmic roll, front tail), T4(b) the
momentum part Pi at R_k, T5 the background (copy of DEX1's CBK1 machinery), per KiDS cell (ACT2's 16 per footing).
Reads ACT2's act2_numbers.json and DESI thinned chains read-only; nothing outside this folder changes.
Usage: nice -n 19 python3 -I -B stp1_numbers.py ACT2_JSON CHAIN_DIR OUT.json
Units in the profile integrals: G = a0 = M_b = 1 (r_M = 1, v_f = 1). Footings never pooled.
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import sys, os, json, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import numpy as np
from scipy.integrate import quad
from scipy.stats import chi2, norm

T0 = time.time(); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
ACT2, CH, OUTF = sys.argv[1], sys.argv[2], sys.argv[3]
G = 6.6743e-11; c = 2.99792458e8; MSUN = 1.98892e30; KPC = 3.0856775814913673e19; GYR = 3.15576e16
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
H0 = 67.4e3 / 3.0857e22; RHO_CRIT = 3 * H0**2 / (8 * math.pi * G); RHO_DE = 0.6847 * RHO_CRIT
cells = json.load(open(ACT2))["cells"]
res = {"lane": "STP1", "criteria_sha256": open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "FROZEN_SHA256.txt")).read().split()[0],
       "cells": [], "per_footing": {}}

# law profile, point-mass baryons (as ACT2 / DEX1): s(x) with s^2 + s y - y = 0, y = 1/x^2
class _S(float):
    """s with 1 - s carried exactly (s -> 1 at the point mass)."""
    def __new__(cls, s, om): o = float.__new__(cls, s); o.om = om; return o
def s_law(x):
    y = 1 / x**2; rt = math.sqrt(y * y + 4 * y); return _S((-y + rt) / 2, 2 / (2 + y + rt))
def _om(s): return s.om if isinstance(s, _S) else 1 - s
def w(s): return -s - math.log(_om(s))
def wstar(s): return s * s / _om(s) - w(s)
def u(s): return w(s) - wstar(s)                       # a0 dW/da0 / (a0^2/K): the scalar source of the held sector
def Qp(x):                                             # dQ/dx, Q = s x^2
    hh = 1e-6 * x; return ((s_law(x + hh) * (x + hh)**2) - (s_law(x - hh) * (x - hh)**2)) / (2 * hh)
qd = lambda f, a, b: quad(f, a, b, limit=400, epsabs=1e-14, epsrel=1e-10)[0]

# psi from a spherical source density rho(x) (any units): psi(r) = -[ (1/r) Int_0^r rho x^2 dx + Int_r^X rho x dx ] * 4 pi (kernel 1/|x-x'|)
def pot(rho, r, X):
    return (qd(lambda q: rho(q) * q * q, 1e-6, min(r, X)) / r + (qd(lambda q: rho(q) * q, r, X) if r < X else 0.0))

for cl in cells:
    fo = cl["footing"]; a0 = FOOT[fo]; lM = cl["logMb"]; xk = cl["x_k"]
    Mb = 10**lM * MSUN; vf = (G * Mb * a0) ** 0.25; rM = math.sqrt(G * Mb / a0); cd = c / vf
    Wsw = max(cl["L1"].get("W_sw", 0), cl["L2"].get("W_sw", 0)); Wsw_min = min(cl["L1"].get("W_sw", 1e9), cl["L2"].get("W_sw", 1e9))
    o = dict(footing=fo, z=cl["z"], k=cl["k"], logMb=lM, x_k=xk, vf_kms=vf / 1e3, c_over_vf=cd, rM_kpc=rM / KPC, tunit_Gyr=rM / vf / GYR)
    # ---- C-C: scalar charge and static psi (run units): lap psi = 2 beta u(s)/cd^4 ; delta a0/a0 = beta psi
    S_in = qd(lambda q: q * q * u(s_law(q)), 1e-6, xk)                       # in M_b v_f^2 / (a0^2/K -> 1/(4 pi)) ... per 4 pi below
    psi_unit = lambda r: pot(lambda q: u(s_law(q)), r, xk)                    # Int-kernel of u, positive-definite part sign kept
    # |delta a0/a0| = beta^2 * 2/cd^4 * |kernel|  (the 4 pi of the Green function cancels the 1/(4 pi) of K = 4 pi G)
    kern = max(abs(psi_unit(r)) for r in np.geomspace(0.05, xk, 40))
    beta_loc = math.sqrt(1e-3 * cd**4 / (2 * kern))
    o.update(S_scalar_inside_xk=S_in, kernel_max=kern, beta_max_local=beta_loc)
    # ---- cosmic line: eps = sigma_bar / (rho_crit c^2) = |S| (v_f/c)^2 Omega_bgal (per M_b); Delta psi = beta eps * I_cos, I_cos from the ODE below
    o["S_hat"] = abs(S_in)
    # ---- T3 second variation (delta p, delta psi) at psi = 0: W(p, a) = (a^2/K) w(K p/a), a = e^{beta psi}; units K = 1 (factor common)
    def hess(sv, beta):
        # derivatives by finite differences in (p, psi)
        def Wf(pp, ps):
            a = math.exp(beta * ps); return a * a * w(pp / a)
        e1, e2 = 1e-5, 1e-6
        Wpp = (Wf(sv + e1, 0) - 2 * Wf(sv, 0) + Wf(sv - e1, 0)) / e1**2
        Wqq = (Wf(sv, e2) - 2 * Wf(sv, 0) + Wf(sv, -e2)) / e2**2
        Wpq = (Wf(sv + e1, e2) - Wf(sv + e1, -e2) - Wf(sv - e1, e2) + Wf(sv - e1, -e2)) / (4 * e1 * e2)
        return Wpp, Wqq, Wpq
    o["_hess"] = hess
    # ---- C-B0 sizes (SI): Delta psi_pay = sqrt(G W_sw / (c^4 R_k)); cosmic roll; front tail ratio
    Rk = xk * rM; Wsw_J = Wsw * Mb * vf**2
    o["dpsi_pay"] = math.sqrt(G * Wsw_J / (c**4 * Rk))
    rho_h = lambda q: w(s_law(q))
    o["front_over_centre"] = pot(rho_h, xk, xk) / pot(rho_h, 0.05, xk)
    psidot = lambda onepw: math.sqrt(8 * math.pi * G * RHO_DE * onepw)
    o["dpsi_cos"] = {f"1+w={ow:g},dt={dt:g}Gyr": psidot(ow) * dt * GYR for ow in (6.3e-5, 6.6e-5, 1e-3) for dt in (0.1, 1.0, 10.0)}
    o["onepw_window_max"] = {f"dt={dt:g}Gyr": (o["dpsi_pay"] / (math.sqrt(8 * math.pi * G * RHO_DE) * dt * GYR))**2 for dt in (1.0, 10.0)}
    # ---- T4(b) momentum part at R_k on the law profile: Pi = wstar(s) x / (Q'(x) (y + s))
    sk = s_law(xk); o["Pi_front"] = wstar(sk) * xk / (Qp(xk) * (1 / xk**2 + sk))
    o["W_sw_max"] = Wsw; o["W_sw_min"] = Wsw_min
    res["cells"].append(o)

# ---- cosmic drift of psi from the held scalar source (copy of DEX1's Madau shape; LCDM background)
OMM, OMEFF = 0.31, 0.69
def hubble(zz): return math.sqrt(OMM * (1 + zz)**3 + OMEFF)          # in units of H0
def sfrd(zz): return 0.015 * (1 + zz)**2.7 / (1 + ((1 + zz) / 2.9)**5.6)
zs = np.linspace(0, 12, 1201)
rho_ = np.array([quad(lambda zz: sfrd(zz) / ((1 + zz) * hubble(zz)), z_, 20, limit=200)[0] for z_ in zs]); MS = rho_ / rho_[0]
# psi'' + 3 H psi' = -3 H0^2 beta eps S(a) a^-3 (held source dilutes as matter); integrate in ln a from z = 12, unit amplitude (beta eps = 1)
from scipy.integrate import solve_ivp
def rhs(lna, Y):
    a = math.exp(lna); zz = 1 / a - 1; Hh = hubble(zz)
    dlnH = (-1.5 * OMM * (1 + zz)**3) / Hh**2                       # dlnH/dlna
    Sa = float(np.interp(zz, zs, MS)) * a**-3
    # d2psi/dlna2 + (3 + dlnH) dpsi/dlna = -3 Sa / Hh^2
    return [Y[1], -(3 + dlnH) * Y[1] - 3 * Sa / Hh**2]
sol = solve_ivp(rhs, [math.log(1 / 13), 0.0], [0, 0], rtol=1e-9, atol=1e-12)
I_cos_total = abs(sol.y[0, -1])
sol3 = solve_ivp(rhs, [math.log(1 / 13), math.log(1 / 4)], [0, 0], rtol=1e-9, atol=1e-12)
I_cos = abs(sol.y[0, -1] - sol3.y[0, -1])                           # drift since z = 3 (frozen line)
res["I_cos_since_z3"] = I_cos; res["I_cos_total"] = I_cos_total
P(f"cosmic drift kernel: Delta psi / (beta eps) = {I_cos:.4f} since z = 3 ({I_cos_total:.4f} since z = 12)")

# ---- chains (copy of DEX1's CBK1 machinery, reduced to the linear sigma shift)
A = np.linspace(0.02, 1.0, 9801)
def S_madau(a): return np.interp(1 / a - 1, zs, MS)
def rho_eff(amp, Sf):
    C = amp * Sf(A); dC = np.diff(C, prepend=0.0); lost = np.cumsum(A**-3 * dC); new = C * A**-3
    return OMEFF + lost[-1] - new[-1] - lost + new
def cpl_fit(r):
    m = A >= 0.4; y = np.log(r[m] / r[-1]); a = A[m]
    M = np.vstack([-3 * np.log(a), -3 * (np.log(a) + (1 - a))]).T
    (p, qq), *_ = np.linalg.lstsq(M, y, rcond=None); return float(p - 1), float(qq)
def chain(fn):
    d = np.loadtxt(fn); wt = d[:, 0]; Xc = d[:, 1:3]
    mu = np.average(Xc, axis=0, weights=wt); return mu, np.linalg.inv(np.cov(Xc.T, aweights=wt))
def sig(m): return float(norm.isf(chi2.sf(m, 2) / 2))
sets = {k: chain(os.path.join(CH, k + ".txt")) for k in ("pantheonplus", "union3", "desy5sn")}
LCDM = {k: sig(float((np.array([-1, 0]) - v[0]) @ v[1] @ (np.array([-1, 0]) - v[0]))) for k, v in sets.items()}
ka_ok = all(abs(LCDM[k] - e) <= 0.01 for k, e in zip(LCDM, (2.56, 3.39, 3.91)))
P(f"KA chains (DEX1 KA2 LCDM row): {LCDM} -> {'PASS' if ka_ok else 'FAIL'}")
res["KA_chains"] = dict(LCDM=LCDM, ok=bool(ka_ok))
def dsigma(amp):
    w0, wa = cpl_fit(rho_eff(amp, S_madau)); o = {}
    for k, (mu, ic) in sets.items():
        m0 = float((np.array([-1, 0]) - mu) @ ic @ (np.array([-1, 0]) - mu)); gr = 2 * ic @ (np.array([-1, 0]) - mu)
        dm = float(gr @ np.array([w0 + 1, wa])); hh = 1e-4; o[k] = (sig(m0 + hh) - sig(m0 - hh)) / (2 * hh) * dm
    return w0, wa, o

for fo in FOOT:
    cs = [x for x in res["cells"] if x["footing"] == fo]
    # eps upper corner: |S_hat| max, v_f 300 km/s, Omega_bgal 0.006 (DEX1 high corner)
    Shat = max(x["S_hat"] for x in cs)
    eps_hi = Shat * (300e3 / c)**2 * 0.006
    beta_cos = math.sqrt(1e-3 / (eps_hi * I_cos))
    beta_loc = min(x["beta_max_local"] for x in cs)
    beta_max = min(beta_cos, beta_loc)
    # T3 second variation at s in (0.05, 0.5, 0.95), k = 1/R_k and 1/R_ta (x_ta ~ 11 x_k as the most demanding scale used)
    worst = None
    for x in cs:
        for sv in (0.05, 0.5, 0.95):
            Wpp, Wqq, Wpq = x["_hess"](sv, beta_max)
            for kk in (1 / x["x_k"], 1 / (11.0 * x["x_k"])):
                grad = x["c_over_vf"]**4 * kk**2 / (8 * math.pi) * 4 * math.pi      # (c^4/(8 pi G)) k^2 in units a0^2/K (K = 4 pi G)
                det = Wpp * (Wqq + grad) - Wpq**2
                rel = det / (Wpp * grad)
                worst = rel if worst is None else min(worst, rel)
    # Pi, C-B0
    Pi = [x["Pi_front"] for x in cs]; dpay = [x["dpsi_pay"] for x in cs]; tail = [x["front_over_centre"] for x in cs]
    roll_lo = min(x["dpsi_cos"]["1+w=6.3e-05,dt=0.1Gyr"] for x in cs); roll_1 = min(x["dpsi_cos"]["1+w=6.3e-05,dt=1Gyr"] for x in cs)
    win10 = max(x["onepw_window_max"]["dt=10Gyr"] for x in cs); win1 = max(x["onepw_window_max"]["dt=1Gyr"] for x in cs)
    # T5 at beta_max: Omega exchanged held <-> psi ~ beta eps Delta psi = beta^2 eps^2 I_cos (energy units of rho_crit c^2)
    Om_exch = beta_max**2 * eps_hi**2 * I_cos
    w0, wa, ds = dsigma(Om_exch); w0t, wat, dst = dsigma(1e-3)
    xi_eq = Om_exch / 0.26 / math.log(1091)
    pf = dict(beta_max_local=beta_loc, beta_max_cosmic=beta_cos, beta_max=beta_max, binding="cosmic" if beta_cos < beta_loc else "local",
              eps_hi=eps_hi, S_hat_max=Shat, T3_second_variation_min_rel_det=worst, T3_pass=bool(worst > 0),
              Pi_front=[min(Pi), max(Pi)], Pi_not_negligible=bool(min(Pi) >= 0.1),
              dpsi_pay=[min(dpay), max(dpay)], front_over_centre=[min(tail), max(tail)],
              dpsi_cos_min_6p3e5_0p1Gyr=roll_lo, dpsi_cos_min_6p3e5_1Gyr=roll_1, roll_over_pay_min=roll_lo / max(dpay),
              onepw_window_max_10Gyr=win10, onepw_window_max_1Gyr=win1,
              T5=dict(Omega_exch=Om_exch, w0=w0, wa=wa, dsigma=ds, xi_eq=xi_eq, pass_=bool(all(abs(v) <= 0.01 for v in ds.values()) and -0.0035 <= xi_eq <= 0.0011),
                      test_amp_1e3=dict(w0=w0t, wa=wat, dsigma=dst)),
              c_over_vf=[min(x["c_over_vf"] for x in cs), max(x["c_over_vf"] for x in cs)], M1_beta=1e3 * beta_max,
              M1_T2p_delta_a0_local=1e-3 * (1e3)**2 * (beta_max / beta_loc)**2, M1_T2p_fails=True)
    pf["M1_T2p_fails"] = bool(pf["M1_T2p_delta_a0_local"] > 1e-3 or (1e3 * beta_max / beta_cos)**2 * 1e-3 > 1e-3)
    res["per_footing"][fo] = pf
    P(f"[{fo}] T2' beta_max: local {beta_loc:.3e}, cosmic {beta_cos:.3e} (eps_hi {eps_hi:.2e}) -> beta_max {beta_max:.3e} ({pf['binding']}); "
      f"T3 2nd variation min det/(Wpp grad) {worst:.6f} -> {'PASS' if worst > 0 else 'FAIL'}")
    P(f"[{fo}] T4(b) momentum part Pi = Delta L / (N g R_k) at R_k: {min(Pi):.3f}-{max(Pi):.3f} -> {'NOT NEGLIGIBLE' if min(Pi) >= 0.1 else 'small'}")
    P(f"[{fo}] C-B0: Delta psi_pay {min(dpay):.2e}-{max(dpay):.2e}; psi(R_k)/psi(centre) for a light psi {min(tail):.3f}-{max(tail):.3f}; "
      f"cosmic roll at 1+w = 6.3e-5 over 0.1 / 1 Gyr >= {roll_lo:.2e} / {roll_1:.2e} (roll/pay >= {roll_lo / max(dpay):.2e}); "
      f"window needs 1 + w <= {win1:.2e} (1 Gyr) / {win10:.2e} (10 Gyr)")
    P(f"[{fo}] T5 at beta_max: Omega_exch {Om_exch:.2e}, xi_eq {xi_eq:.2e}, w0 {w0:+.3e} wa {wa:+.3e}, dsigma {ds} -> {'PASS' if pf['T5']['pass_'] else 'FAIL'}")
    P(f"[{fo}] M1 beta = 1e3 beta_max: local delta a0/a0 ~ {pf['M1_T2p_delta_a0_local']:.2e} -> T2' {'FAILS' if pf['M1_T2p_fails'] else 'passes'}")
for x in res["cells"]:
    x.pop("_hess", None)
    P(f"  [{x['footing']}] z {x['z']} k {x['k']} log M_b {x['logMb']}: x_k {x['x_k']:.2f} c/v_f {x['c_over_vf']:.0f} t_unit {x['tunit_Gyr']:.4f} Gyr | "
      f"S(<x_k) {x['S_scalar_inside_xk']:+.4f} kernel {x['kernel_max']:.4f} beta_loc {x['beta_max_local']:.3e} | Pi {x['Pi_front']:.3f} | dpsi_pay {x['dpsi_pay']:.2e} tail {x['front_over_centre']:.3f}")
res["log"] = LOG; res["seconds"] = round(time.time() - T0, 1)
json.dump(res, open(OUTF, "w"), indent=1, default=str)
P(f"done in {res['seconds']} s. Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
