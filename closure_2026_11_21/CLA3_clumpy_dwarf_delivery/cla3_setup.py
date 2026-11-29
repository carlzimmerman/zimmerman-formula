#!/usr/bin/env python3
"""CLA3 setup (copied unchanged from CLA2 apart from file names; CLA2 copied from CLA1, changed: KA2 = EdS + CLA1 values; rho_ta from the ODE; FROZEN_CRITERIA.md): KD1 canonical background, CLASS linear P(k) (law off,
cold dark energy as pressureless dust), growth D(a), f(a), the spherical-collapse turnaround (delta_ta,lin, Delta_ta)
and the known answers KA1-KA3.  nice -n 19 python3 -I -B cla3_setup.py -> cla3_setup.json / .out
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
KD1 = json.load(open(os.path.join(REPO, "closure_2026_11_06", "KD1_unpinned_kq_dust", "kd1.json")))["footings"]["canonical"]["setting"]
h, wb, wd, ns, As, tau = KD1["h"], KD1["omega_b"], KD1["omega_d"], KD1["n_s"], KD1["A_s_QX15"], KD1["tau"]
Om = (wb + wd) / h ** 2; Omd = wd / h ** 2; Omb = wb / h ** 2; OL = 1 - Om
KMS = 1.0227121650537077e-3                      # kpc/Myr per km/s
G = 4.30091e-6 * KMS ** 2                        # kpc^3 / (Msun Myr^2)
H0 = 0.1 * h * KMS                               # 1/Myr
rhoc0 = 3 * H0 ** 2 / (8 * math.pi * G)          # Msun/kpc^3
def E(a): return math.sqrt(Om / a ** 3 + OL)
def t_of_a(a): return 2 / (3 * H0 * math.sqrt(OL)) * math.asinh(math.sqrt(OL / Om) * a ** 1.5)
def a_of_t(t): return (Om / OL) ** (1 / 3) * math.sinh(1.5 * math.sqrt(OL) * H0 * t) ** (2 / 3)
def Dun(a): return E(a) * quad(lambda x: 1 / (x * E(x)) ** 3, 0, a, epsabs=0, epsrel=1e-10)[0]
D1 = Dun(1.0)
def D(a): return Dun(a) / D1
def f_of(a, e=1e-4): return (math.log(D(a * (1 + e))) - math.log(D(a * (1 - e)))) / (math.log(1 + e) - math.log(1 - e))

# ---------------- CLASS linear P(k), z = 0
from classy import Class
cl = Class(); kmax = 80.0
cl.set({"h": h, "omega_b": wb, "omega_cdm": wd, "n_s": ns, "A_s": As, "tau_reio": tau, "output": "mPk",
        "P_k_max_1/Mpc": kmax, "z_max_pk": 0.0})
cl.compute()
kk = np.geomspace(1e-4, kmax * 0.98, 600)                  # 1/Mpc
pk = np.array([cl.pk_lin(k, 0.0) for k in kk])             # Mpc^3
s8 = cl.sigma8(); cl.struct_cleanup()
P(f"KD1 canonical: h {h:.5f} Om {Om:.5f} Om_d {Omd:.5f} Om_b {Omb:.5f} n_s {ns:.4f} A_s {As:.4e}; CLASS sigma8 {s8:.4f}")
ka3 = 0.78 <= s8 <= 0.84
P(f"KA3 sigma8 in [0.78, 0.84]: {'PASS' if ka3 else 'FAIL'}")

# ---------------- spherical collapse: turnaround at a_target
ai = 1 / 51.0
def turn(delta_i, Omx=None):
    """shell with comoving x = 1 kpc, mass GM = H0^2 Om / 2; returns (t_turn, R_turn). Omx = 1 -> EdS check."""
    Omu = Om if Omx is None else Omx; OLu = 1 - Omu
    Eu = lambda a: math.sqrt(Omu / a ** 3 + OLu)
    GM = 0.5 * H0 ** 2 * Omu
    if Omx is None: Hi = H0 * E(ai); fi = f_of(ai); t0 = t_of_a(ai); t1 = 3 * t_of_a(1.0)
    else: Hi = H0 * Eu(ai); fi = 1.0; t0 = 2 / (3 * H0) * ai ** 1.5; t1 = 3 * 2 / (3 * H0)
    Ri = ai * (1 + delta_i) ** (-1 / 3); Vi = Hi * Ri * (1 - fi * delta_i / (3 * (1 + delta_i)))
    ev = lambda t, y: y[1]; ev.terminal = True; ev.direction = -1
    sol = solve_ivp(lambda t, y: [y[1], -GM / y[0] ** 2 + OLu * H0 ** 2 * y[0]], (t0, t1), [Ri, Vi],
                    events=ev, rtol=1e-10, atol=1e-14, max_step=50.0)
    if not sol.t_events[0].size: return math.inf, math.nan
    return float(sol.t_events[0][0]), float(sol.y_events[0][0][0])
res = {}
for zt in (0.0, 0.3):
    at = 1 / (1 + zt); tt = t_of_a(at)
    di = brentq(lambda d: turn(d)[0] - tt, 1e-4, 0.2, xtol=1e-12)
    tr, Rr = turn(di)
    dlin = di * D(at) / D(ai); Dta = (at * 1.0 / Rr) ** 3
    res[zt] = dict(delta_i=di, delta_lin_at_z=dlin, delta_lin_z0=di / D(ai), Delta_ta=Dta)
    P(f"turnaround at z {zt}: delta_lin(z) {dlin:.4f} (extrapolated to z 0: {di / D(ai):.4f}); Delta_ta = rho/rho_m(z) {Dta:.3f}")
# EdS check: turnaround at a = 1 in Om = 1 (t = 2 / (3 H0)); Delta_ta = (a / R)^3
tE = 2 / (3 * H0)
diE = brentq(lambda d: turn(d, 1.0)[0] - tE, 1e-4, 0.2, xtol=1e-12); _, RE = turn(diE, 1.0); DtaE = (1.0 / RE) ** 3
okE = abs(DtaE / (3 * math.pi / 4) ** 2 - 1) <= 0.002
ok0 = abs(res[0.0]["Delta_ta"] / 11.763 - 1) <= 0.002; ok3 = abs(res[0.3]["Delta_ta"] / 8.520 - 1) <= 0.002
ka2 = okE and ok0 and ok3
P(f"KA2 ODE: EdS Delta_ta {DtaE:.4f} vs (3 pi/4)^2 {(3 * math.pi / 4) ** 2:.4f}; KD1 z 0 {res[0.0]['Delta_ta']:.4f} (CLA1 11.763); "
  f"z 0.3 {res[0.3]['Delta_ta']:.4f} (CLA1 8.520) -> {'PASS' if ka2 else 'FAIL'}")
Om556 = (0.02237 + 0.1200) / 0.6736 ** 2
def dta_ref(z):
    Omz = Om556 * (1 + z) ** 3 / (Om556 * (1 + z) ** 3 + 1 - Om556); return 5.55 + (11.81 - 5.55) * (1 - Omz) / (1 - Om556)
rho_m0 = Om * rhoc0
rho_ta_ode = {str(z): res[z]["Delta_ta"] * rho_m0 * (1 + z) ** 3 for z in (0.0, 0.3)}
P(f"rho_ta used (ODE, KD1 rho_m): z 0 {rho_ta_ode['0.0']:.3f}, z 0.3 {rho_ta_ode['0.3']:.3f} Msun/kpc^3 "
  f"(reference interpolation Delta {dta_ref(0.0):.3f} / {dta_ref(0.3):.3f})")

# ---------------- KA1: bookkeeping from the RRG1 rows
RRG = json.load(open(os.path.join(REPO, "closure_2026_11_21", "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]
FB556 = 0.02237 / (0.02237 + 0.1200); XS = 59.49
rho_m556 = 3 * (0.1 * 0.6736 * KMS) ** 2 / (8 * math.pi * G) * Om556
rta = {}; ok1 = True
for z in (0.0, 0.3):
    vals = []
    for ft in ("canonical", "alt"):
        for k in (2, 3):
            for lM in (9.4, 10.45, 10.7, 10.9):
                r = RRG[f"{ft}|z{z}|k{k}|{lM}"]; rM = r["R_k_kpc"] / r["x_k"]; Rta = r["x_ta"] * rM
                Mta = r["X_s"] * 10 ** lM / (1 - FB556)
                vals.append(Mta / (4 * math.pi / 3 * Rta ** 3))
    vals = np.array(vals); rta[z] = float(np.median(vals))
    ratio = rta[z] / (rho_m556 * (1 + z) ** 3)
    ok = abs(ratio / dta_ref(z) - 1) <= 0.005 and vals.max() / vals.min() - 1 <= 0.005
    ok1 &= ok
    P(f"KA1a rho_ta(z {z}) from RRG1 rows: {rta[z]:.3f} Msun/kpc^3 (spread {vals.max() / vals.min() - 1:.1e}); / rho_m = {ratio:.3f} vs Delta_ta {dta_ref(z):.3f}"
      f" -> {'PASS' if ok else 'FAIL'}")
XJ1 = os.path.join(REPO, "closure_2026_11_14", "XJ1_exact_junction_zero_velocity_surface")
Sr = np.array(json.load(open(os.path.join(XJ1, "shells", "xj1_shells_canonical_M10.45.json")))["series"]); o = np.argsort(Sr[:, 1])
Rf0 = float(np.interp(0.0, Sr[o, 1], Sr[o, 2]))
q2 = RRG["canonical|z0.0|k2|10.45"]["R_k_kpc"] / Rf0; q3 = RRG["canonical|z0.0|k3|10.45"]["R_k_kpc"] / Rf0
okb = abs(q2 - 0.682) <= 0.005 and abs(q3 - 0.535) <= 0.005; ok1 &= okb
P(f"KA1b R_2 / R_fold {q2:.4f} (0.682), R_3 / R_fold {q3:.4f} (0.535); R_fold(z 0) {Rf0:.2f} kpc -> {'PASS' if okb else 'FAIL'}")

json.dump(dict(cosmo=dict(h=h, Om=Om, Omd=Omd, Omb=Omb, OL=OL, ns=ns, As=As, G=G, H0=H0, rhoc0=rhoc0, sigma8=s8),
               pk=dict(k_per_Mpc=kk.tolist(), P_Mpc3=pk.tolist()), turnaround={str(z): v for z, v in res.items()},
               rho_ta=rho_ta_ode, rho_ta_ref={str(z): v for z, v in rta.items()}, FB_ref=FB556, XS=XS,
               growth=dict(a=np.geomspace(1e-3, 1, 400).tolist(), D=[D(a) for a in np.geomspace(1e-3, 1, 400)]),
               known_answers=dict(KA1=bool(ok1), KA2=bool(ka2), KA3=bool(ka3))),
          open(os.path.join(HERE, "cla3_setup.json"), "w"), indent=1)
P("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
open(os.path.join(HERE, "cla3_setup.out"), "w").write("\n".join(OUT) + "\n")
