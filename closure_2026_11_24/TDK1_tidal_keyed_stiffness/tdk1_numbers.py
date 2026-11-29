"""TDK1 numbers: T1c-T1d, T2, T3, T4, MUTATE. Usage: python3 -I -B tdk1_numbers.py OUT.json [MAIN|M1|M2|M3]
kappa = 1/2 FITTED; not theory closed. Adopts nothing. Read-only inputs: RRG1 rrg1_budget.json, QX15 qx15.json.
Deterministic; no random numbers."""
import json, math, os, sys, time
import numpy as np
from scipy import integrate, stats

T0 = time.time(); HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUTP = sys.argv[1]; MODE = sys.argv[2] if len(sys.argv) > 2 else "MAIN"
RHO = sys.argv[3] if len(sys.argv) > 3 else "FROZEN"  # FROZEN: rho_DE = 4 a0^2/(G c^2); A1: measured rho_DE = (1 - Om - Or) rho_crit of QX15 (AMENDMENTS A1)
G = 6.67430e-11; CL = 2.99792458e8; Msun = 1.98847e30; KPC = 3.0857e19; MPC = 3.0857e22; AU = 1.495978707e11
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
MU0 = 8.89e6 / MPC; MU_REQ = {"z3400": 198 / MPC, "BBN": 8.89e6 / MPC}
MU_KIDS = {"canonical": 1.00 / MPC, "alt": 0.765 / MPC}; MU_SAT = 6.22e3 / MPC
WSTAR_MULT = 100.0 if MODE == "M1" else 1.0
RR = json.load(open(os.path.join(REPO, "closure_2026_11_21", "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]
Q15 = json.load(open(os.path.join(REPO, "closure_2026_11_06", "QX15_cmb_primary_likelihood", "qx15.json")))["footings"]
LOG = []
def P(*a):
    s = " ".join(str(v) for v in a); print(s); LOG.append(s)

def rho_DE(f):
    if RHO == "A1":
        th = Q15[f]["main"]["theta"]; h = Q15[f]["main"]["h"]; rc = 3 * (100e3 / MPC) ** 2 / (8 * math.pi * G)
        return (h * h - th["omega_b"] - th["omega_d"] - 4.18e-5) * rc
    return 4 * A0[f] ** 2 / (G * CL ** 2)
def sqrtWstar(f): return 4 * math.pi * G * rho_DE(f) * math.sqrt(WSTAR_MULT)
def fq(q, n): return 1.0 / (1.0 + q ** (2 * n))
def fkey(q, n):  # the key; M3 flips it
    return 1.0 - fq(q, n) if MODE == "M3" else fq(q, n)

# ---- law S field of point baryons, in a0 and r_M units ----
def gl(x): return (1 / x ** 2 + np.sqrt(1 / x ** 4 + 4 / x ** 2)) / 2
def dgl(x, h=1e-6): return (gl(x * (1 + h)) - gl(x * (1 - h))) / (2 * x * h)
def tidal_norm(x):  # sqrt(W) in a0 / r_M units
    return math.sqrt(2 / 3) * abs(dgl(x) - gl(x) / x)
def Xlaw(x): return (math.sqrt(1 + 4 * x * x) - 1) / 2
def q_gal(f, rM, x):
    if MODE == "M2":  # closed density key: local total (law) density over rho_DE; rho = (g' + 2 g / r)/(4 pi G)
        rho = (dgl(x) + 2 * gl(x) / x) * A0[f] / rM / (4 * math.pi * G); return rho / rho_DE(f)
    return tidal_norm(x) * A0[f] / rM / sqrtWstar(f)

RES = dict(lane="TDK1", mode=MODE, rho_DE_reading=RHO, criteria_sha256=open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0], KA={}, T1={}, T2={}, T3={}, T4={})

# ---- KA3: Xlaw(x_ta) over the 24 cells ----
CELLS = [(f, z, k, lM) for f in ("canonical", "alt") for z in (0.0, 0.3) for k in (2, 3) for lM in (9.4, 10.45, 11.5)]
xta_all = [Xlaw(RR[f"{f}|z{z}|k{k}|{lM}"]["x_ta"]) for (f, z, k, lM) in CELLS]
RES["KA"]["KA3_Xlaw_xta_range"] = [min(xta_all), max(xta_all)]; P(f"KA3 Xlaw(x_ta) range {min(xta_all):.2f}-{max(xta_all):.2f} (brief 84-255)")

# ---- cosmology helpers (QX15 per footing) ----
TCMB = 2.7255; OMR_H2 = 4.18e-5; RNU = 0.405
def cosmo(f):
    th = Q15[f]["main"]["theta"]; h = Q15[f]["main"]["h"]
    om = th["omega_b"] + th["omega_d"]; rc = 3 * (100e3 / MPC) ** 2 / (8 * math.pi * G)  # kg/m^3 per h^2
    OmDE = rho_DE(f) / (rc * h * h)
    return dict(h=h, ob=th["omega_b"], od=th["omega_d"], om=om, Om=om / h ** 2, Or=OMR_H2 / h ** 2, OmDE=OmDE, As=math.exp(th["lnAs1e10"]) * 1e-10, ns=th["n_s"], rc=rc)
def Hz(C, z):
    return 100e3 / MPC * C["h"] * math.sqrt(C["Om"] * (1 + z) ** 3 + C["Or"] * (1 + z) ** 4 + C["OmDE"])
def T_EH(kh, C):  # Eisenstein-Hu 1998 no-wiggle, k in h/Mpc
    om, ob, h = C["om"], C["ob"], C["h"]; fb = ob / om; th = TCMB / 2.7
    s = 44.5 * math.log(9.83 / om) / math.sqrt(1 + 10 * ob ** 0.75)
    aG = 1 - 0.328 * math.log(431 * om) * fb + 0.38 * math.log(22.3 * om) * fb ** 2
    k = kh * h; Geff = C["Om"] * h * (aG + (1 - aG) / (1 + (0.43 * k * s) ** 4))
    q = kh * th ** 2 / Geff; L0 = np.log(2 * math.e + 1.8 * q); C0 = 14.2 + 731 / (1 + 62.5 * q)
    return L0 / (L0 + C0 * q * q)
def growth(C, z):  # D normalised to a in matter era, flat w = -1 (radiation ignored late)
    Om, OL = C["Om"], 1 - C["Om"]
    E = lambda a: math.sqrt(Om / a ** 3 + OL)
    a = 1 / (1 + z); I = integrate.quad(lambda x: 1 / (x * E(x)) ** 3, 0, a, limit=200)[0]
    return 2.5 * Om * E(a) * I
def Delta2(kh, C, z):  # dimensionless matter power
    kp = 0.05 / C["h"]  # pivot 0.05 /Mpc in h/Mpc
    k_over_H0 = kh * CL / 100e3  # k[h/Mpc] / (H0/c), H0/c = (100 km/s)/c in h/Mpc
    D = growth(C, z)
    return (4 / 25) * C["As"] * (kh / kp) ** (C["ns"] - 1) * k_over_H0 ** 4 * T_EH(kh, C) ** 2 * (D / C["Om"]) ** 2
def sigma_R(C, z, R=None, kmax=None):
    def integrand(lnk):
        kh = math.exp(lnk); W = 1.0
        if R is not None:
            x = kh * R; W = 3 * (math.sin(x) - x * math.cos(x)) / x ** 3
        return Delta2(kh, C, z) * W * W
    hi = math.log(kmax) if kmax else math.log(50 / R)
    return math.sqrt(integrate.quad(integrand, math.log(1e-5), hi, limit=400)[0])

CHI01 = math.sqrt(stats.chi2.ppf(0.01, 5) / 5)
RES["KA"]["chi5_q01_over_qrms"] = CHI01

for f in ("canonical", "alt"):
    C = cosmo(f); RES["KA"][f] = dict(Omega_DE=C["OmDE"], h=C["h"], rho_DE=rho_DE(f))
    s8 = sigma_R(C, 0.0, R=8.0); RES["KA"][f]["sigma8"] = s8
    P(f"[{f}] KA4 Omega_DE {C['OmDE']:.4f} (h {C['h']:.4f}); KA5 sigma8 {s8:.4f}; rho_DE {rho_DE(f):.4e} kg/m^3; sqrt(W*) {sqrtWstar(f):.4e} s^-2")
    # KA6 closed-form RD limit
    Phi_rd = lambda y: 3 * (math.sin(y) - y * math.cos(y)) / y ** 3
    RES["KA"][f]["KA6_Phi_y1e-4"] = Phi_rd(1e-3)
    # ---------------- T2 ----------------
    Pz = math.sqrt(C["As"]); Phip = 10 / (15 + 4 * RNU)
    t2 = {}
    for name, zz, a_tau_fac in (("BBN", 4.3e8, 1.0), ("z3400", 3400.0, 2.0), ("z1100", 1100.0, 2.0)):
        H = Hz(C, zz); rho_tot = 3 * H * H / (8 * math.pi * G)
        aT = a_tau_fac / H  # a*tau: 1/H in RD (BBN), 2/H used at 3400 / 1100 as a lower bound (MD value)
        def I_of(ymax):
            # <W> = (2/3) Int dln k (k/a)^4 Phi^2 Delta_zeta^2 ; k/a = (k tau)/(a tau); Phi = Phip * zeta-amplitude * Phi_rd(k tau / sqrt3)
            fn = lambda lx: (math.exp(lx)) ** 4 * Phi_rd(math.exp(lx) / math.sqrt(3)) ** 2
            # oscillatory tail: integrate piecewise
            edges = np.linspace(math.log(1e-4), math.log(ymax), 4000)
            return sum(integrate.quad(fn, edges[i], edges[i + 1])[0] for i in range(len(edges) - 1))
        out = {}
        for lab, ymax in (("horizon_ktau_le_pi", math.pi), ("ktau_le_1e3", 1e3)):
            Wm = (2 / 3) * (Phip * Pz) ** 2 * I_of(ymax) / aT ** 4
            qrms = math.sqrt(Wm) / sqrtWstar(f) if MODE != "M2" else rho_tot / rho_DE(f)
            out[lab] = dict(q_rms=qrms, q01=qrms * CHI01 if MODE != "M2" else qrms)
        out["rho_tot_over_rhoDE"] = rho_tot / rho_DE(f); t2[name] = out
        P(f"[{f}] T2 {name}: rho_tot/rho_DE {rho_tot / rho_DE(f):.3e}; q_rms (k tau<=pi) {out['horizon_ktau_le_pi']['q_rms']:.3e}, q01 {out['horizon_ktau_le_pi']['q01']:.3e}; q_rms (k tau<=1e3) {out['ktau_le_1e3']['q_rms']:.3e}")
    for name, zz, kmax in (("z47_seed", 47.0, 1.0), ("z2.5_forest", 2.5, 2 * math.pi / 0.42), ("z0_linear", 0.0, 1.0)):
        rhom = C["Om"] * C["rc"] * C["h"] ** 2 * (1 + zz) ** 3; sd = sigma_R(C, zz, kmax=kmax)
        qrms = math.sqrt(2 / 3) * 4 * math.pi * G * rhom * sd / sqrtWstar(f) if MODE != "M2" else rhom / rho_DE(f)
        t2[name] = dict(sigma_delta=sd, rho_m_over_rhoDE=rhom / rho_DE(f), q_rms=qrms, q01=qrms * CHI01 if MODE != "M2" else qrms)
        P(f"[{f}] T2 {name}: sigma_delta(k<{kmax:.2f} h/Mpc) {sd:.3f}; rho_m/rho_DE {rhom / rho_DE(f):.3e}; q_rms {qrms:.3e}; q01 {t2[name]['q01']:.3e}")
    RES["T2"][f] = t2
    # ---------------- T3 / T4 per cell ----------------
    cells = {}
    for (ff, z, k, lM) in CELLS:
        if ff != f: continue
        r = RR[f"{f}|z{z}|k{k}|{lM}"]; rM = r["R_k_kpc"] / r["x_k"] * KPC; xk, xta, Xs = r["x_k"], r["x_ta"], r["X_s"]
        # r_W: q(x) = 1, q decreasing in x (bisection on log x)
        lo, hi = math.log(1e-3), math.log(1e7)
        def qx(x): return q_gal(f, rM, x)
        for _ in range(200):
            mid = (lo + hi) / 2
            if qx(math.exp(mid)) > 1: lo = mid
            else: hi = mid
        xW = math.exp((lo + hi) / 2)
        pts = {}
        for lab, xx in (("R_k", xk), ("100kpc", 100 * KPC / rM), ("300kpc", 300 * KPC / rM), ("r_ta", xta)):
            qq = qx(xx); mu1 = MU0 * math.sqrt(fkey(qq, 1)) * MPC
            nmin = None
            for n in range(1, 21):
                if MU0 * math.sqrt(fkey(qq, n)) <= MU_KIDS[f]: nmin = n; break
            pts[lab] = dict(x=xx, q=qq, mu_K_n1_perMpc=mu1, n_min_KiDS=nmin)
        Creq_ta = Xlaw(min(xW, xta)); CW = Xlaw(xW)
        # static P ratio at r_W vs R_k (HRE1 (c)): P ~ g/(1+g) in a0 units
        Pr = (gl(xW) / (1 + gl(xW))) / (gl(xk) / (1 + gl(xk)))
        key = f"z{z}|k{k}|{lM}"
        cells[key] = dict(logMb=lM, z=z, k=k, r_M_kpc=rM / KPC, x_k=xk, x_ta=xta, x_W=xW, r_W_kpc=xW * rM / KPC, R_k_kpc=xk * rM / KPC, r_ta_kpc=xta * rM / KPC,
                          rW_over_Rk=xW / xk, rW_over_rta=xW / xta, points=pts, C_req_to_min_rW_rta=Creq_ta, C_req_to_rW=CW, X_s=Xs, C_R_k_supply=r["C_R_k"],
                          demand_R_k=r["demand"], P_rW_over_P_Rk=Pr, supply_fails=bool(Creq_ta > Xs))
        P(f"[{f}] {key}: r_M {rM / KPC:.2f} kpc; x_W {xW:.1f} (r_W {xW * rM / MPC:.3f} Mpc); r_W/R_k {xW / xk:.2f}; r_W/r_ta {xW / xta:.3f}; "
          f"q(R_k) {pts['R_k']['q']:.3e} q(100) {pts['100kpc']['q']:.3e} q(300) {pts['300kpc']['q']:.3e}; mu_K(300,n=1) {pts['300kpc']['mu_K_n1_perMpc']:.3e}/Mpc n_min {pts['300kpc']['n_min_KiDS']}; "
          f"C_req(<min(r_W,r_ta)) {Creq_ta:.1f} C(<r_W) {CW:.1f} vs X_s {Xs:.2f}; P(r_W)/P(R_k) {Pr:.3e}")
    RES["T3"][f] = cells
    # ---------------- window test (T2) ----------------
    qlaw = [c["points"][lab]["q"] for c in cells.values() for lab in ("R_k", "100kpc", "300kpc")]
    qlaw_min, qlaw_max = min(qlaw), max(qlaw)
    win = {}
    for ep in ("z3400", "BBN"):
        q01 = t2[ep]["horizon_ktau_le_pi"]["q01"]
        win[ep] = dict(q01_lower_bound=q01, qlaw_min=qlaw_min, qlaw_max=qlaw_max, gap_dex=math.log10(q01 / qlaw_min), gap_dex_generous=math.log10(q01 / qlaw_max))
        if MODE == "M3":  # flipped key: stiff where q large; need q_stiff > q_law -> always met early; the galaxy side is screened instead
            win[ep]["note"] = "flipped key: window condition reverses (q_stiff > q_law)"
        P(f"[{f}] WINDOW {ep}: q01 (lower bound) {q01:.3e} vs law-on min q {qlaw_min:.3e} (max {qlaw_max:.3e}): gap {win[ep]['gap_dex']:+.2f} dex (generous {win[ep]['gap_dex_generous']:+.2f})")
    RES["T2"][f + "_window"] = win
    # ---------------- T1c / T1d ----------------
    rd = C["od"] * C["rc"]  # cold component density today
    ell = math.sqrt(2) * (rd / rho_DE(f)) / MU0 * (1 / math.sqrt(WSTAR_MULT))
    kL = 2 * math.pi * 100 / CL; dcT = ell ** 2 * kL ** 2 / 2
    hddot = (2 * math.pi * 100) ** 2 * 1e-22; qGW = (hddot / math.sqrt(2)) / sqrtWstar(f) * math.sqrt(1)  # sqrt(W) = |hddot|/sqrt2
    GMs = 1.32712440018e20
    qS1 = math.sqrt(6) * GMs / AU ** 3 / sqrtWstar(f); qS958 = math.sqrt(6) * GMs / (9.58 * AU) ** 3 / sqrtWstar(f)
    rMmw = math.sqrt(G * 6e10 * Msun / A0[f]); qMW = q_gal(f, rMmw, 8.2 * KPC / rMmw)
    mu958 = [MU0 * math.sqrt(fkey(min(qS958, 1e300), n)) * MPC for n in (1, 2, 3)]
    RES["T1"][f] = dict(ell_m=ell, ell_pc=ell / (KPC / 1e3), cT_minus_1_linear_100Hz=dcT, ghost_omega_C=CL / ell, unstable_k_C_above=1 / (2 * ell),
                        q_GW_observer=qGW, q_sun_1AU=qS1, q_sun_958AU=qS958, q_MW_tide_at_sun=qMW, mu_K_958AU_perMpc_n123=mu958, Saturn_line=6.22e3)
    P(f"[{f}] T1: ell = sqrt2 (rho_d/rho_DE)/mu_0 = {ell:.3e} m = {ell / (KPC / 1e3):.4f} pc; linear |c_T-1| at 100 Hz {dcT:.3e} (line 1e-15); "
      f"(C) ghost omega {CL / ell:.3e} s^-1, complex omega for k > {1 / (2 * ell):.3e} m^-1; q_GW (h 1e-22, 100 Hz) {qGW:.3e}; "
      f"q_sun 1 AU {qS1:.3e}, 9.58 AU {qS958:.3e}; MW tide at Sun q {qMW:.3e}; mu_K at 9.58 AU (n=1,2,3) {mu958} per Mpc vs 6.22e3")

RES["seconds"] = round(time.time() - T0, 2); RES["log"] = LOG
json.dump(RES, open(OUTP, "w"), indent=1); print("seconds", RES["seconds"])
