"""HSD2 shared library (FROZEN_CRITERIA.md, sealed in SEAL.md).
kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.
Primordial one-zone collapse (H, H+, e, H-, H2, H2+) with a constant heating per H, halo properties on form B's own
background via QSG2's library (read only), settling-energy accounting. cgs units in the chemistry. Paths relative."""
import os, sys, math, json, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
REPO = Path(__file__).resolve().parents[2]
PARTS = HERE / "parts"; PARTS.mkdir(exist_ok=True)
sys.path.insert(0, str(REPO / "closure_2026_11_19" / "QSG2_form_b_seed_timing"))
import qsg2_lib as Q  # noqa: E402  (read only; cached CAMB spectra; it imports a0kit)
A0 = Q.A0
NOTE = "kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate."
LIT = json.load(open(HERE / "lit.json"))

# ------------------------------------------------------------------ constants (cgs unless noted)
KB = 1.380649e-16; MH = 1.6735575e-24; MP = 1.67262192e-24; G = 6.67430e-8; C = 2.99792458e10
ME = 9.1093837e-28; SIGT = 6.6524587e-25; ARAD = 7.5657e-15; EV = 1.602176634e-12
MSUN = 1.98847e33; YR = 3.15576e7; MPC = 3.0856775814913673e24; KEV = 1e3 * EV
X_H = 0.7547; Y_HE = 0.0813; MU_N = 1.22; MU_I = 0.6
TCMB0 = 2.7255
C_COMP = 4 * SIGT * ARAD * TCMB0 ** 4 * KB / (ME * C)          # erg s^-1 K^-1 per electron, x (1+z)^4
T_FLOOR = 8000.0; N_END = 1e4
XE0 = 2e-4; XH20 = 2e-6
C_NFW = 4.0
DEEP = 2 * C_NFW / (math.log(1 + C_NFW) - C_NFW / (1 + C_NFW)) / 1.5   # e_deep / e_E1 = 6.589
E_H2_DISS = 4.48 * EV
MGRID = [1e7, 10 ** 7.5, 1e8, 10 ** 8.5, 1e9]
ZGRID = [10.0, 12.5, 15.0, 17.5, 20.0, 25.0]
FOOTS = ("canonical", "alt")


# ------------------------------------------------------------------ halo properties (form B's own background)
class Cos:
    def __init__(self, name):
        c = Q.cosmo(name); s = Q.camb_spectra(name)
        self.name = name; self.h = c["h"]; self.ob = c["ob"]; self.oc = c["oc"]
        self.Rc = c["oc"] / c["ob"]; self.fb = c["ob"] / (c["ob"] + c["oc"])
        self.Om = float(s["omega_m_tot"]); self.OL = float(s["OL"]); self.spec = s

    def rho_crit(self, z):                                   # g cm^-3
        H = 100e5 * self.h / MPC * math.sqrt(self.Om * (1 + z) ** 3 + self.OL)
        return 3 * H * H / (8 * math.pi * G)

    def halo(self, M, z):
        Omz, Dc = Q.tvir_coef(z, self.Om, self.OL)
        Tv = Q.T_vir(M, z, self.h, self.Om, self.OL)
        rho_v = Dc * self.rho_crit(z)
        rv = (3 * M * MSUN / (4 * math.pi * rho_v)) ** (1 / 3)
        Vv2 = G * M * MSUN / rv
        sig2 = KB * Tv / (MU_N * MP)                          # = V_vir^2 / 2 (QSG2 definition)
        t_set = math.sqrt(3 * math.pi / (32 * G * rho_v))
        nH0 = X_H * self.fb * rho_v / MH
        rho_c = (1 - self.fb) * rho_v
        Mb = self.fb * M * MSUN
        a0 = {k: A0[k] * 100.0 for k in A0}                   # m/s^2 -> cm/s^2
        sig_law2 = {k: 0.5 * math.sqrt(G * Mb * a0[k]) for k in a0}
        Vflat = {k: (G * Mb * a0[k]) ** 0.25 for k in a0}
        e1 = 1.5 * sig2                                       # E1, per unit cold mass
        P1 = self.Rc * e1 * (MH / X_H) / t_set                # erg/s per H at eps 1
        return dict(M=M, z=z, Tvir=Tv, rho_v=rho_v, rvir=rv, Vvir2=Vv2, sig2=sig2, t_set=t_set, nH0=nH0, rho_c=rho_c,
                    Mb=Mb, sig_law2=sig_law2, Vflat=Vflat, e1=e1, P1=P1, atomic=Tv >= 1e4)


# ------------------------------------------------------------------ rates (cm^3 s^-1) and cooling (erg cm^3 s^-1)
def _lnte(T):
    return math.log(max(T, 1.0) / 11604.518)


def rates(T, n, k4=1.3e-9):
    sq = math.sqrt(T); f5 = 1 + math.sqrt(T / 1e5); lte = _lnte(T); Te = T / 11604.518
    k1 = 5.85e-11 * sq * math.exp(-157809.1 / T) / f5
    lam = 2 * 157807.0 / T
    k2 = 2.753e-14 * lam ** 1.5 / (1 + (lam / 2.740) ** 0.407) ** 2.242
    k3 = 1.4e-18 * T ** 0.928 * math.exp(-T / 16200.0)
    k5 = max(5.7e-6 / sq + 6.3e-8 - 9.2e-11 * sq + 4.4e-13 * T, 0.0)
    c6 = [-18.01849334, 2.3608522, -0.28274430, 1.62331664e-2, -3.36501203e-2, 1.17832978e-2, -1.65619470e-3,
          1.06827520e-4, -2.63128581e-6]
    k6 = math.exp(sum(c * lte ** i for i, c in enumerate(c6)))
    if Te <= 0.1:
        k7 = 2.5634e-9 * Te ** 1.78186
    else:
        c7 = [-20.372609, 1.13944933, -0.14210135, 8.4644554e-3, -1.4327641e-3, 2.0122503e-4, 8.6639632e-5,
              -2.5850097e-5, 2.4555012e-6, -8.0683825e-8]
        k7 = math.exp(sum(c * lte ** i for i, c in enumerate(c7)))
    if T <= 6700:
        k8 = 1.85e-23 * T ** 1.8
    else:
        r = T / 56200.0; k8 = 5.81e-16 * r ** (-0.6657 * math.log10(r))
    k9 = 6.4e-10
    kdr = 2e-7 / sq
    if T >= 3000:
        c10 = [-24.24914687, 3.40082444, -3.89800396, 2.04558782, -0.541618285, 8.41077503e-2, -7.87902615e-3,
               4.13839842e-4, -9.36345888e-6]
        k10 = math.exp(sum(c * lte ** i for i, c in enumerate(c10)))
    else:
        k10 = 0.0
    k11 = 5.6e-11 * sq * math.exp(-102124.0 / T)
    lT4 = math.log10(T / 1e4)
    ncr = 10 ** (3.0 - 0.416 * lT4 - 0.327 * lT4 ** 2)
    lkl = math.log(6.67e-12) + 0.5 * math.log(T) - (1 + 63593.0 / T); lkh = math.log(3.52e-9) - 43900.0 / T  # logs: no underflow
    w = (n / ncr) / (1 + n / ncr)
    k12 = math.exp(w * lkh + (1 - w) * lkl)
    return k1, k2, k3, k4, k5, k6, k7, k8, k9, kdr, k10, k11, k12


def lam_h2_low(T):
    L = math.log10(min(max(T, 10.0), 1e4))
    return 10 ** (-103.0 + 97.59 * L - 48.05 * L ** 2 + 10.80 * L ** 3 - 0.9032 * L ** 4)


def lam_h2_lte(T):
    T3 = T / 1e3
    rot = 9.5e-22 * T3 ** 3.76 / (1 + 0.12 * T3 ** 2.1) * math.exp(-(0.13 / T3) ** 3) + 3e-24 * math.exp(-0.51 / T3)
    vib = 6.7e-19 * math.exp(-5.86 / T3) + 1.6e-18 * math.exp(-11.7 / T3)
    return rot + vib


def cool_atomic(T, n, xe, xH0, z):
    """erg cm^-3 s^-1: Lyman alpha, collisional ionisation, recombination, bremsstrahlung, Compton."""
    ne = xe * n; nH0 = xH0 * n; nHp = xe * n; sq = math.sqrt(T); f5 = 1 + math.sqrt(T / 1e5)
    lya = 7.5e-19 * math.exp(-118348.0 / T) / f5 * ne * nH0
    ion = 1.27e-21 * sq * math.exp(-157809.1 / T) / f5 * ne * nH0
    rec = 8.70e-27 * sq * (T / 1e3) ** -0.2 / (1 + (T / 1e6) ** 0.7) * ne * nHp
    brm = 1.42e-27 * 1.3 * sq * ne * nHp
    cmp = C_COMP * (1 + z) ** 4 * (T - TCMB0 * (1 + z)) * ne
    return lya + ion + rec + brm + cmp


def cool_h2(T, n, xH0, xH2):
    nH2 = xH2 * n; nH0 = xH0 * n
    lte = lam_h2_lte(T); low = lam_h2_low(T)
    return nH2 * lte / (1 + lte / max(nH0 * low, 1e-300))


# ------------------------------------------------------------------ one-zone collapse
def _chem(T, n, xe, xH2, k4, kLW):
    k1, k2, k3, k4, k5, k6, k7, k8, k9, kdr, k10, k11, k12 = rates(T, n, k4)
    xH0 = max(1 - xe - 2 * xH2, 1e-12)
    xHm = k3 * xH0 * xe / (k4 * xH0 + (k5 + k6) * xe + k7 * xH0 + 1e-300)
    xH2p = (k8 * xH0 * xe + k10 * xH2 * xe) / (k9 * xH0 + kdr * xe + 1e-300)
    dxe = (k1 * xe * xH0 - k2 * xe * xe - k5 * xHm * xe) * n
    form = (k4 * xHm * xH0 + k9 * xH2p * xH0) * n
    dest_coll = (k12 * xH0 + k11 * xe) * n
    dxH2 = form - (k10 * xe * n + dest_coll + kLW) * xH2
    return dxe, dxH2, xH0, dest_coll


class Halo1Z:
    def __init__(self, hp, k4=1.3e-9, kLW=0.0, gas_only=False, xe0=XE0, xH20=XH20):
        self.hp = hp; self.k4 = k4; self.kLW = kLW; self.rho_c = 0.0 if gas_only else hp["rho_c"]
        self.z = hp["z"]; self.xe0 = xe0; self.xH20 = xH20

    def tff(self, n):
        rho = n * MH / X_H + self.rho_c
        return math.sqrt(3 * math.pi / (32 * G * rho))

    def rhs(self, t, y, A):
        lnn, T, xe, xH2 = y
        n = math.exp(lnn); T = max(T, 2.0); xe = min(max(xe, 1e-14), 1.0); xH2 = min(max(xH2, 0.0), 0.5)
        dlnn = 1.0 / self.tff(n)
        dxe, dxH2, xH0, dcoll = _chem(T, n, xe, xH2, self.k4, self.kLW)
        Lam = cool_atomic(T, n, xe, xH0, self.z) + cool_h2(T, n, xH0, xH2) + E_H2_DISS * dcoll * xH2 * n
        ntot = n * (1 + Y_HE + xe - xH2)
        dT = (2 / 3) * T * dlnn + (2 / 3) * (A * n - Lam) / (ntot * KB)
        return [dlnn, dT, dxe, dxH2]

    def run(self, A, T_floor=T_FLOOR, n_end=N_END, stop_on_floor=True):
        y0 = [math.log(self.hp["nH0"]), self.hp["Tvir"], self.xe0, self.xH20]
        ev_end = lambda t, y, A: y[0] - math.log(n_end); ev_end.terminal = True; ev_end.direction = 1
        ev_fl = lambda t, y, A: y[1] - T_floor; ev_fl.terminal = stop_on_floor; ev_fl.direction = -1
        tmax = 50 * self.tff(self.hp["nH0"])
        s = solve_ivp(self.rhs, (0, tmax), y0, args=(A,), method="BDF", rtol=1e-6, atol=[1e-8, 1e-3, 1e-14, 1e-14],
                      events=[ev_end, ev_fl], dense_output=False)
        reached = len(s.t_events[0]) > 0
        floor_hit = len(s.t_events[1]) > 0
        return dict(ok=reached and not floor_hit, reached=reached, floor_hit=floor_hit, Tmin=float(np.min(s.y[1])),
                    t=s.t, y=s.y, status=s.status)

    def A_min(self, T_floor=T_FLOOR, n_end=N_END, lo=-34.0, hi=-14.0, tol=math.log10(1.01)):
        """smallest constant heating per H (erg/s) holding T >= T_floor to n_end; log bisection."""
        if self.run(10 ** lo, T_floor, n_end)["ok"]:
            return 10 ** lo, 0
        if not self.run(10 ** hi, T_floor, n_end)["ok"]:
            return None, 0
        it = 0
        while hi - lo > tol:
            mid = 0.5 * (lo + hi); it += 1
            if self.run(10 ** mid, T_floor, n_end)["ok"]: hi = mid
            else: lo = mid
        return 10 ** hi, it

    def E_need(self, T_floor=T_FLOOR, n_end=N_END):
        """free fall until T reaches T_floor, then T held at T_floor; heat per H (erg) needed, compression credited."""
        r = self.run(0.0, T_floor, n_end, stop_on_floor=True)
        lnn, T, xe, xH2 = r["y"][:, -1]; t0 = r["t"][-1]
        if r["reached"] and not r["floor_hit"]:
            return 0.0, dict(t_floor=None, Gmax=0.0, t_iso=0.0)
        Tf = T_floor
        def rhs(t, y):
            lnn, xe, xH2, E = y
            n = math.exp(lnn); xe = min(max(xe, 1e-14), 1.0); xH2 = min(max(xH2, 0.0), 0.5)
            dlnn = 1.0 / self.tff(n)
            dxe, dxH2, xH0, dcoll = _chem(Tf, n, xe, xH2, self.k4, self.kLW)
            Lam = cool_atomic(Tf, n, xe, xH0, self.z) + cool_h2(Tf, n, xH0, xH2) + E_H2_DISS * dcoll * xH2 * n
            ntot = n * (1 + Y_HE + xe - xH2)
            G_req = max(0.0, (Lam - ntot * KB * Tf * dlnn) / n)
            return [dlnn, dxe, dxH2, G_req]
        ev = lambda t, y: y[0] - math.log(n_end); ev.terminal = True; ev.direction = 1
        s = solve_ivp(rhs, (t0, t0 + 50 * self.tff(math.exp(lnn))), [lnn, xe, xH2, 0.0], method="BDF", rtol=1e-6,
                      atol=[1e-8, 1e-14, 1e-14, 1e-30], events=[ev])
        Gs = [rhs(tt, yy)[3] for tt, yy in zip(s.t[::max(1, len(s.t) // 200)], s.y.T[::max(1, len(s.t) // 200)])]
        return float(s.y[3, -1]), dict(t_floor=float(t0), Gmax=float(max(Gs)), t_iso=float(s.t[-1] - t0))


def eps_unbind(hp, P1):
    """[max atomic+Compton cooling per H at nH0 over T in [8000, Tvir] (CIE x_e) + e_bind / t_set] / P1."""
    n = hp["nH0"]; Tv = hp["Tvir"]; z = hp["z"]
    if Tv <= T_FLOOR:
        Lmax = 0.0
    else:
        Ls = []
        for T in np.geomspace(T_FLOOR, Tv, 200):
            k = rates(T, n); xe = k[0] / (k[0] + k[1]); Ls.append(cool_atomic(T, n, xe, 1 - xe, z) / n)
        Lmax = max(Ls)
    e_bind = 1.5 * KB * Tv * (1 + Y_HE)
    return (Lmax + e_bind / hp["t_set"]) / P1, Lmax, e_bind


class Log:
    def __init__(self, path):
        self.f = open(path, "w"); self.t0 = time.time()
    def __call__(self, *a):
        s = " ".join(str(x) for x in a); print(s, flush=True); self.f.write(s + "\n"); self.f.flush()
    def close(self):
        self(f"wall time {time.time() - self.t0:.1f} s"); self.f.close()
