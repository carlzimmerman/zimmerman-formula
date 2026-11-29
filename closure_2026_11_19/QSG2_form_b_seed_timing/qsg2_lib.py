"""QSG2 shared library (FROZEN_CRITERIA.md, sealed in SEAL.md). kappa = 1/2 FITTED; not theory closed. Adopts nothing.
Cosmologies, CAMB spectra, the two-fluid cut-ratio ODE (POLY / TPA1 / TPA1-all), Sheth-Tormen abundance, T_vir
thresholds, first-halo timing, Eddington growth. Paths are relative to this file; nothing is downloaded."""
import os, sys, json, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
REPO = Path(__file__).resolve().parents[2]
PARTS = HERE / "parts"; PARTS.mkdir(exist_ok=True)
sys.path.insert(0, str(REPO / "a0kit")); import a0kit  # noqa: E402  (read only)
A0 = a0kit.footings()
NOTE = "kappa = 1/2 FITTED; not theory closed. Adopts nothing."

# ---------------------------------------------------------------- constants (SI)
G = 6.67430e-11; C = 299792458.0; MPC = 3.0856775814913673e22; MSUN = 1.98847e30; MYR = 3.15576e13
MP = 1.67262192e-27; KB = 1.380649e-23; SIGT = 6.6524587e-29; TCMB = 2.7255
T_SAL = SIGT * C / (4 * math.pi * G * MP) / MYR          # Myr
EPS = 0.1; T_E = T_SAL * EPS / (1 - EPS)                 # Salpeter e-fold time, Myr
RHO_CRIT_H2 = 2.77536627e11                                # Msun / Mpc^3 per h^2
OMR_H2 = 2.4728e-5 * (1 + 3.046 * 7 / 8 * (4 / 11) ** (4 / 3))   # F1A's photons + massless nu
Z_OBS = 7.0451; TARGETS = (6.9, 7.3, 7.7); HEADLINE = 7.3; NLRD = (1e-5, 1e-4); DUTIES = (1.0, 0.5)
MU_GRID = [10 ** (2 + 0.25 * i) for i in range(25)]
LINES = {"cold_by_z3400": 198.25, "cmb_lensing_jeans": 2.512e4, "bbn": 8.9e6}
Z_NODES = [0.0] + list(np.arange(6.0, 40.5, 1.0)) + list(np.arange(42.0, 80.5, 2.0))
K_ODE = np.logspace(-3, math.log10(4000.0), 80)
LNK = np.linspace(math.log(1e-4), math.log(4000.0), 2400); KK = np.exp(LNK)
LNM = np.linspace(math.log(1e3), math.log(1e14), 300); MM = np.exp(LNM)
Z_FINE = np.round(np.arange(80.0, 5.995, -0.01), 2)
ST_A, ST_Q, ST_P, DELTA_C = 0.3222, 0.707, 0.3, 1.68647
SHARPK_C = 2.5; MU_GAS = 1.22


def cosmo(name):
    """name: 'canonical' / 'alt' (F1A cold reference) or 'lcdm' (Planck 2018 TT,TE,EE+lowE+lensing best fit)."""
    if name in ("canonical", "alt"):
        p = json.load(open(REPO / "closure_2026_11_07" / "F1A_primary_cmb_audit" / "parts" / f"fit_B2_{name}_cold.json"))["pars"]
        return dict(name=name, h=p["h"], ob=p["ob"], oc=p["oc"], As=math.exp(p["lnA"]) * 1e-10, ns=p["ns"], tau=p["tau"],
                    mnu=0.0, nmass=0)
    if name == "lcdm":
        return dict(name="lcdm", h=0.6732, ob=0.022383, oc=0.12011, As=math.exp(3.0448) * 1e-10, ns=0.96605, tau=0.0543,
                    mnu=0.06, nmass=1)
    raise ValueError(name)


def camb_spectra(name, kmax=4000.0, cache=True):
    """CAMB linear P_cb(k, z) on Z_NODES (k in 1/Mpc, P in Mpc^3) and t(z) (Myr) on the same background."""
    f = PARTS / f"camb_{name}_k{int(kmax)}.npz"
    if cache and f.exists():
        d = np.load(f); return {k: d[k] for k in d.files}
    import camb
    c = cosmo(name)
    p = camb.CAMBparams()
    p.set_cosmology(H0=100 * c["h"], ombh2=c["ob"], omch2=c["oc"], tau=c["tau"], mnu=c["mnu"],
                    num_massive_neutrinos=c["nmass"], nnu=3.046, TCMB=TCMB)
    p.InitPower.set_params(As=c["As"], ns=c["ns"])
    p.set_matter_power(redshifts=list(Z_NODES), kmax=kmax, k_per_logint=10, nonlinear=False)
    p.WantCls = False
    r = camb.get_results(p)
    k, z, P = r.get_linear_matter_power_spectrum("delta_nonu", "delta_nonu", hubble_units=False, k_hunit=False)
    zt = np.r_[np.arange(5.0, 7.0, 0.25), np.arange(7.0, 100.0, 0.5)]
    tt = np.array([r.physical_time(float(zz)) for zz in zt]) * 1e3
    out = dict(k=k, z=np.array(z), P=P, zt=zt, tt=tt, t_obs=np.array(r.physical_time(Z_OBS) * 1e3),
               sigma8=np.array(r.get_sigma8_0()), omega_cb=np.array(c["ob"] + c["oc"]),
               omega_m_tot=np.array((c["ob"] + c["oc"] + c["mnu"] / 93.14) / c["h"] ** 2), OL=np.array(r.omega_de))
    if cache: np.savez(f, **out)
    return out


def t_of_z(spec, z):
    cs = CubicSpline(np.log1p(spec["zt"]), np.log(spec["tt"]))
    return np.exp(cs(np.log1p(np.asarray(z, float))))

# ---------------------------------------------------------------- the cut-ratio ODE
class BG:
    def __init__(self, name):
        c = cosmo(name); h = c["h"]
        self.Oc = c["oc"] / h ** 2; self.Ob = c["ob"] / h ** 2; self.Or = OMR_H2 / h ** 2
        self.OL = 1 - self.Oc - self.Ob - self.Or; self.Om = self.Oc + self.Ob
        self.H0c = h / 2997.92458                                # H0/c in 1/Mpc
        self.fc = self.Oc / self.Om; self.fb = self.Ob / self.Om
        self.xd = math.log(1 / 1061.0)

    def E2(self, a): return self.Or / a ** 4 + self.Om / a ** 3 + self.OL
    def aH(self, a): return a * self.H0c * math.sqrt(self.E2(a))
    def a_entry(self, k):
        if self.aH(1.0) >= k: return 1.0                          # not inside the horizon by today
        return math.exp(brentq(lambda x: math.log(self.aH(math.exp(x)) / k), -40.0, 0.0))


def Tgas(a):
    z1 = 1 / a
    return TCMB * z1 / math.sqrt(1 + (151.0 / z1) ** 2)


CB2_PER_T = (5 / 3) * KB / (MU_GAS * MP) / C ** 2               # (c_b/c)^2 per kelvin


def _rhs(x, y, k, mu, br, bg, after_drag):
    a = math.exp(x); E2 = bg.E2(a)
    A = 2 + (-4 * bg.Or / a ** 4 - 3 * bg.Om / a ** 3) / (2 * E2)
    Oca = bg.Oc / a ** 3 / E2; Oba = bg.Ob / a ** 3 / E2
    aH = a * bg.H0c * math.sqrt(E2)
    dc, dcp, db, dbp = y
    X = 1.0
    if br == "ref":
        selfc = 1.5 * Oca * dc
    else:
        q2 = (k / (mu * a)) ** 2
        if br == "poly":
            selfc = (1.5 * Oca - min(1.5 * Oca * q2, (k / aH) ** 2)) * dc
        else:
            S = 1.0 / (1.0 + q2); selfc = 1.5 * Oca * S * dc
            if br == "tpa1all": X = S
    ddc = -A * dcp + selfc + 1.5 * Oba * db
    if after_drag:
        ddb = -A * dbp + 1.5 * (Oca * X * dc + Oba * db) - (k ** 2 * CB2_PER_T * Tgas(a) / aH ** 2) * db
    else:
        ddb = 0.0; dbp = 0.0
    return [dcp, ddc, dbp, ddb]


OM_TH = 25.0


def _omega_poly(x, k, mu, bg):
    a = np.exp(x); E2 = bg.Or / a ** 4 + bg.Om / a ** 3 + bg.OL
    Oca = bg.Oc / a ** 3 / E2; aH = a * bg.H0c * np.sqrt(E2)
    w2 = np.minimum(1.5 * Oca * (k / (mu * a)) ** 2, (k / aH) ** 2) - 1.5 * Oca
    return np.sqrt(np.clip(w2, 0, None)), 2 + (-4 * bg.Or / a ** 4 - 3 * bg.Om / a ** 3) / (2 * E2)


def mode_dm(k, mu, br, bg, x_out):
    """rms delta_m(x_out) for one k (start delta_c = 0, delta_c' = 1 at a_H/0.594). NaN where the mode has not entered."""
    x_out = np.asarray(x_out, float); out = np.full(len(x_out), np.nan)
    xi = math.log(bg.a_entry(k) / 0.594); xe = float(x_out.max())
    if xi >= xe: return out
    # segments
    if br == "poly":
        xf = np.linspace(xi, xe, 4000); Om, Af = _omega_poly(xf, k, mu, bg); w = Om > OM_TH
        cuts = list(np.where(np.diff(w.astype(int)) != 0)[0])
        bnds = [xi] + [0.5 * (xf[i] + xf[i + 1]) for i in cuts] + [xe]
        kinds = []
        for j in range(len(bnds) - 1):
            mid = 0.5 * (bnds[j] + bnds[j + 1]); kinds.append("wkb" if np.interp(mid, xf, Om) > OM_TH else "num")
    else:
        bnds = [xi, xe]; kinds = ["num"]
    segs = []
    for j, kind in enumerate(kinds):
        a_, b_ = bnds[j], bnds[j + 1]
        if kind == "num" and a_ < bg.xd < b_:
            segs += [(a_, bg.xd, "num"), (bg.xd, b_, "num")]
        else:
            segs.append((a_, b_, kind))
    states = [np.array([0.0, 1.0, 0.0, 0.0])]
    for (a_, b_, kind) in segs:
        sel = np.where((x_out > a_ - 1e-12) & (x_out <= b_ + 1e-12))[0]
        if kind == "num":
            after = a_ >= bg.xd - 1e-12
            te = np.unique(np.r_[x_out[sel], b_]); te = te[(te >= a_) & (te <= b_)]
            new, vals = [], []
            for s in states:
                sol = solve_ivp(_rhs, (a_, b_), s, t_eval=te, args=(k, mu, br, bg, after), method="LSODA",
                                rtol=1e-7, atol=1e-12)
                if not sol.success: raise RuntimeError(sol.message)
                new.append(sol.y[:, -1])
                if len(sel):
                    yy = sol.y[:, np.searchsorted(te, x_out[sel])]
                    vals.append(bg.fc * yy[0] + bg.fb * yy[2])
            if len(sel): out[sel] = np.sqrt(np.mean(np.array(vals) ** 2, axis=0))
            states = new
        else:
            xf = np.linspace(a_, b_, 600); Om, Af = _omega_poly(xf, k, mu, bg)
            Ea = math.sqrt(np.mean([s[0] ** 2 + (s[1] / Om[0]) ** 2 for s in states]))
            cumA = np.r_[0, np.cumsum(0.5 * (Af[1:] + Af[:-1]) * np.diff(xf))]
            env = Ea * np.sqrt(Om[0] / Om) * np.exp(-0.5 * cumA)
            if len(sel): out[sel] = bg.fc * np.interp(x_out[sel], xf, env) / math.sqrt(2)
            Eb = env[-1]
            states = [np.array([Eb, 0.0, 0.0, 0.0]), np.array([0.0, Eb * Om[-1], 0.0, 0.0])]
    return out


def ratio_table(name, brackets, mus, z_nodes, log=None):
    """R^2(k, z) for each bracket and mu: dict[(br, mu)] -> array (nz, nk). Reference computed once."""
    bg = BG(name); x_out = np.log(1 / (1 + np.asarray(z_nodes)))
    ref = np.array([mode_dm(k, 0, "ref", bg, x_out) for k in K_ODE]).T          # (nz, nk)
    res = {}
    for br in brackets:
        for mu in mus:
            t0 = time.time()
            cut = np.array([mode_dm(k, mu, br, bg, x_out) for k in K_ODE]).T
            r2 = np.where(np.isnan(ref) | np.isnan(cut), 1.0, (cut / np.where(ref == 0, np.nan, ref)) ** 2)
            res[(br, mu)] = np.nan_to_num(r2, nan=1.0)
            if log: log(f"  ratio {name} {br} mu {mu:.3e}: R^2 min {res[(br, mu)].min():.3e} ({time.time() - t0:.1f} s)")
    return ref, res


def apply_ratio(P_on_LNK, r2, z_nodes_ode, z_nodes_spec):
    """P_on_LNK (nz_spec, nLNK); r2 (nz_ode, nK_ODE) -> cut P on the same grid. Linear in ln k; R^2 = 1 below k 1e-3,
    held at its last value above 4000/Mpc."""
    out = np.array(P_on_LNK, copy=True)
    lk = np.log(K_ODE)
    for i, z in enumerate(z_nodes_spec):
        j = int(np.argmin(np.abs(np.asarray(z_nodes_ode) - z)))
        if abs(z_nodes_ode[j] - z) > 1e-6: continue                          # no ODE node (z 0): uncut
        out[i] = P_on_LNK[i] * np.interp(LNK, lk, r2[j], left=1.0, right=r2[j][-1])
    return out

# ---------------------------------------------------------------- abundance
def P_on_grid(spec):
    """P on LNK (ln-ln cubic in k), rows = spec z nodes."""
    lk = np.log(spec["k"]); out = np.empty((len(spec["z"]), len(LNK)))
    for i in range(len(spec["z"])):
        out[i] = np.exp(CubicSpline(lk, np.log(spec["P"][i]))(LNK))
    return out


def W_th(x):
    x = np.asarray(x, float); out = np.ones_like(x); s = x > 1e-3
    out[s] = 3 * (np.sin(x[s]) - x[s] * np.cos(x[s])) / x[s] ** 3; out[~s] = 1 - x[~s] ** 2 / 10
    return out


def sigma_tophat(Pg, rho_m, lnk=LNK):
    kk = np.exp(lnk); R = (3 * MM / (4 * math.pi * rho_m)) ** (1 / 3)
    W2 = W_th(np.outer(R, kk)) ** 2                                             # (nM, nk)
    dl = np.gradient(lnk)
    s2 = (Pg * kk ** 3 / (2 * math.pi ** 2) * dl) @ W2.T                         # (nz, nM)
    return np.sqrt(s2)


def sigma_sharpk(Pg, rho_m):
    R = (3 * MM / (4 * math.pi * rho_m)) ** (1 / 3) / SHARPK_C
    integrand = Pg * KK ** 3 / (2 * math.pi ** 2)                                 # d sigma^2 / d ln k
    cum = np.concatenate([np.zeros((Pg.shape[0], 1)), np.cumsum(0.5 * (integrand[:, 1:] + integrand[:, :-1]) * np.diff(LNK), axis=1)], axis=1)
    # add the k < 1e-4 tail as a power law k^(ns+3): negligible; ignored
    lnkc = np.log(1 / R)
    return np.sqrt(np.array([np.interp(lnkc, LNK, row) for row in cum]))


def st_f(sig):
    nu2 = ST_Q * DELTA_C ** 2 / sig ** 2
    return ST_A * np.sqrt(2 * nu2 / math.pi) * np.exp(-0.5 * nu2) * (1 + nu2 ** -ST_P)


def n_cum_fine(sig_nodes, z_nodes, rho_m):
    """cumulative n(>M) (cMpc^-3) on Z_FINE x MM from sigma on spec nodes (z >= 6 only)."""
    zn = np.asarray(z_nodes); m = zn >= 5.99
    cs = CubicSpline(np.log1p(zn[m]), np.log(sig_nodes[m]), axis=0)
    ls = cs(np.log1p(Z_FINE))                                                   # (nzf, nM)
    sig = np.exp(ls)
    dls = np.gradient(ls, LNM, axis=1)
    dn = rho_m / MM * st_f(sig) * np.abs(dls)                                   # dn/dlnM
    seg = 0.5 * (dn[:, 1:] + dn[:, :-1]) * np.diff(LNM)
    ncum = np.concatenate([np.cumsum(seg[:, ::-1], axis=1)[:, ::-1], np.zeros((len(Z_FINE), 1))], axis=1)
    return ncum


def tvir_coef(z, Om, OL):
    Omz = Om * (1 + z) ** 3 / (Om * (1 + z) ** 3 + OL); d = Omz - 1
    Dc = 18 * math.pi ** 2 + 82 * d - 39 * d ** 2
    return Omz, Dc


def T_vir(M, z, h, Om, OL, mu=MU_GAS):
    Omz, Dc = tvir_coef(z, Om, OL)
    return 1.98e4 * (mu / 0.6) * (M * h / 1e8) ** (2 / 3) * (Om / Omz * Dc / (18 * math.pi ** 2)) ** (1 / 3) * (1 + z) / 10


def M_of_T(T, z, h, Om, OL, mu=MU_GAS):
    Omz, Dc = tvir_coef(z, Om, OL)
    return 1e8 / h * (T / (1.98e4 * (mu / 0.6) * (Om / Omz * Dc / (18 * math.pi ** 2)) ** (1 / 3) * (1 + z) / 10)) ** 1.5


def r_vir_phys_kpc(M, z, h, Om, OL):
    Omz, Dc = tvir_coef(z, Om, OL)
    H = 100e3 * h / MPC * math.sqrt(Om * (1 + z) ** 3 + OL)
    rho_c = 3 * H ** 2 / (8 * math.pi * G)
    return (3 * M * MSUN / (4 * math.pi * Dc * rho_c)) ** (1 / 3) / (MPC / 1e3)


def first_halo(ncum, T_thr, h, Om, OL, nlrd):
    """largest z on Z_FINE with n(>M_min(z)) / nlrd >= 1; None if none."""
    for i, z in enumerate(Z_FINE):
        Mmin = M_of_T(T_thr, z, h, Om, OL)
        n = math.exp(np.interp(math.log(Mmin), LNM, np.log(np.maximum(ncum[i], 1e-300))))
        if n >= nlrd:
            return float(z)
    return None


def n_above(ncum, z, M):
    i = int(np.argmin(np.abs(Z_FINE - z)))
    return math.exp(np.interp(math.log(M), LNM, np.log(np.maximum(ncum[i], 1e-300))))


def log_M_reached(Mseed, z_seed, spec, duty, lam=1.0):
    if z_seed is None: return None
    dt = float(spec["t_obs"]) - float(t_of_z(spec, z_seed))
    if dt <= 0: return None
    return math.log10(Mseed) + duty * lam * dt / T_E / math.log(10)


class Log:
    def __init__(self, path):
        self.f = open(path, "w"); self.t0 = time.time()
    def __call__(self, *a):
        s = " ".join(str(x) for x in a); print(s, flush=True); self.f.write(s + "\n"); self.f.flush()
    def close(self):
        self(f"wall time {time.time() - self.t0:.1f} s"); self.f.close()
