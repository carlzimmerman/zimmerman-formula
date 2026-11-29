"""QSG4 library: escape routes for the clock's fold seed (E1 dust core, E2 dissipative folds, E3 fold as trigger).

Builds on QSG3's library, copied verbatim as qsg3_lib_copy.py (sha256 logged by the scripts). Units as QSG3: kpc, km/s,
Msun; time unit kpc/(km/s) = 0.977792 Gyr. TOV in G = c = 1 with K_p = 1. SI where stated.
kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.
"""
import hashlib, json, math, sys
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(HERE))
import qsg3_lib_copy as Q  # noqa: E402

FOOTINGS = Q.FOOTINGS
G = Q.G; PI = math.pi; TU = Q.TU; C_KMS = Q.C_KMS
# SI
G_SI = 6.67430e-11; C_SI = 299792458.0; MSUN = 1.98847e30; MPC_M = 3.0856775814913673e22; KPC_M = 3.0856775814913673e19
MP = 1.67262192e-27; KB = 1.380649e-23; YR = 3.15576e7
MU_GAS = 1.22; X_H = 0.76; T_GAS = 8000.0
QSO1 = (10 ** 6.9, 10 ** 7.3, 10 ** 7.7)
SEED_LO, SEED_HI = 1e4, 10 ** 7.7
M33_LIM, M33_MB = 1500.0, 8.6e9
RHO_BH_MAX = 6.5e5 * (0.674 / 0.7) ** 2
LRD_LO = 1e-5
E_MED, TAIL = 0.17, 4.5          # QSG3 T2: median e of BBKS peak shapes; small-e tail slope (shallower of 4.5 / 4.7)
LSTAR_PC = {'canonical': 21.7, 'alt': 22.9}   # QX17 RESULT.md (Cassini hedgehog scale)


def sha256(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def provenance():
    return {'qsg3_lib_copy_sha256': sha256(HERE / 'qsg3_lib_copy.py'),
            'qsg3_lib_original_sha256': sha256(REPO / 'closure_2026_11_19' / 'QSG3_clock_fold_seed' / 'qsg3_lib.py'),
            'criteria_sha256': sha256(HERE / 'FROZEN_CRITERIA.md')}


# ---------------------------------------------------------------- recorded mu_K set (per Mpc, physical)
def s_rec(f):
    kids = {'canonical': 1.00, 'alt': 0.765}[f]
    groups = {'canonical': 1.514, 'alt': 1.380}[f]
    sparc = {'canonical': 7.08, 'alt': 5.62}[f]
    bg = {'canonical': 198.25, 'alt': 198.24}[f]
    upper = {'KiDS': kids, 'groups_top': groups, 'SPARC': sparc, 'Saturn': 6.22e3}
    lower = {'QSG3_0.1': 0.1, 'QSG3_1': 1.0, 'background': bg, 'TPA1_HEAVY5': 5.6e3, 'TPA1_HEAVY4': 1.0e4,
             'TPA1_HEAVY4b': 1.78e4, 'CMB_lensing': 2.512e4, 'POLY_HEAVY5_TPA1_LIGHT': 1.0e5, 'POLY_HEAVY4': 1.78e5,
             'POLY_LIGHT': 1.78e6, 'TPA1_tie_HEAVY': 5.6e6, 'BBN': 8.89e6, 'TPA1_tie_LIGHT': 1.78e7,
             'POLY_tie_HEAVY': 5.6e7, 'POLY_tie_LIGHT': 1.0e8}
    return upper, lower


def e3_mus(f):
    up, lo = s_rec(f)
    return {'QSG3_0.1': 0.1, 'QSG3_1': 1.0, 'KiDS': up['KiDS'], 'SPARC': up['SPARC'], 'background': lo['background'],
            'TPA1_HEAVY5': 5.6e3, 'TPA1_HEAVY4': 1.0e4, 'TPA1_HEAVY4b': 1.78e4, 'CMB_lensing': 2.512e4,
            'POLY_HEAVY5': 1.0e5, 'POLY_HEAVY4': 1.78e5, 'BBN': 8.89e6}


# ---------------------------------------------------------------- TOV, Gamma = 2 (G = c = 1, K_p = 1)
def tov(rho0c, dense=False):
    Pc = rho0c ** 2
    ec = rho0c + Pc
    r0 = 1e-4 * min(1.0, 1.0 / math.sqrt(ec))
    m0 = 4 * PI / 3 * ec * r0 ** 3
    P0 = Pc - 2 * PI / 3 * (ec + Pc) * (ec + 3 * Pc) * r0 ** 2

    def rhs(r, y):
        m, P = y
        P = max(P, 0.0)
        e = math.sqrt(P) + P
        return [4 * PI * r * r * e, -(e + P) * (m + 4 * PI * r ** 3 * P) / (r * (r - 2 * m))]
    ev = lambda r, y: y[1] - Pc * 1e-16
    ev.terminal = True; ev.direction = -1
    sol = solve_ivp(rhs, (r0, 1e3), [m0, P0], events=ev, rtol=1e-10, atol=1e-30, dense_output=dense, method='DOP853')
    R = float(sol.t_events[0][0]); M = float(sol.y_events[0][0][0])
    out = {'rho0c': rho0c, 'ec': ec, 'R': R, 'M': M, 'C': M / R, 'r0': r0}
    if dense:
        out['sol'] = sol.sol
    return out


def tov_sequence(n=241, lo=1e-3, hi=30.0):
    rr = np.logspace(math.log10(lo), math.log10(hi), n)
    seq = [tov(x) for x in rr]
    i = int(np.argmax([s['M'] for s in seq]))
    res = minimize_scalar(lambda lx: -tov(10 ** lx)['M'], bracket=(math.log10(rr[i - 1]), math.log10(rr[i]),
                                                                    math.log10(rr[i + 1])), tol=1e-10)
    top = tov(10 ** res.x)
    return seq, top


def m_stab_table(top, n_models=160, x=None):
    """Largest enclosed mass m(<x) over the stable branch (rho0c <= rho0c at the maximum); x in units of K_p^(1/2)."""
    if x is None:
        x = np.logspace(-6, 1.5, 1500)
    best = np.zeros_like(x)
    for rc in np.logspace(-4, math.log10(top['rho0c']), n_models):
        t = tov(rc, dense=True)
        xs = np.clip(x, t['r0'], t['R'])
        m = t['sol'](xs)[0]
        m = np.where(x < t['r0'], 4 * PI / 3 * t['ec'] * x ** 3, m)
        m = np.where(x >= t['R'], t['M'], m)
        best = np.maximum(best, m)
    return x, best


def units_mu(mu_Mpc):
    """Length unit L = sqrt(K_p) = sqrt(2 pi)/mu (m) and mass unit L c^2 / G (Msun) for mu in per Mpc."""
    L = math.sqrt(2 * PI) * MPC_M / mu_Mpc
    return L, L * C_SI ** 2 / G_SI / MSUN


def m_stab_phys(R_m, mu_Mpc, tab, ec_max):
    """Stable-branch dust mass inside R (m) at mu_K (Msun)."""
    x, best = tab
    L, MU = units_mu(mu_Mpc)
    xr = np.atleast_1d(R_m) / L
    m = np.interp(np.log(np.clip(xr, x[0], x[-1])), np.log(x), best)
    m = np.where(xr < x[0], 4 * PI / 3 * ec_max * xr ** 3, m)
    return m * MU


# ---------------------------------------------------------------- law-on static n = 1 core (Newtonian; kpc, km/s, Msun)
def nu_simple(y):
    y = np.maximum(y, 1e-300)
    return 0.5 + np.sqrt(0.25 + 1.0 / y)


def static_core(rho_c, mu_Mpc, a0, law=True):
    """d rho/dr = -(mu^2/K) g, dM/dr = 4 pi r^2 rho, g = nu(g_N/a0) g_N (law) or g_N. Returns R, M, compactness."""
    mu = mu_Mpc / 1000.0
    K = 4 * PI * G
    r0 = 1e-6 / mu

    def rhs(r, y):
        rho, M = y
        gN = G * M / r ** 2
        g = gN * nu_simple(gN / a0) if law else gN
        return [-(mu * mu / K) * g, 4 * PI * r * r * max(rho, 0.0)]
    ev = lambda r, y: y[0]
    ev.terminal = True; ev.direction = -1
    sol = solve_ivp(rhs, (r0, 50 / mu), [rho_c, 4 * PI / 3 * rho_c * r0 ** 3], events=ev, rtol=1e-10, atol=1e-30,
                    method='DOP853')
    R = float(sol.t_events[0][0]); M = float(sol.y_events[0][0][1])
    return {'R': R, 'M': M, 'C': G * M / (R * C_KMS ** 2), 'gR_over_a0': G * M / R ** 2 / a0}


# ---------------------------------------------------------------- virial threshold (QSG2's M_of_T, copied)
def M_of_T(T, z, h, Om, OL, mu=MU_GAS):
    Omz = Om * (1 + z) ** 3 / (Om * (1 + z) ** 3 + OL); d = Omz - 1
    Dc = 18 * PI ** 2 + 82 * d - 39 * d ** 2
    return 1e8 / h * (T / (1.98e4 * (mu / 0.6) * (Om / Omz * Dc / (18 * PI ** 2)) ** (1 / 3) * (1 + z) / 10)) ** 1.5


def n_ps(cos, Mh, a):
    return 0.0 if Mh >= 1e16 else cos.ps_n_above(Mh, a)


# ---------------------------------------------------------------- gas
def cs_iso(T=T_GAS):
    return math.sqrt(KB * T / (MU_GAS * MP)) / 1e3        # km/s


def n_of_rho(rho_kpc):
    """rho in Msun/kpc^3 -> total particle density (cm^-3) and n_H (cm^-3)."""
    rho = rho_kpc * MSUN / KPC_M ** 3
    return rho / (MU_GAS * MP) / 1e6, X_H * rho / MP / 1e6


def t_cool_yr(n_tot, n_H, T):
    """Cen (1992) H collisional ionization / recombination / excitation cooling (FROM MEMORY), CIE ionization."""
    T5 = math.sqrt(T / 1e5)
    gci = 5.85e-11 * math.sqrt(T) * math.exp(-157809.1 / T) / (1 + T5)
    arec = 8.4e-11 / math.sqrt(T) * (T / 1e3) ** -0.2 / (1 + (T / 1e6) ** 0.7)
    q = gci / arec
    x = q / (1 + q)
    ne, nH0 = x * n_H, (1 - x) * n_H
    lam = 7.5e-19 * math.exp(-118348.0 / T) / (1 + T5) * ne * nH0
    return 1.5 * n_tot * 1.380649e-16 * T / max(lam, 1e-300) / YR, x


def v_shock_for(T):
    return math.sqrt(16 * KB * T / (3 * MU_GAS * MP)) / 1e3          # km/s, strong shock


def T_post(dv):
    return 3 * MU_GAS * MP * (dv * 1e3) ** 2 / (16 * KB)


def io12_T_req(n_post):
    return 5000.0 if n_post >= 1e4 else 6000.0 * 1e4 / n_post


def nfw_m(x):
    return math.log1p(x) - x / (1 + x)


def json_dump(obj, path):
    def conv(o):
        if isinstance(o, (np.floating,)):
            return float(o)
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, np.bool_):
            return bool(o)
        if isinstance(o, np.ndarray):
            return o.tolist()
        raise TypeError(type(o))
    json.dump(obj, open(path, 'w'), indent=1, default=conv)


class Log:
    def __init__(self, path):
        self.path, self.lines = path, []

    def __call__(self, *a):
        s = ' '.join(str(x) for x in a)
        print(s, flush=True)
        self.lines.append(s)

    def close(self):
        Path(self.path).write_text('\n'.join(self.lines) + '\n')
