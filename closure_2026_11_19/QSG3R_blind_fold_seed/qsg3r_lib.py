"""QSG3R library (blind twin): constants, cosmology, S0 test shells, the fold-capacity bound, and the exact fraction of a
linearly mapped uniform sphere inside a sphere of radius R.

Units kpc, km/s, Msun; time unit kpc/(km/s) = 0.977792 Gyr. Adopts nothing. kappa = 1/2 FITTED; not theory closed.
"""
import json, math, sys
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp, quad

HERE = Path(__file__).resolve().parent
REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / 'a0kit'))
import a0kit  # noqa: E402

G = 4.30091e-6                 # kpc (km/s)^2 / Msun
CKMS = 299792.458              # km/s
TU = 0.977792                  # Gyr per kpc/(km/s)
KPC_M = 3.0857e19
PC = 1e-3                      # kpc
MPC = 1e3                      # kpc
A0 = a0kit.footings()          # m/s^2
FOOTS = ('canonical', 'alt')
LOGMB = (9.4, 10.45, 10.7, 10.9)
MU_MPC = (0.1, 1.0, 198.0, 2.512e4, 8.9e6)
TARGETS = (10 ** 6.9, 10 ** 7.3, 10 ** 7.7)
COL1_T = {'canonical': (0.1532, 0.0823, 0.0711, 0.0632), 'alt': (0.1532, 0.0823, 0.0711, 0.0633)}
HEAD = 'kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate. BLIND twin.'


def a0_kpc(f):
    """a0 in (km/s)^2 per kpc."""
    return A0[f] * KPC_M / 1e6


def Rs(M):
    """Schwarzschild radius in kpc."""
    return 2 * G * M / CKMS ** 2


def smoothstep(x):
    x = min(max(x, 0.0), 1.0)
    return x * x * (3 - 2 * x)


class Cosmo:
    """Flat, matter + Lambda, from F1A's fit_B2_{footing}_cold.json (h, ob, oc)."""

    def __init__(self, f):
        p = json.load(open(REPO / 'closure_2026_11_07/F1A_primary_cmb_audit/parts' / f'fit_B2_{f}_cold.json'))['pars']
        self.h, self.ob, self.oc = p['h'], p['ob'], p['oc']
        self.lnA, self.ns = p['lnA'], p['ns']
        self.H0 = 0.1 * self.h                      # km/s/kpc
        self.Ob, self.Oc = self.ob / self.h ** 2, self.oc / self.h ** 2
        self.Om = self.Ob + self.Oc
        self.OL = 1 - self.Om
        self.rhoc0 = 3 * self.H0 ** 2 / (8 * math.pi * G)     # Msun/kpc^3
        self.nd0 = self.Oc * self.rhoc0                       # clock mean charge (cold component), comoving
        self.rb0 = self.Ob * self.rhoc0
        aa = np.logspace(-5, 0.3, 20001)
        Ha = self.H0 * np.sqrt(self.Om * aa ** -3 + self.OL)
        fa = 1 / (aa * Ha)
        tt = np.concatenate([[0.0], np.cumsum(0.5 * (fa[1:] + fa[:-1]) * np.diff(aa))])
        tt += (2.0 / 3.0) / (self.H0 * math.sqrt(self.Om)) * aa[0] ** 1.5
        self.la, self.lt = np.log(aa), np.log(tt)

    def t_of_z(self, z):
        return float(np.exp(np.interp(-math.log(1 + z), self.la, self.lt)))

    def a_of_t(self, t):
        return float(np.exp(np.interp(math.log(t), self.lt, self.la)))

    def H_of_z(self, z):
        return self.H0 * math.sqrt(self.Om * (1 + z) ** 3 + self.OL)

    def nd(self, z):
        return self.nd0 * (1 + z) ** 3


def bg_acc(cos, t):
    """Background acceleration per unit radius (mean density + Lambda), as in COL1's focus check."""
    a = cos.a_of_t(t)
    return -(4 * math.pi / 3) * G * (cos.nd0 + cos.rb0) * a ** -3 + cos.OL * cos.H0 ** 2


def shell(cos, Mb, eps, zi, r0, kind='plummer', ramp_gyr=1.0, t_end=None, rotate=0.0):
    """Radial test shell (signed coordinate x) from Hubble flow at zi. Returns (t0 - ti in time units, |v| at first
    crossing of x = 0), or (nan, nan). kind: 'plummer' (S0) or 'hom' (homogeneous sphere of radius eps)."""
    ti = cos.t_of_z(zi); H = cos.H_of_z(zi); tr = ramp_gyr / TU
    t_end = ti + 3.0 / TU if t_end is None else t_end

    def rhs(t, y):
        M = Mb * smoothstep((t - ti) / tr); x = y[0]
        if kind == 'plummer':
            g = -G * M * x / (x * x + eps * eps) ** 1.5
        else:
            ax = abs(x)
            g = -G * M * x / eps ** 3 if ax <= eps else -G * M * x / ax ** 3
        return [y[1], g + bg_acc(cos, t) * x]

    ev = lambda t, y: y[0]
    ev.terminal = True; ev.direction = -1
    s = solve_ivp(rhs, (ti, t_end), [r0, H * r0], events=ev, rtol=1e-11, atol=1e-16 * max(r0, 1e-12),
                  max_step=2e-3)
    if len(s.t_events[0]):
        return s.t_events[0][0] - ti, abs(s.y_events[0][0][1])
    return float('nan'), float('nan')


def linear_modes(cos, w2, zi, ramp_gyr=1.0, t_span=1.5, n_out=60001):
    """Homogeneous-core linear modes: f'' = -w2 S(t) f + bg f, f(ti)=1, f'(ti)=H;  g same with g(ti)=0, g'(ti)=1.
    w2 = omega^2 at full mass. Returns t (from ti), f, g, fdot."""
    ti = cos.t_of_z(zi); H = cos.H_of_z(zi); tr = ramp_gyr / TU

    def rhs(t, y):
        k = -w2 * smoothstep((t - ti) / tr) + bg_acc(cos, t)
        return [y[1], k * y[0], y[3], k * y[2]]

    te = np.linspace(ti, ti + t_span / TU, n_out)
    s = solve_ivp(rhs, (ti, te[-1]), [1.0, H, 0.0, 1.0], t_eval=te, rtol=1e-11, atol=1e-14, max_step=5e-4)
    return s.t - ti, s.y[0], s.y[2], s.y[1]


def first_root(t, y):
    """First downward zero crossing of y(t) (linear interpolation on a dense grid)."""
    idx = np.where((y[:-1] > 0) & (y[1:] <= 0))[0]
    if not len(idx):
        return None
    i = idx[0]
    return t[i] - y[i] * (t[i + 1] - t[i]) / (y[i + 1] - y[i])


def all_roots(t, y):
    idx = np.where(np.sign(y[:-1]) * np.sign(y[1:]) <= 0)[0]
    out = []
    for i in idx:
        if y[i + 1] == y[i]:
            continue
        out.append(t[i] - y[i] * (t[i + 1] - t[i]) / (y[i + 1] - y[i]))
    return out


# ---------------------------------------------------------------- fold-capacity bound (reading P)
def M_cap_P(r, M_core, M_all, eps_spec, mu_kpc, a0k, dust_on=True):
    """min(M_core, a0 r^2/G + sqrt((2/3) mu^2 r^3 U_max/G)); U_max = 2 M_all eps + 1.5 G M_all^2 mu."""
    pol = a0k * r * r / G
    if not dust_on:
        return M_core
    Umax = 2 * M_all * eps_spec + 1.5 * G * M_all ** 2 * mu_kpc
    dust = math.sqrt((2.0 / 3.0) * mu_kpc ** 2 * r ** 3 * Umax / G)
    return min(M_core, pol + dust)


def M_dust_local(r, eps_spec, mu_kpc):
    return (2.0 / 3.0) * mu_kpc ** 2 * r ** 3 * eps_spec / G


# ---------------------------------------------------------------- exact fraction of a mapped uniform ball inside B_R
_TH, _WT = np.polynomial.legendre.leggauss(400)


def _area(b, c, r):
    """Area of (ellipse semi-axes b <= c) intersect (disc radius r), vectorised over arrays."""
    b = np.asarray(b, float); c = np.asarray(c, float); r = np.asarray(r, float)
    out = np.empty(np.broadcast(b, c, r).shape)
    b, c, r = np.broadcast_arrays(b, c, r)
    full = r >= c
    disc = r <= b
    mid = ~(full | disc)
    out[full] = math.pi * b[full] * c[full]
    out[disc] = math.pi * r[disc] ** 2
    if mid.any():
        bb, cc, rr = b[mid], c[mid], r[mid]
        s2 = (1 / bb ** 2 - 1 / rr ** 2) / (1 / bb ** 2 - 1 / cc ** 2)
        phi = np.arcsin(np.sqrt(np.clip(s2, 0, 1)))
        out[mid] = 4 * (0.5 * bb * cc * np.arctan((bb / cc) * np.tan(phi)) + 0.5 * rr ** 2 * (math.pi / 2 - phi))
    return out


def frac_inside(axes, R):
    """Fraction of a uniform solid ellipsoid with semi-axes `axes` (any may be 0) inside the sphere |y| < R."""
    a, b, c = sorted(float(x) for x in axes)
    if c <= 0:
        return 1.0
    if R >= c:
        return 1.0
    if a > 0 and R <= a:
        return R ** 3 / (a * b * c)
    if b <= 0:   # a line along c
        return min(1.0, 1.5 * (R / c) * (1 - (R / c) ** 2 / 3))
    smax = 1.0 if a <= 0 else min(1.0, R / a)
    th = 0.5 * (_TH + 1) * (math.pi / 2)          # s = smax sin(theta), theta in [0, pi/2], symmetric
    w = _WT * (math.pi / 4)
    s = smax * np.sin(th); ds = smax * np.cos(th)
    q = np.sqrt(np.clip(1 - s * s, 0, None))
    rr = np.sqrt(np.clip(R * R - (a * s) ** 2, 0, None))
    A = _area(b * q, c * q, rr)
    integral = 2 * np.sum(w * A * ds)
    return min(1.0, 3.0 / (4 * math.pi * b * c) * integral)


def ellipsoid_A(ax):
    """Index symbols A_i of a homogeneous ellipsoid (sum = 2)."""
    a1, a2, a3 = ax
    out = []
    for ai in ax:
        f = lambda u: 1.0 / ((ai * ai + u) * math.sqrt((a1 * a1 + u) * (a2 * a2 + u) * (a3 * a3 + u)))
        v1 = quad(f, 0, 1.0, limit=200)[0]
        v2 = quad(lambda w: f(1.0 / w) / w ** 2, 1e-12, 1.0, limit=200)[0]
        out.append(a1 * a2 * a3 * (v1 + v2))
    return np.array(out)


def write(name, lines, data):
    (HERE / f'{name}.out').write_text('\n'.join(lines) + '\n')
    (HERE / f'{name}.json').write_text(json.dumps(data, indent=1, default=float))
