"""HGR1: X-ray light to hot-gas mass, with the AtomDB table on disk. Criteria b02a072d8b. kappa = 1/2 FITTED; footings never pooled."""
import math, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
MSUN, MP, KPC, KEV, G = 1.98847e33, 1.67262e-24, 3.0857e21, 1.602176634e-9, 4.30091e-6
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
_d = np.load(os.path.join(REPO, "_external_data", "exr1r_erass1", "apec_fine_table.npz")); _E = np.geomspace(1e-3, 60, 40001); _lo, _hi = _E[:-1], _E[1:]
def _band(a, b): return np.clip((np.minimum(_hi, b) - np.maximum(_lo, a)) / (_hi - _lo), 0, 1) * np.sqrt(_lo * _hi) * KEV
_LK = np.log(_d["kT"]); _T = {k: [np.array([float(np.dot(r, _band(*v))) for r in _d[q]]) for q in ("hhe", "met")] for k, v in dict(soft=(.5, 2.), bol=(.01, 50.)).items()}
def lam(kT, Z, band="soft"):
    "erg cm3 / s per n_e n_H; Z in Anders & Grevesse 1989 solar"
    return np.interp(math.log(kT), _LK, _T[band][0]) + Z * np.interp(math.log(kT), _LK, _T[band][1])
def nH_uniform(M, R): return M * MSUN / (1.4 * MP * 4 / 3 * math.pi * (R * KPC) ** 3)
def L_least(M, R, kT, Z): return 1.2 * nH_uniform(M, R) ** 2 * 4 / 3 * math.pi * (R * KPC) ** 3 * lam(kT, Z)
def M_most(L, R, kT, Z): return math.sqrt(L / L_least(1., R, kT, Z))
def shape(beta, rc, Rm, n=40001):
    r = np.concatenate([[0], np.geomspace(1e-3 * rc, Rm, n)]); return r, (1 + (r / rc) ** 2) ** (-1.5 * beta)
def trap(y, x): return float(np.sum((y[1:] + y[:-1]) * np.diff(x)) / 2)
def M_beta(L, Rap, beta, rc, kT, Z, Rout, cyl=True, Rmax=3000.):
    "gas mass inside the sphere Rout, from light L inside a projected circle (cyl) or sphere of radius Rap, density as the fitted beta model, one temperature"
    r, s = shape(beta, rc, Rmax); w = 4 * math.pi * (r * KPC) ** 2
    f = np.ones_like(r)
    if cyl: o = r > Rap; f[o] = 1 - np.sqrt(1 - (Rap / r[o]) ** 2)
    else: f = (r <= Rap).astype(float)
    n0 = math.sqrt(L / (1.2 * lam(kT, Z) * trap(w * s ** 2 * f, r * KPC))); r, s = shape(beta, rc, Rout)
    return 1.4 * MP * n0 * trap(4 * math.pi * (r * KPC) ** 2 * s, r * KPC) / MSUN
def v_law(M, foot): return (G * A0[foot] * 3.0857e19 / 1e6 * M) ** .25
def kT_of(v, s): return .6 * 938272.09 * (v / 299792.458) ** 2 / s
def t_cool(M, R, kT, Z):
    n = nH_uniform(M, R); return 1.5 * (1.2 + 1.1) * n * kT * KEV / (1.2 * n * n * lam(kT, Z, "bol")) / 3.15576e16      # Gyr, thermal content
