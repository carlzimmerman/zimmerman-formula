"""SSG1 common pieces: constants, footings, the adopted blend f (from AC21 iter_6 form.json, built as CQB1 S1), the law.
Criteria FROZEN_CRITERIA.md (b257d549f9). kappa = 1/2 FITTED; footings never pooled; not theory closed. Adopts nothing."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import json, math
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
FORMJ = os.path.join(REPO, "action_search_2026_11_05", "AC21_smooth_3d", "iter_6_fast_decay", "form.json")

G_SI, C_SI, MSUN, PC, AU, KPC = 6.674e-11, 2.998e8, 1.989e30, 3.0857e16, 1.496e11, 3.0857e19   # QX17C's constants
KAPPA = 0.5
FOOT = {"canonical": (9.3603e-11, 21.7), "alt": (1.1312e-10, 22.9)}                          # a0 [m/s^2], L* [pc] (QX17C)


def rho_DE(a0):
    return a0 ** 2 / (KAPPA ** 2 * C_SI ** 2 * G_SI)                                          # kg/m^3 (CQB1 U1)


def Zb_of(a0, Lpc):
    """b = rho_DE in the scaled units Z = K Pi L*/a0 (K = 4 pi G, Pi a mass density)."""
    return 4 * math.pi * G_SI * rho_DE(a0) * Lpc * PC / a0


def lawS_y(gN):            # phantom part of the law, a0 units: Y = G - gN with G = [gN + sqrt(gN^2 + 4 gN)]/2
    gN = np.asarray(gN, float)
    return (-gN + np.sqrt(gN ** 2 + 4 * gN)) / 2


def G_law(gN):
    gN = np.asarray(gN, float)
    return (gN + np.sqrt(gN ** 2 + 4 * gN)) / 2


# ------------------------------------------------------------------ the blend f(q): f'' pieces -> f', f (exact, sympy)
def _build_blend():
    form = json.load(open(FORMJ))
    q, t = sp.symbols("q t")
    pieces = [(sp.Rational(lo), sp.Rational(hi), sp.sympify(e, locals={"q": q})) for lo, hi, e in form["pieces"]]
    fp_lo, f_lo = sp.Integer(0), sp.Integer(0)
    SH = []
    for lo, hi, e in pieces:
        fpp_t = sp.expand(e.subs(q, lo + t))
        fp_t = sp.expand(fp_lo + sp.integrate(fpp_t, t))
        f_t = sp.expand(f_lo + sp.integrate(fp_t, t))
        SH.append((float(lo), float(hi), [np.array([float(c) for c in sp.Poly(x, t).all_coeffs()]) for x in (fpp_t, fp_t, f_t)]))
        fp_lo, f_lo = fp_t.subs(t, hi - lo), f_t.subs(t, hi - lo)
    A6 = sp.simplify(sp.expand(pieces[0][2]).coeff(q, 4) / 30)
    return SH, sp.nsimplify(f_lo), sp.nsimplify(fp_lo), A6


BLEND_SH, F1, FP1, A6 = _build_blend()
assert A6 == sp.Rational(122363904, 44610575), A6
assert F1 == sp.Rational(1, 2) and FP1 == 1, (F1, FP1)                                          # f(1) = 1/2, f'(1) = 1


def fblend(qv, which):
    """which: 0 -> f'', 1 -> f'. f = 0 for q <= 0; q^2/2 for q >= 1."""
    qv = np.asarray(qv, float)
    out = np.zeros_like(qv)
    hi1 = qv >= 1.0
    out[hi1] = 1.0 if which == 0 else qv[hi1]
    for lo, hi, cs in BLEND_SH:
        sel = (qv > lo) & (qv <= hi) & ~hi1
        if sel.any():
            out[sel] = np.polyval(cs[which], qv[sel] - lo)
    return out


def Fp(Z, mode, Zb):
    """F'(Z) in Z units. mode 'lin' = QX17C (F' = Z for all Z), 'raw' = max(Z, 0), 'blend' = Zb f'(Z/Zb), 'off' = 0."""
    Z = np.asarray(Z, float)
    if mode == "lin": return Z.copy()
    if mode == "raw": return np.maximum(Z, 0.0)
    if mode == "blend": return Zb * fblend(Z / Zb, 1)
    if mode == "off": return np.zeros_like(Z)
    raise ValueError(mode)


def Fpp(Z, mode, Zb):
    Z = np.asarray(Z, float)
    if mode == "lin": return np.ones_like(Z)
    if mode == "raw": return (Z > 0).astype(float)
    if mode == "blend": return fblend(Z / Zb, 0)
    if mode == "off": return np.zeros_like(Z)
    raise ValueError(mode)


# ------------------------------------------------------------------ reference systems (frozen in the criteria)
M_S, A_S = 5e10, 1.0                     # Hernquist sphere [Msun, kpc]
M_D, RD, Z0 = 5e10, 3.0, 0.3             # exponential disc [Msun, kpc, kpc]
RADII = (1.0, 3.0, 10.0, 30.0)           # kpc


def menc(system, r):
    if system == "S": return M_S * r ** 2 / (r + A_S) ** 2
    x = r / RD
    return M_D * (1 - (1 + x) * np.exp(-x))


def rho_star(system, r):
    """Msun/pc^3 at the patch: Hernquist density; disc midplane Sigma/(2 z0)."""
    if system == "S": return M_S * A_S / (2 * math.pi * r * (r + A_S) ** 3) / 1e9
    sig = M_D / (2 * math.pi * RD ** 2) * math.exp(-r / RD) / 1e6        # Msun/pc^2
    return sig / (2 * Z0 * 1e3)


def gN_SI(system, r):
    return G_SI * menc(system, r) * MSUN / (r * KPC) ** 2


def rho_ph_SI(system, r, a0):
    """smooth background phantom (spherical law), kg/m^3: (1/(4 pi G r^2)) d/dr [r^2 (g - g_N)]."""
    def r2y(rr):
        gN = gN_SI(system, rr)
        return (rr * KPC) ** 2 * a0 * lawS_y(gN / a0)
    h = 1e-4 * r
    return (r2y(r + h) - r2y(r - h)) / (2 * h * KPC) / (4 * math.pi * G_SI * (r * KPC) ** 2)
