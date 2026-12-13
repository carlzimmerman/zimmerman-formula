"""QW7_POLYTROPE_FLUID solver: QW7_HYDROSTATIC_FLUID's solver with index n, rho = rho_inf (1 + psi/n)^n (n = None: exp).
Original docstring follows.
QW7_HYDROSTATIC_FLUID solver (FROZEN_CRITERIA.md section 1). Pure numpy, SI units. Also injected as text into the G13a chain.
An isothermal fluid p = c_s^2 rho in hydrostatic equilibrium: rho(r) = rho_inf exp(-[Phi(r) - Phi(r_ta)] / c_s^2), the law acting on
baryons only, the fluid Newtonian (additive). Primary SG (self-gravitating, damped fixed point on log M_f); bracket TF (no self-gravity).
NO EQUILIBRIUM (not converged in 400 iterations, or M_f(<r_ta) > 100 M_b,tot) -> graded with the SIS cap min(M_f,TF, 2 c_s^2 r / G)."""
import math
import numpy as np
HSF_G = 6.6743e-11; HSF_MSUN = 1.98847e30; HSF_MPC = 3.0856775814913673e22
HSF_OM, HSF_h, HSF_wb = 0.2976016, 0.6856427, 0.0223081
HSF_OB = HSF_wb / HSF_h ** 2
HSF_RHOC0 = 3 * (HSF_h * 100e3 / HSF_MPC) ** 2 / (8 * math.pi * HSF_G)                 # kg m^-3
def hsf_rta(Mbt_kg, z):                                                                 # X76 rta_pc, SI (m)
    return (3 * (HSF_OM / HSF_OB) * Mbt_kg / (4 * math.pi * 5.55 * HSF_OM * HSF_RHOC0)) ** (1.0 / 3) / (1 + z)
def hsf_rhoinf(eps, z): return eps * HSF_RHOC0 * (1 + z) ** 3
def _flaw(g, a0): g = np.maximum(g, 0.0); return 0.5 * g + np.sqrt(0.25 * g * g + a0 * g)
def _cumout(y, x):                                                                      # int_x^{x_end} y dx' on the grid
    seg = 0.5 * (y[1:] + y[:-1]) * np.diff(x); out = np.zeros_like(x); out[:-1] = np.cumsum(seg[::-1])[::-1]; return out
def _cumin(y, x, y0):                                                                   # int_0^x y dx', y ~ const below x[0]
    seg = 0.5 * (y[1:] + y[:-1]) * np.diff(x); out = np.empty_like(x); out[0] = y0; out[1:] = y0 + np.cumsum(seg); return out
def hsf_fluid(r, Mb, a0, cs, rho_inf, rta, Mbt=None, sg=True, N=800, law=True, n=None):
    """r (m, ascending), Mb enclosed baryons (kg) on r. Returns (M_f on r (kg), status) with status in {'eq', 'tf', 'noeq', 'off'}."""
    r = np.asarray(r, float); Mb = np.asarray(Mb, float)
    if rho_inf <= 0: return np.zeros_like(r), "off"
    Mbt = float(Mb[-1]) if Mbt is None else float(Mbt)
    lo = min(r[0], rta) * 0.5; R = np.geomspace(lo, max(rta, lo * 1.0001), N)
    Mr = np.where(R < r[0], Mb[0] * (R / r[0]) ** 3, np.interp(np.log(R), np.log(r), Mb))
    Mr = np.where(R > r[-1], Mbt, Mr); Mr = np.maximum.accumulate(np.maximum(Mr, 0.0))
    gN = HSF_G * Mr / R ** 2; gb = _flaw(gN, a0) if law else gN
    c2 = cs * cs; k4 = 4 * math.pi * R ** 2
    def mass(g):
        psi = np.minimum(_cumout(g, R) / c2, 700.0)
        rho = rho_inf * (np.exp(psi) if n is None else np.exp(n * np.log1p(psi / n)))
        return _cumin(k4 * rho, R, 4 * math.pi / 3 * R[0] ** 3 * rho[0])
    Mt = mass(gb)
    def out(Mf): return np.where(r > R[-1], Mf[-1], np.interp(np.log(np.maximum(r, R[0])), np.log(R), Mf))
    if not sg: return out(Mt), "tf"
    Mf = Mt.copy(); ok = False
    for it in range(400):
        Mn = mass(gb + HSF_G * Mf / R ** 2)
        if not np.all(np.isfinite(Mn)) or Mn[-1] > 100 * Mbt: break
        d = float(np.max(np.abs(np.log(np.maximum(Mn, 1e-300)) - np.log(np.maximum(Mf, 1e-300)))))
        Mf = np.exp(0.5 * np.log(np.maximum(Mn, 1e-300)) + 0.5 * np.log(np.maximum(Mf, 1e-300)))
        if d < 1e-7: ok = True; break
    if ok: return out(Mf), "eq"
    return out(np.minimum(Mt, 2 * c2 * R / HSF_G)), "noeq"
