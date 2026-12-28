"""SPS5 shared code: the calm mass round a host under SPS4's action (a1, a3) and under SPS1's (control / mutation 1), fed into SPS3's halo model.
SPS3's sps3_lib is imported read-only; its extra-mass function is swapped for this lane's while a table is made (FROZEN_CRITERIA.md section 1).
Physical Mpc, Msun. Information only; adopts nothing; footings never pooled. kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v, "1")
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); SPS3 = os.path.join(HERE, "../SPS3_splash_outskirts_against_shear")
sys.path.insert(0, SPS3); import sps3_lib as L; sys.path.remove(SPS3)
ORIG = L.extra_profile                                                         # SPS1's action, SPS3's own code (control row)
FB = 1 / 6.41
# version -> (gamma, G_sc); a1 gamma 0; a3 gamma 1 + 1/eps; SPS1 coupling gamma 1, G_sc 1
def version(name):
    if name == "a1": return 0.0, 0.0
    if name.startswith("a3:"): e = float(name[3:]); return 1 + 1 / e, 0.0
    if name == "mut1": return 1.0, 1.0
    raise ValueError(name)

def solve_q(Y, k):
    """Q = q/a0 in (0, 1): Q^2/(1 - Q) + k Q = Y; unique, discriminant (k - Y)^2 + 4Y >= 0; smaller root"""
    a = 1 - k; b = k + Y; D = (k - Y) ** 2 + 4 * Y
    return 2 * Y / (b + np.sqrt(D))

def extra_sps4(M, c, r200, rsp, foot, w=0.5, rout=2.0, z=0.0, b=None, replace=False, zero=False, calm_inside=False, n=240, a0=None, ver="a1", fb=FB):
    """radii r (physical Mpc) and calm mass dM(r) = r^2 S q / G (Msun) on [r_sp, rout r_sp]"""
    assert not calm_inside
    gam, gsc = version(ver); a0 = L.A0[foot] if a0 is None else a0; rs = r200 / c
    r = np.geomspace(rsp, rout * rsp, n); MN = M * L.mnfw(np.minimum(r, rsp) / rs) / L.mnfw(c)
    t = np.clip((r - rsp) / (w * rsp), 0, 1); S = t * t * (3 - 2 * t)
    y = L.G * MN * L.MSUN / (r * L.MPC) ** 2 / a0; Y = fb * y + gsc * (1 - fb) * y
    Q = solve_q(Y, gam * (1 - S)); dM = (r * L.MPC) ** 2 * a0 * S * Q / L.G / L.MSUN
    if replace:
        rr = r * (1 + z) * L.h; xi = L.cosmo.correlationFunction(np.clip(rr, 1e-3, 500), z)
        rho = L.FC * L.RHO0 * (1 + z) ** 3 * (1 + b * xi); shell = np.r_[0, np.cumsum(0.5 * (rho[1:] * r[1:] ** 2 + rho[:-1] * r[:-1] ** 2) * np.diff(r))] * 4 * math.pi
        dM = np.maximum(dM - shell, 0)
    if zero: dM = 0 * dM
    return r, dM

def R_table(foot, kk, zz, ver="a1", fb=FB, **opt):
    """ln R on (z, k): SPS3's R_table with this lane's calm mass (ver 'ctrl' = SPS3's own function, SPS1's action)"""
    if ver == "ctrl": L.extra_profile = ORIG
    else: L.extra_profile = lambda *a, **k: extra_sps4(*a, ver=ver, fb=fb, **k)
    try: return L.R_table(foot, kk, zz, **opt)
    finally: L.extra_profile = ORIG

def shares(foot, z=0.3, ver="a1", fb=FB, Mmin=1e13):
    """share of all matter in hosts (M >= Mmin), and calm shell mass inside r_out per unit volume over the mean matter density"""
    from colossus.lss import mass_function
    from colossus.halo import concentration
    Mh = np.logspace(8, 16, 161); M = Mh / L.h; dl = math.log(Mh[1] / Mh[0]); nfn = mass_function.massFunction(Mh, z, mdef="200m", model="tinker08", q_out="dndlnM") * L.h ** 3
    c = concentration.concentration(Mh, "200m", z, model="diemer19"); r200 = (3 * M / (4 * math.pi * 200 * L.RHO0)) ** (1 / 3) / (1 + z); host = M >= Mmin
    rsp, _ = L.r_sp(M[host], z, "more15"); dMt = np.array([extra_sps4(M[i], c[i], r200[i], rsp[j], foot, ver=ver, fb=fb)[1][-1] for j, i in enumerate(np.where(host)[0])])
    return float((nfn * M * dl)[host].sum() / L.RHO0), float((nfn[host] * dMt * dl).sum() / L.RHO0)
