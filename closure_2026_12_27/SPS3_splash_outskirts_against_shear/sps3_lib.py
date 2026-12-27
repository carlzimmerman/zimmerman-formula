"""SPS3 shared code: SPS1's outskirts extra mass per host and the halo-model R(k, z) = P_lens / P_mm (FROZEN_CRITERIA.md section 1).
Physical lengths in Mpc, masses in Msun (no h) unless a name ends in _h. Information only; adopts nothing; footings never pooled. kappa = 1/2, 5.41 and L* FITTED."""
import os, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v, "1")
import numpy as np
from scipy.special import sici
from colossus.cosmology import cosmology
from colossus.lss import mass_function, bias as cbias
from colossus.halo import concentration, splashback
np.seterr(all="ignore")
h, ob, oc = 0.6736, 0.02237, 0.1200; Om = (ob + oc + 0.06 / 93.14) / h ** 2; FC = oc / h ** 2 / Om
cosmo = cosmology.setCosmology("sps3", dict(flat=True, H0=100 * h, Om0=Om, Ob0=ob / h ** 2, sigma8=0.811, ns=0.965))
G, MSUN, MPC = 6.6743e-11, 1.98892e30, 3.0856775814913673e22
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
RHO0 = 2.775e11 * h ** 2 * Om                                             # comoving mean matter density, Msun / Mpc^3
HEAD = dict(Mmin=1e13, rsp="more15", w=0.5, rout=2.0, replace=False, oneh=False, zero=False, calm_inside=False)
VARIANTS = {"V1": dict(rout=1.5), "V2": dict(rout=3.0), "V3": dict(rout=5.0), "V4": dict(w=1.0), "V5": dict(rsp="diemer20:sp-apr-p50"), "V6": dict(rsp="diemer20:sp-apr-p90"),
            "V7": dict(Mmin=1e12), "V8": dict(Mmin=1e14), "V9": dict(replace=True), "V10": dict(oneh=True)}

def mnfw(x): return np.log1p(x) - x / (1 + x)
def solve_x(y, S):
    """A(S, x) x = y with A = 1 - S / (1 + x)"""
    b = 1 - S - y; return 0.5 * (-b + np.sqrt(b * b + 4 * y))
def r_sp(M, z, model):
    """physical Mpc; M in Msun (200m). diemer20 masked masses fall back to more15 (counted by the caller via the flag)."""
    Mh = np.atleast_1d(M) * h; r1, _, _ = splashback.splashbackRadius(z, "200m", M=Mh, model="more15", statistic="mean")
    r1 = np.asarray(r1, float) / 1e3 / h; fb = np.zeros(len(Mh), bool)
    if model == "more15": return r1, fb
    _, rd = model.split(":"); r2, _, mask = splashback.splashbackRadius(z, "200m", M=Mh, model="diemer20", rspdef=rd)
    out = r1.copy(); mask = np.atleast_1d(mask)
    if len(np.atleast_1d(r2)) == mask.sum(): out[mask] = np.asarray(r2, float) / 1e3 / h
    fb = ~mask; return out, fb

def extra_profile(M, c, r200, rsp, foot, w=0.5, rout=2.0, z=0.0, b=None, replace=False, zero=False, calm_inside=False, n=240, a0=None):
    """for one host: radii r (physical Mpc) and the extra lensing mass dM(r) (Msun), from r_sp (or 0.02 r200 if calm_inside) to rout r_sp.
    Stirred source: NFW mass inside min(r, r_sp). S: smoothstep from r_sp to r_sp + w r_sp."""
    a0 = A0[foot] if a0 is None else a0; rs = r200 / c
    lo = 0.02 * r200 if calm_inside else rsp; r = np.geomspace(lo, rout * rsp, n)
    MN = M * mnfw(np.minimum(r, rsp) / rs) / mnfw(c)
    t = np.clip((r - rsp) / (w * rsp), 0, 1); S = np.ones_like(r) if calm_inside else t * t * (3 - 2 * t)
    y = G * MN * MSUN / (r * MPC) ** 2 / a0; x = solve_x(y, S); dM = (r * MPC) ** 2 * a0 * x / G / MSUN - MN
    if replace and not calm_inside:
        rr = r * (1 + z) * h; xi = cosmo.correlationFunction(np.clip(rr, 1e-3, 500), z)                   # comoving Mpc/h
        rho = FC * RHO0 * (1 + z) ** 3 * (1 + b * xi); shell = np.r_[0, np.cumsum(0.5 * (rho[1:] * r[1:] ** 2 + rho[:-1] * r[:-1] ** 2) * np.diff(r))] * 4 * math.pi
        dM = np.maximum(dM - shell, 0)
    if zero: dM = 0 * dM
    return r, dM

def u_nfw(k, c, R):
    """truncated NFW Fourier profile; k [1/Mpc comoving], R comoving Mpc"""
    s = R / c; q = np.outer(k, s); qc = q * (1 + c); si1, ci1 = sici(qc); si0, ci0 = sici(q)
    return (np.sin(q) * (si1 - si0) - np.sin(c * q) / qc + np.cos(q) * (ci1 - ci0)) / mnfw(c)

def R_table(foot, kk, zz, nM=161, **opt):
    """ln R on (z, k) for one footing and one set of choices"""
    o = dict(HEAD); o.update(opt); Mh = np.logspace(8, 16, nM); M = Mh / h; lnM = np.log(Mh); dl = lnM[1] - lnM[0]; out = np.zeros((len(zz), len(kk))); info = []
    for iz, z in enumerate(zz):
        nfn = mass_function.massFunction(Mh, z, mdef="200m", model="tinker08", q_out="dndlnM") * h ** 3     # per comoving Mpc^3 per ln M
        b = cbias.haloBias(Mh, z, "200m", model="tinker10"); c = concentration.concentration(Mh, "200m", z, model="diemer19")
        R200c = (3 * M / (4 * math.pi * 200 * RHO0)) ** (1 / 3); r200 = R200c / (1 + z)                   # comoving, physical Mpc
        um = u_nfw(kk, c, R200c); host = M >= o["Mmin"]; ux = np.zeros_like(um); dMt = np.zeros(nM); nfb = 0
        if host.any() and not o["zero"]:
            rsp, fb = r_sp(M[host], z, o["rsp"]); nfb = int(fb.sum())
            for j, i in enumerate(np.where(host)[0]):
                r, dM = extra_profile(M[i], c[i], r200[i], rsp[j], foot, o["w"], o["rout"], z, b[i], o["replace"], False, o["calm_inside"])
                dd = np.diff(dM); rm = 0.5 * (r[1:] + r[:-1]) * (1 + z); tot = dM[-1]
                if tot <= 0: continue
                dMt[i] = tot; ux[:, i] = (np.sinc(np.outer(kk, rm) / math.pi) * dd[None]).sum(1) / tot
        wgt = nfn * dl; Im = (wgt * b * M * um).sum(1) / RHO0; Ix = (wgt * b * dMt * ux).sum(1) / RHO0
        Acorr = 1 - (wgt * b * M).sum() / RHO0; Im = Im + Acorr                                             # missing low masses, matter only (u -> 1 there)
        if o["oneh"]: Ix = 0 * Ix
        P1m = (wgt * (M * um) ** 2).sum(1) / RHO0 ** 2; P1l = (wgt * (M * um + dMt * ux) ** 2).sum(1) / RHO0 ** 2
        Pl = cosmo.matterPowerSpectrum(kk / h, z) / h ** 3
        Pmm = P1m + Pl * Im ** 2; Pll = P1l + Pl * (Im + Ix) ** 2; out[iz] = np.log(Pll / Pmm)
        info.append(dict(z=float(z), fallback=nfb, Bx=float(Ix[0]), Pmm=Pmm))
    return out, info
