#!/usr/bin/env python3
"""CAG4 models (no data here). Per cluster, physical R [Mpc, h70 units of the data] -> Delta Sigma [M_sun pc^-2, h70 units].
form B: the record's predictor exec'd read-only through OCS1's ocs1_formb.py (F1, X2, X73 GC2_EXT_CODE, X30 r_ta, ZN1/ZN3 on ZN4 shapes "fs",
OTA1 wrapper); this file adds only (i) the footing argument passed to zn1_fn, (ii) Newton on baryons (the same baryon profile, no cold share),
(iii) the unit map between the record's distances (h 0.672, qd) and the data's h70 units.
LCDM: NFW closed form (Wright & Brainerd 2000) + linear two-halo term (Tinker 2010 bias), colossus, flat h 0.70, Omega_m 0.30 (the paper's cosmology).
kappa = 1/2 and X FITTED; cold dark energy is a gravitating field component, never a particle; not theory closed."""
import os, sys, math, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "OCS1_independent_outer_cluster_shear"))
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import ocs1_formb as F
_trap = F._trap
from colossus.cosmology import cosmology
from colossus.halo import concentration, mass_defs, mass_adv
from colossus.lss import bias as hbias
COSMO = cosmology.setCosmology("cag4_paper", params=dict(flat=True, H0=70.0, Om0=0.30, Ob0=0.048, sigma8=0.81, ns=0.965))
H = 0.70; G = 6.674e-11; MSUN = 1.989e30; MPC = 3.0857e22; PC = 3.0857e16; SIG = MSUN / PC ** 2
FOOT = {"canonical": 9.3603e-11, "alt": 1.132e-10}
# ---------------------------------------------------------------- form B and Newton on baryons (record's units), then mapped to h70
def _cold(pp, z, rule, foot):
    if not rule: return F.NZ["zn1_fn"](foot, "A_c2b_refit", pp, z)
    W = dict(F.NZ); W.update(OTA_CFG=dict(mode="rule", S=1.0, slope=None), NX={"MPC": F.MPC}, SLOPE=F.NS["GC2_SLOPE"]); exec(F.OTA_CODE, W)
    return W["zn1_fn"](foot, "A_c2b_refit", pp, z)
def _profile(Mg500, R500_mpc, z, fstar, mode, foot):
    """mode: 'ZN4' (record's graded chain), 'OTA1' (rule), 'NEWTON' (baryons only, Newtonian)."""
    NS = F.NS; NS["FSTAR_INJ"] = fstar
    Mb, Mbt = NS["_gc2_ext"](Mg500, R500_mpc, z, Mg500 * MSUN * (1 + fstar) * 3.0)
    if mode == "NEWTON": Mtot = Mb
    else:
        rta = NS["r_ta_com"](Mbt) / (1 + z); pp = dict(Mb=Mb, rta=rta, Mfair=NS["NAT_RRAT"] * Mbt, R500=R500_mpc)
        Mtot = Mb + _cold(pp, z, mode == "OTA1", foot)(F.RM)
    rho = np.gradient(Mtot, F.RM) / (4 * np.pi * F.RM ** 2)
    return NS["RF"].copy(), NS["dsig_from_sig"](NS["project_floor"](rho)) / F.KG_PC2
def formb_h70(R70, z, Mg500_cat, R500_cat_mpc, fstar, mode="ZN4", foot="canonical", units="h0672"):
    """catalogue (h 0.70, Om 0.3) gas mass and R500 -> record's distances (x qd^2.5, x qd), profile there, then back to the data's h70 units:
    R_rec = R70 qd, DeltaSigma_70 = DeltaSigma_rec qd (Sigma_crit scales as 1 / distance). units='h070': no map (bracket)."""
    q = F.qd(z, 0.672) if units == "h0672" else 1.0
    Rp, ds = _profile(Mg500_cat * q ** 2.5, R500_cat_mpc * q, z, fstar, mode, foot)
    return F.dsig_at(Rp, np.asarray(R70) * q, ds) * q
# ---------------------------------------------------------------- LCDM
def nfw_ds(R, M200, c, z):
    """closed-form NFW Delta Sigma, physical R [Mpc], M200c [M_sun] (h70 units), z; M_sun / pc^2."""
    rho_c = COSMO.rho_c(z) * H ** 2 * MSUN / (1e-3 * MPC) ** 3
    r200 = (3 * M200 * MSUN / (4 * np.pi * 200 * rho_c)) ** (1 / 3); rs = r200 / c
    dc = 200 / 3 * c ** 3 / (np.log(1 + c) - c / (1 + c)); x = np.atleast_1d(np.asarray(R, float)) * MPC / rs
    o = np.empty_like(x); a = x < 1 - 1e-6; b = x > 1 + 1e-6; e = ~(a | b)
    xa = x[a]; ta = np.arctanh(np.sqrt((1 - xa) / (1 + xa)))
    o[a] = 8 * ta / (xa ** 2 * np.sqrt(1 - xa ** 2)) + 4 / xa ** 2 * np.log(xa / 2) - 2 / (xa ** 2 - 1) + 4 * ta / ((xa ** 2 - 1) * np.sqrt(1 - xa ** 2))
    xb = x[b]; tb = np.arctan(np.sqrt((xb - 1) / (1 + xb)))
    o[b] = 8 * tb / (xb ** 2 * np.sqrt(xb ** 2 - 1)) + 4 / xb ** 2 * np.log(xb / 2) - 2 / (xb ** 2 - 1) + 4 * tb / ((xb ** 2 - 1) ** 1.5)
    o[e] = 10 / 3 + 4 * np.log(0.5)
    return rs * dc * rho_c * o / SIG
_LIN = {}
def ds_lin(R, z):
    """linear matter Delta Sigma per unit bias, physical R [Mpc] -> M_sun / pc^2 physical (projection to +-150 Mpc/h comoving)."""
    zk = round(float(z), 3)
    if zk not in _LIN:
        h = COSMO.h; Rc = np.logspace(-2, 2, 160); pi = np.r_[0, np.logspace(-3, np.log10(150.0), 600)]
        r = np.sqrt(Rc[:, None] ** 2 + pi[None, :] ** 2); xi = COSMO.correlationFunction(r.ravel(), zk).reshape(r.shape)
        Sig = 2 * COSMO.rho_m(0) * 1e9 * _trap(xi, pi, axis=1)
        cum = np.r_[0.5 * Sig[0] * Rc[0] ** 2, 0.5 * Sig[0] * Rc[0] ** 2 + np.cumsum(0.5 * (Sig[1:] * Rc[1:] + Sig[:-1] * Rc[:-1]) * np.diff(Rc))]
        _LIN[zk] = (Rc, (2 * cum / Rc ** 2 - Sig) * h * (1 + zk) ** 2 / 1e12)
    Rc, ds = _LIN[zk]; return np.interp(np.log(np.asarray(R) * (1 + zk) * COSMO.h), np.log(Rc), ds)
def lcdm_m500(R, M500, z, twoh=True, cmodel="diemer19"):
    """NFW from M500c with a c(M) model + Tinker10 two-halo; M500 in M_sun (h70)."""
    Mh = M500 * H
    M200h, _, c200 = mass_adv.changeMassDefinitionCModel(Mh, z, "500c", "200c", c_model=cmodel)
    one = nfw_ds(R, M200h / H, c200, z)
    if not twoh: return one
    M200m = mass_defs.changeMassDefinition(M200h, c200, z, "200c", "200m")[0]
    return one + hbias.haloBias(M200m, z, "200m", model="tinker10") * ds_lin(R, z)
def lcdm_m200c(R, M200, c200, z, twoh=False):
    one = nfw_ds(R, M200, c200, z)
    if not twoh: return one
    M200m = mass_defs.changeMassDefinition(M200 * H, c200, z, "200c", "200m")[0]
    return one + hbias.haloBias(M200m, z, "200m", model="tinker10") * ds_lin(R, z)
# ---------------------------------------------------------------- lensing weights per cluster (frozen proxy; equal weights as bracket)
def src_weights(zl):
    """per-physical-area weight of a cluster in a fixed-R stack: n_bg(z_l) <Sigma_cr^-1>^2 / D_A(z_l)^2.
    Source n(z): Smail alpha 2, beta 1.5, mean 1.0; background cut z_s > z_l + 0.3 (proxy for the P(z > z_l + 0.1) > 0.98 cut)."""
    zs = np.linspace(0.01, 4.0, 800); z0 = 1.0 / 1.505; nz = zs ** 2 * np.exp(-(zs / z0) ** 1.5); nz /= _trap(nz, zs)
    out = []
    for z in np.atleast_1d(zl):
        m = zs > z + 0.3; Dl = COSMO.angularDiameterDistance(z) / H; Ds = np.array([COSMO.angularDiameterDistance(s) / H for s in zs[m]])
        Dls = Ds - Dl * (1 + z) / (1 + zs[m])   # flat: D_ls = D_s - (1+z_l)/(1+z_s) D_l
        sinv = _trap(nz[m] * Dl * Dls / Ds, zs[m]) / _trap(nz[m], zs[m])   # proportional to <Sigma_cr^-1>
        nb = _trap(nz[m], zs[m]); out.append((nb, nb * sinv ** 2 / Dl ** 2))
    return np.array(out)
