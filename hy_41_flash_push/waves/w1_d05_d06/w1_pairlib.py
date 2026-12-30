#!/usr/bin/env python3
"""Shared pair-term machinery for D05/D06 (ENV2 catalogue -> lensing response).

Definitions: FROZEN_CRITERIA.md section 2, with AMENDMENT_A1.md (the geometry correction:
an off-centre neighbour is an *azimuthally averaged ring*, not a spherical shell concentric
with the lens, so the pair signal is computed with the exact lens-plane ring average and is
carried into the model's 60-ring vector; the record's own spherical kernel L15 cannot
represent it and is kept only as the diagnostic of AMENDMENT_A1).

    dSigma_n(R) = (M_n/pi) / sqrt( [(R+Rp)^2 + s^2] [(R-Rp)^2 + s^2] ),   s^2 = dpar^2 + soft^2

with dpar the line-of-sight proper separation from the measured velocity offset
(dv/H(z_lens), Hubble flow) or 0 for the *maximum possible* bound, and soft = 30 kpc the
regulation of the R=Rp caustic by the neighbour's own size.

Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED;
footings never pooled.
"""
import os, sys, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[v] = "1"
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
EP = os.path.join(REPO, "closure_2026_12_28", "EVP1_every_part_at_once")
if EP not in sys.path:
    sys.path.insert(0, EP)
import evp1_lib as E

L = E.L
Z = np.load(os.path.join(L.HERE, "cache", "response.npz"))
CAT = np.load(os.path.join(HERE, "w1_catalogue.npz"))
RG, RR, IX = L.RG, L.RR, L.IX
L15, PTA, HOST, WL, HM = Z["L15"], Z["PTA"], Z["HOST"], Z["WL"], Z["HM"]
NODE, LGM = E.NODE, np.array(E.LI["LGM"])
EDGE = np.array(E.LI["EDGE"])
LINE_P7 = 73.68
LB = np.array([8.5, 10.3, 10.6, 10.8, 11.0])
LMS, GATE, LZ = CAT["lens_lms"], CAT["gate"].astype(bool), CAT["lens_z"]
PL, PMS, PRP, PDV = CAT["pair_lens"], CAT["pair_mstar"], CAT["pair_rp"], CAT["pair_dv"]
RMIN = 100.0            # kpc: a neighbour must be a separate object beyond the lens's own optical size.
CLEAN = PRP >= RMIN     # 11.8% of the raw frozen-cut pairs sit at R_p < 100 kpc (10% at R_p = 0:
                        # catalogue duplicates); they are not neighbours and are dropped here.
PL, PMS, PRP, PDV = PL[CLEAN], PMS[CLEAN], PRP[CLEAN], PDV[CLEAN]
BINS = np.where((LMS >= LB[0]) & (LMS < LB[-1]), np.digitize(LMS, LB) - 1, -1)
KNODE = np.clip(np.searchsorted(RG * 1e3, PRP), 0, 2999)
KEDGE = np.clip(np.searchsorted(EDGE, PRP), 0, len(EDGE) - 1)
RE = {f: {k: np.array(v, float) for k, v in E.LI["feet"][f]["resp"].items()} for f in E.FEET}
SYS = E.LI["SYS"]
IN = np.flatnonzero(np.isin(np.arange(60) % 15, np.where(RR <= .3)[0]))
PI = np.linalg.inv(L.COV[np.ix_(IN, IN)])
RL15 = RR * 1e6                                    # pc
HZ = 70. * np.sqrt(.2793 * (1 + LZ) ** 3 + 1 - .2793)
DPAR = PDV / HZ[PL] * 1e6                          # pc, |dv|/H(z) = line-of-sight proper separation
SOFT = 3e4                                         # pc, 30 kpc
DNB = 0.17                                         # dex, stars -> ordinary mass (EVP1's own dnb)

def m_ord_of(mstar):
    mstar = np.maximum(np.asarray(mstar, float), 1e6)
    mo = mstar / 0.5
    for _ in range(30):
        mo = mstar / E.share(mo)
    return mo

RMED = m_ord_of(10.0 ** LMS)
BINS7 = np.abs(np.log10(RMED)[:, None] - np.log10(NODE)[None, :]).argmin(1)

def neighbour_mass(variant, Pset, foot):
    """per-pair neighbour mass inside its own projected separation, Msun (FROZEN_CRITERIA 2.3)"""
    if variant == "N1":
        return 10.0 ** PMS
    mo = m_ord_of(10.0 ** PMS)
    if variant == "N2":
        return mo
    Q = Pset if variant == "N3" else dict(Pset, X0=np.inf)
    return mo + np.maximum(E.extra(mo, np.maximum(PRP, 1e-2), Q, foot, .03), 0.)

_GK = {}
def _geomk(geom):
    """geometry kernel (15 rings x n_pairs), unit neighbour mass: 1/(pi sqrt(A B)); cached"""
    if geom not in _GK:
        n = len(PRP)
        G = np.empty((15, n), "f4")
        dpar = np.zeros(n) if geom == "ring0" else DPAR
        s2 = (dpar ** 2 + SOFT ** 2).astype("f8")
        CH = 200000
        for i in range(0, n, CH):
            sl = slice(i, min(n, i + CH))
            A = (RL15[:, None] + PRP[None, sl]) ** 2 + s2[None, sl]
            B = (RL15[:, None] - PRP[None, sl]) ** 2 + s2[None, sl]
            G[:, sl] = (1.0 / np.pi) / np.sqrt(A * B)
        _GK[geom] = G
    return _GK[geom]

def delta_p7(Pset, foot, variant="N3", amp=1.0, geom="ring0", lenssel=None):
    """60-ring added dSigma from the catalogue's pairs (per-lens average in each of the four
    G11a lens-mass blocks). geom: ring0 (maximum possible), ringdv (measured dv), shell (L15)."""
    lsel = GATE if lenssel is None else lenssel
    mass = neighbour_mass(variant, Pset, foot)
    dm = np.zeros(60)
    for b in range(4):
        N = int((lsel & (BINS == b)).sum())
        if N == 0:
            continue
        kp = lsel[PL] & (BINS[PL] == b)
        if geom == "shell":
            h = np.bincount(KNODE[kp], weights=mass[kp], minlength=3000)
            dm[15 * b:15 * b + 15] = L15 @ np.diff(np.cumsum(h) / N, prepend=0.)
        else:
            dm[15 * b:15 * b + 15] = (_geomk(geom)[:, kp] @ mass[kp].astype("f8")) / N
    return amp * dm

def lone_delta(Pset, foot, variant="N3", amp=1.0, rmin=300.):
    """pair term for the lone stack, per unit lens ordinary mass, on the 23 EDGE radii.
    The lone response RE is built from spherically symmetric profiles, so the neighbour enters
    as its enclosed mass at R_p (the shell representation), which is the object RE consumes."""
    pairsel = PRP >= rmin
    mass = neighbour_mass(variant, Pset, foot)
    out = np.zeros((7, len(EDGE)))
    for b in range(7):
        N = int((BINS7 == b).sum())
        if N == 0:
            continue
        kp = pairsel & (BINS7[PL] == b)
        h = np.bincount(KEDGE[kp], weights=mass[kp], minlength=len(EDGE))
        out[b] = np.cumsum(h) / N / NODE[b]
    return amp * out

def base_of(Pset, foot):
    """the three expensive objects, computed once"""
    g, v = E.grade(Pset, foot, raw=True)
    return dict(g=g, v=v, m=E.light(Pset, foot), lone=E.lone(Pset, foot))

def p56_from(Pset, foot, dm, de, _b=None):
    """p5, p6 exactly as evp1_lib.grade computes them, with pair-term additions dm, de"""
    b = _b if _b is not None else base_of(Pset, foot)
    g, v = b["g"], b["v"]
    n01, n0, f0 = b["lone"]
    n01 += float((RE[foot]["near01"] * de).sum())
    n0 += float((RE[foot]["near0"] * de).sum())
    f0 += float((RE[foot]["far0"] * de).sum())
    Q = f0 / n0
    o = E.OBS[foot]; c = o["cov"]
    zs = (o["far"] - Q * o["near"]) / math.hypot(math.sqrt(c[1, 1] - 2 * Q * c[0, 1] + Q * Q * c[0, 0]), SYS)
    zh = (o["h"] - n01) / math.hypot(o["eh"], .12)
    mm = b["m"] + dm
    w = PI @ mm[IN]; nn = float(mm[IN] @ w); A = float(w @ L.DK[IN]) / nn
    zk = (A - 1) / math.hypot(nn ** -.5, .12)
    return max(abs(zh), abs(zk)) / 2, abs(zs) / 2, dict(near01=n01, near0=n0, far0=f0, Q=Q, A=A)

def grade_env(Pset, foot, variant="N3", geom="ring0"):
    """the nine computed rows with the pair term applied to p5, p6 and p7"""
    b = base_of(Pset, foot)
    dm = delta_p7(Pset, foot, variant, geom=geom)
    de = lone_delta(Pset, foot, variant)
    p5, p6, _ = p56_from(Pset, foot, dm, de, b)
    out = {k: float(b["g"][k]) for k in ("p1", "p2", "p3", "p4", "p5", "p6", "p7", "p8", "p19", "p1b")}
    out["p5"] = float(p5); out["p6"] = float(p6)
    out["p7"] = float(L.krr(b["m"] + dm)) / LINE_P7
    return out
