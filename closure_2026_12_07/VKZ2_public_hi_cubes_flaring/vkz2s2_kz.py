"""VKZ2 stage 2, criteria K: vertical force K_z(R, z) of the exact AQUAL field (QX4 aqual.solve, mu = x/(1+x), i.e. the
law) and of GR halos (NFW / ISO, homoeoidal q = 1, 0.7, 0.6, 0.5) fitted to the SPARC curve on the same Newtonian
baryons; hydrostatic HI heights; chi^2 and words. QX4 / QX8 are imported read-only. kappa = 1/2 FITTED. Adopts nothing.
"""
import os, sys, math
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import least_squares, nnls

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_06", "QX8_sparc_exact_field"))
import qx8 as Q8                                                              # noqa: E402 (read-only)
A = Q8.A
G = A.G
FOOT = dict(canonical=9.3603e-11, alt=1.1312e-10)
UPS_D, UPS_B = 0.5, 0.7
GRID = (480, 96)
QS = (1.0, 0.7, 0.6, 0.5)
FAMS = ("NFW", "ISO")
ZG = np.concatenate([[0.0], np.geomspace(1e-3, 6.0, 600)])


def galaxy(name):
    for q in Q8.load_sparc():
        if q["name"] == name:
            return q
    raise KeyError(name)


def components(q, g, dep, hgas):
    """QX8 components with the gas layer Gaussian of dispersion hgas(R) [kpc] (callable)."""
    R = q["R"]; Rd = max(q["meta"]["Rdisk"], 0.05); zd = 0.196 * Rd ** 0.633; Rl = R[-1]
    SB = np.asarray(q["SBd"], float) * 1e6
    pos = SB > 0
    if pos.sum() >= 2:
        lR, lS = R[pos], np.log(SB[pos])
        def Sig(Rx):
            inner = np.interp(Rx, lR, lS, left=lS[0], right=lS[-1])
            out = lS[-1] - (Rx - lR[-1]) / Rd
            v = np.where(Rx <= lR[-1], inner, out)
            return np.where(Rx <= lR[-1] + 6 * Rd, np.exp(v), 0.0)
        Md = dep(lambda Rx, z: Sig(Rx) * np.exp(-np.abs(z) / zd) / (2 * zd))
    else:
        Md = np.zeros((g.nr, g.nt))
    Vb = np.asarray(q["Vbul"], float)
    if np.any(Vb > 0):
        Mr = np.maximum.accumulate(np.maximum(Vb ** 2 * R / G, 0.0))
        rr = np.concatenate([[0.0], R]); MM = np.concatenate([[0.0], Mr])
        rho_s = np.zeros(len(R) + 1); rho_s[1:] = np.diff(MM) / (4 / 3 * np.pi * np.diff(rr ** 3))
        def rho_b(Rx, z):
            r = np.sqrt(Rx * Rx + z * z); k = np.searchsorted(rr, r, side="right")
            out = np.where(k < len(rr), rho_s[np.minimum(k, len(rr) - 1)], 0.0)
            return np.where(r <= rr[-1], out, 0.0)
        Mb = dep(rho_b)
    else:
        Mb = np.zeros((g.nr, g.nt))
    edges = np.concatenate([[0.0], np.sqrt(R[:-1] * R[1:]), [1.1 * Rl]])
    lu = Q8.spla.splu(A.assemble(g, np.zeros((g.nr, g.nt)), 1.0, True).tocsc())
    nsolve = lambda M: lu.solve(4 * np.pi * G * M.ravel()).reshape(g.nr, g.nt)
    basis, Mann = [], []
    for k in range(len(edges) - 1):
        a, b = edges[k], edges[k + 1]
        def rho(Rx, z, a=a, b=b):
            h = np.maximum(hgas(Rx), 0.02)
            return ((Rx >= a) & (Rx < b)) / (np.pi * (b * b - a * a)) * np.exp(-0.5 * (z / h) ** 2) / (math.sqrt(2 * math.pi) * h)
        Mk = dep(rho); Mann.append(Mk); basis.append(Q8.vc2(g, nsolve(Mk), R))
    B = np.array(basis).T; y = np.sign(q["Vgas"]) * q["Vgas"] ** 2
    if np.any(y > 0):
        cn = np.maximum(np.linalg.norm(B, axis=0), 1e-300)
        try:
            ws_, _ = nnls(B / cn, y, maxiter=200 * B.shape[1])
        except RuntimeError:
            from scipy.optimize import lsq_linear
            ws_ = lsq_linear(B / cn, y, bounds=(0, np.inf)).x
        wts = ws_ / cn
    else:
        wts = np.zeros(B.shape[1])
    Mg = np.tensordot(wts, np.array(Mann), axes=1)
    M = Mg + UPS_D * Md + UPS_B * Mb
    vb2 = Q8.vc2(g, nsolve(M), R)
    return dict(M=M, vb2=vb2, lu=lu)


def kz_interp(g, Phi):
    gr, gt = A._gradients(g, Phi)
    Kz = gr * np.cos(g.tc)[None, :] - gt * np.sin(g.tc)[None, :]
    th = np.append(g.tc, 0.5 * np.pi); K = np.hstack([Kz, np.zeros((g.nr, 1))])
    f = RegularGridInterpolator((g.xc, th), K, bounds_error=False, fill_value=None)
    def kz(R, z):
        R = np.asarray(R, float); z = np.asarray(z, float)
        r = np.sqrt(R * R + z * z); t = np.arccos(np.clip(z / np.maximum(r, 1e-12), -1, 1))
        x = np.clip(np.log(np.maximum(r, 1e-12)), g.xc[0], g.xc[-1])
        return f(np.stack([x, np.clip(t, g.tc[0], 0.5 * np.pi)], -1))
    return kz


def make_grid(q, nrnt=GRID):
    return A.Grid(0.02 * q["R"][0], 300.0 * q["R"][-1], *nrnt, p=2.0)


def fields(q, hgas, nrnt=GRID, foots=("canonical", "alt")):
    g = make_grid(q, nrnt); dep = Q8.Dep(g)
    comp = components(q, g, dep, hgas)
    PhiN = comp["lu"].solve(4 * np.pi * G * comp["M"].ravel()).reshape(g.nr, g.nt)
    out = dict(newton=kz_interp(g, PhiN), vb2=comp["vb2"])
    Phi0 = PhiN
    for ft in foots:
        Phi, res, it = A.solve(g, comp["M"], A.a0_kpc(FOOT[ft]), tol=1e-7, maxit=400, Phi0=Phi0)
        out[ft] = kz_interp(g, Phi); out[ft + "_res"] = float(res)
        out[ft + "_vc2"] = Q8.vc2(g, Phi, q["R"])
    return out


# ------------------------------------------------------------------ halos (BT 2.140 homoeoids, oblate a3 = q)
TN, TW = np.polynomial.legendre.leggauss(256)
TN = 0.5 * (TN + 1); TW = 0.5 * TW
UU = TN ** 2; DU = 2 * TN * TW                                                   # u = t^2


def rho_h(fam, m, lr, ls):
    rs = math.exp(ls); r0 = math.exp(lr)
    x = np.maximum(m / rs, 1e-9)
    return r0 / (x * (1 + x) ** 2) if fam == "NFW" else r0 / (1 + x * x)


def halo_v2(fam, prm, q, R):
    R = np.atleast_1d(R)[:, None]
    m = np.sqrt(R * R * UU[None, :])
    I = np.sum(rho_h(fam, m, *prm) * np.sqrt(UU)[None, :] / np.sqrt(1 - UU + q * q * UU)[None, :] * DU[None, :], axis=1)
    return 2 * np.pi * G * q * R[:, 0] ** 2 * I


def halo_kz(fam, prm, q, R, z):
    R = np.atleast_1d(R).astype(float); z = np.atleast_1d(z).astype(float)
    Rb, zb = np.broadcast_arrays(R, z)
    den = (1 - UU + q * q * UU)
    m2 = Rb[..., None] ** 2 * UU + zb[..., None] ** 2 * UU / den
    I = np.sum(rho_h(fam, np.sqrt(m2), *prm) * np.sqrt(UU) / den ** 1.5 * DU, axis=-1)
    return 2 * np.pi * G * q * zb * I


def fit_halo(q_gal, vb2, fam, q):
    R = q_gal["R"]; V = q_gal["Vobs"]; e = np.maximum(q_gal["eV"], 1.0)
    def res(p):
        v2 = vb2 + halo_v2(fam, p, q, R)
        return (np.sqrt(np.maximum(v2, 0)) - V) / e
    best = None
    for ls0 in (math.log(2.0), math.log(10.0), math.log(40.0)):
        for lr0 in (math.log(1e6), math.log(1e7), math.log(1e8)):
            r = least_squares(res, [lr0, ls0], bounds=([math.log(1e2), math.log(0.1)], [math.log(1e12), math.log(500.0)]))
            if best is None or r.cost < best.cost:
                best = r
    return best.x, float(2 * best.cost)


# ------------------------------------------------------------------ hydrostatics
def h_pred(kzfun, R, s):
    K = np.maximum(kzfun(np.full_like(ZG, R), ZG), 0.0)
    Psi = np.concatenate([[0.0], np.cumsum(0.5 * (K[1:] + K[:-1]) * np.diff(ZG))])
    rho = np.exp(-(Psi - Psi[0]) / (s * s))
    return math.sqrt(np.trapz(ZG * ZG * rho, ZG) / np.trapz(rho, ZG))


def model_kzs(q_gal, F, foots=("canonical", "alt")):
    """dict name -> K_z(R, z) callable, plus halo fit info."""
    out = {ft: F[ft] for ft in foots}
    info = {}
    for fam in FAMS:
        for qq in QS:
            prm, c2 = fit_halo(q_gal, F["vb2"], fam, qq)
            name = f"{fam}_q{qq:.1f}"
            out[name] = (lambda R, z, fam=fam, prm=prm, qq=qq: F["newton"](R, z) + halo_kz(fam, prm, qq, R, z))
            info[name] = dict(prm=[float(x) for x in prm], chi2_rc=c2)
    return out, info


def chi2_model(kzfun, Rk, hobs, sobs, eh, es, snt):
    hp = np.array([h_pred(kzfun, R, math.sqrt(s * s + snt * snt)) for R, s in zip(Rk, sobs)])
    hp2 = np.array([h_pred(kzfun, R, math.sqrt((s + 0.5) ** 2 + snt * snt)) for R, s in zip(Rk, sobs)])
    dh = (hp2 - hp) / 0.5
    return float(np.sum((hobs - hp) ** 2 / (eh ** 2 + (dh * es) ** 2))), hp


def grade(kzs, Rk, hobs, sobs, eh, es, foot):
    """Readings A and B for AQUAL (footing) and the 8 halos. Returns dict of chi2 and words."""
    names = [n for n in kzs if n.startswith(("NFW", "ISO"))]
    res = {}
    for rd in ("A", "B"):
        chis, hps = {}, {}
        for n in [foot] + names:
            if rd == "A":
                chis[n], hp = chi2_model(kzs[n], Rk, hobs, sobs, eh, es, 0.0)
                hps[n] = hp.tolist()                                         # reported only, not used by any word
            else:
                chis[n] = min(chi2_model(kzs[n], Rk, hobs, sobs, eh, es, sn)[0] for sn in np.arange(0.0, 8.01, 0.5))
        D = {n: chis[n] - chis[foot] for n in names}
        res[rd] = dict(chi2=chis, Delta=D, **({"h_pred": hps} if rd == "A" else {}))
    return res


def word(Dmin, Dsph, line=9.0):
    if Dmin >= line:
        return "AQUAL PREFERRED"
    if Dmin <= -line:
        return "HALO PREFERRED"
    if Dsph >= line:
        return "DEGENERATE (WITH OBLATE HALOS)"
    return "DEGENERATE"


def final_word(DA, DB, line=9.0):
    def mins(D):
        return min(D.values()), min(v for n, v in D.items() if n.endswith("q1.0"))
    wA = word(*mins(DA), line); wB = word(*mins(DB), line)
    base = lambda w: w.split(" (")[0]
    if base(wA) == base(wB):
        return wA, wA, wB
    return "DEGENERATE (NON-THERMAL PRESSURE)", wA, wB
