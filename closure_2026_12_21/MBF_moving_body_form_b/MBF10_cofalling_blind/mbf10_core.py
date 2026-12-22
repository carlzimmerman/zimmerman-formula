"""MBF10 co-falling blind: copy of MBF6 hosted blind core (grid, operators, Newton), extended with a chord Newton solver and the S-COF construction.

Axisymmetric finite-volume grid in (ln r, theta). Units: a0 = 1, G M_b = 1, length r_M = sqrt(G M_b / a0),
time T = sqrt(r_M / a0). Densities are carried as s = 4 pi G rho (units a0 / r_M); a charge in units of M_b is
q = (1/4 pi) * sum(s V).

Equations (weak field of the action, mu_K = 0; see RESULT.md section 1):
  hold     div[ k_h(|grad Xi|) grad Xi ] = s_tau,       k_h = 1 - mu = (1 + eps x)/(1 + x)
  AQUAL    div[ k_a(|grad psi|) grad psi ] = s_b,        k_a = mu = (1 - eps) x/(1 + x)   (line 47, static)
  Poisson  lap phi = s_b + s_tau
eps = 1e-4 keeps the hold flux unbounded (the exact law saturates it at a0); k_h + k_a = 1 exactly so the discrete
held state (Xi = phi = psi) is exact.
"""
import numpy as np
import os
import scipy.sparse as sp
import scipy.sparse.linalg as spla

GM_SUN = 1.32712440018e20
AU = 1.495978707e11
PC = 3.0856775814913673e16
KPC = 1e3 * PC
YR = 3.15576e7
G_SI = 6.67430e-11
FOOT = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
EPS = float(os.environ.get('MBF10_EPS', '1e-4'))   # MBF6's 1e-4; other values only for the information check (DEPARTURES)


def k_hold(E):
    return (1.0 + EPS * E) / (1.0 + E), (EPS - 1.0) / (1.0 + E) ** 2


def k_aqual(E):
    return (1.0 - EPS) * E / (1.0 + E), (1.0 - EPS) / (1.0 + E) ** 2


def k_pois(E):
    return np.ones_like(E), np.zeros_like(E)


def law_g(gN):
    """Spherical simple-mu law with the eps regularisation: (1-eps) g^2/(1+g) = gN."""
    gN = np.asarray(gN, float)
    return (gN + np.sqrt(gN ** 2 + 4.0 * (1.0 - EPS) * gN)) / (2.0 * (1.0 - EPS))


class Grid:
    def __init__(s, r_in, r_out, nr, nth):
        s.nr, s.nth = nr, nth
        s.le = np.linspace(np.log(r_in), np.log(r_out), nr + 1)
        s.re = np.exp(s.le)
        s.lc = 0.5 * (s.le[:-1] + s.le[1:])
        s.rc = np.exp(s.lc)
        s.dln = s.le[1] - s.le[0]
        s.te = np.linspace(0.0, np.pi, nth + 1)
        s.tc = 0.5 * (s.te[:-1] + s.te[1:])
        s.dth = s.te[1] - s.te[0]
        dcos = np.cos(s.te[:-1]) - np.cos(s.te[1:])
        s.dcos = dcos
        s.V = (2 * np.pi / 3) * (s.re[1:] ** 3 - s.re[:-1] ** 3)[:, None] * dcos[None, :]
        s.Ar = 2 * np.pi * (s.re ** 2)[:, None] * dcos[None, :]
        s.At = np.pi * np.sin(s.te)[None, :] * (s.re[1:] ** 2 - s.re[:-1] ** 2)[:, None]
        s.drc = s.rc[1:] - s.rc[:-1]
        s.drout = s.re[-1] - s.rc[-1]
        s.RR = s.rc[:, None] * np.sin(s.tc)[None, :]
        s.ZZ = s.rc[:, None] * np.cos(s.tc)[None, :]
        s.N = nr * nth
        s.idx = np.arange(s.N).reshape(nr, nth)

    # ---------------------------------------------------------------- gradients
    def grads(s, u, uout):
        Gr = np.empty_like(u)
        Gr[1:-1] = (u[2:] - u[:-2]) / (s.rc[2:] - s.rc[:-2])[:, None]
        Gr[0] = (u[1] - u[0]) / (s.rc[1] - s.rc[0])
        Gr[-1] = (uout - u[-2]) / (s.re[-1] - s.rc[-2])
        up = np.concatenate([u[:, :1], u, u[:, -1:]], axis=1)
        Gt = (up[:, 2:] - up[:, :-2]) / (s.rc[:, None] * 2 * s.dth)
        Er_f = (u[1:] - u[:-1]) / s.drc[:, None]
        Et_f = 0.5 * (Gt[1:] + Gt[:-1])
        Er_o = (uout - u[-1]) / s.drout
        uop = np.concatenate([uout[:1], uout, uout[-1:]])
        Et_o = 0.5 * (Gt[-1] + (uop[2:] - uop[:-2]) / (s.re[-1] * 2 * s.dth))
        Et_t = (u[:, 1:] - u[:, :-1]) / (s.rc[:, None] * s.dth)
        Er_t = 0.5 * (Gr[:, 1:] + Gr[:, :-1])
        return Gr, Gt, Er_f, Et_f, Er_o, Et_o, Et_t, Er_t

    def resid_jac(s, u, uout, kfun, src_V, flux_in, want_jac=True):
        Gr, Gt, Er_f, Et_f, Er_o, Et_o, Et_t, Er_t = s.grads(u, uout)
        nr, nth = s.nr, s.nth
        E_f = np.sqrt(Er_f ** 2 + Et_f ** 2) + 1e-300
        k_f, dk_f = kfun(E_f)
        F_f = k_f * Er_f * s.Ar[1:-1]
        E_o = np.sqrt(Er_o ** 2 + Et_o ** 2) + 1e-300
        k_o, dk_o = kfun(E_o)
        F_o = k_o * Er_o * s.Ar[-1]
        E_t = np.sqrt(Et_t ** 2 + Er_t ** 2) + 1e-300
        k_t, dk_t = kfun(E_t)
        F_t = k_t * Et_t * s.At[:, 1:-1]
        R = np.zeros((nr, nth))
        R[:-1] += F_f
        R[1:] -= F_f
        R[-1] += F_o
        R[0] -= flux_in
        R[:, :-1] += F_t
        R[:, 1:] -= F_t
        R -= src_V
        if not want_jac:
            return R, None
        fl = 1e-10
        D_f = np.maximum(k_f + dk_f * Er_f ** 2 / E_f, fl) * s.Ar[1:-1] / s.drc[:, None]
        D_o = np.maximum(k_o + dk_o * Er_o ** 2 / E_o, fl) * s.Ar[-1] / s.drout
        D_t = np.maximum(k_t + dk_t * Et_t ** 2 / E_t, fl) * s.At[:, 1:-1] / (s.rc[:, None] * s.dth)
        I = s.idx
        rows, cols, vals = [], [], []
        a = I[:-1].ravel(); b = I[1:].ravel(); d = D_f.ravel()
        rows += [a, a, b, b]; cols += [a, b, b, a]; vals += [-d, d, -d, d]
        a = I[-1]
        rows.append(a); cols.append(a); vals.append(-D_o)
        a = I[:, :-1].ravel(); b = I[:, 1:].ravel(); d = D_t.ravel()
        rows += [a, a, b, b]; cols += [a, b, b, a]; vals += [-d, d, -d, d]
        # cross terms: dF/dE_t * dE_t/du (tangential components interpolated from cell-centred gradients)
        nr, nth = s.nr, s.nth
        jj = np.arange(nth); jp = np.minimum(jj + 1, nth - 1); jm = np.maximum(jj - 1, 0)
        # interior r-faces: E_t = 0.5 (Gt[i] + Gt[i+1])
        C = (dk_f * Er_f * Et_f / E_f) * s.Ar[1:-1]                       # (nr-1, nth)
        ii = np.arange(nr - 1)[:, None] * np.ones(nth, int)[None, :]
        Jg = np.ones(nr - 1, int)[:, None] * jj[None, :]
        for (di, rsel) in ((0, s.rc[:-1]), (1, s.rc[1:])):
            cf = 0.5 / (2 * rsel[:, None] * s.dth) * C
            for (jsel, sg) in ((jp, 1.0), (jm, -1.0)):
                m = I[ii + di, jsel[Jg]].ravel()
                a = I[ii, Jg].ravel(); b = I[ii + 1, Jg].ravel()
                rows += [a, b]; cols += [m, m]; vals += [sg * cf.ravel(), -sg * cf.ravel()]
        # outer r-face: E_t = 0.5 (Gt[nr-1] + fixed)
        Co = (dk_o * Er_o * Et_o / E_o) * s.Ar[-1]
        cf = 0.5 / (2 * s.rc[-1] * s.dth) * Co
        for (jsel, sg) in ((jp, 1.0), (jm, -1.0)):
            rows.append(I[-1]); cols.append(I[-1, jsel]); vals.append(sg * cf)
        # theta faces: E_r = 0.5 (Gr[:, j] + Gr[:, j+1])
        Ct = (dk_t * Et_t * Er_t / E_t) * s.At[:, 1:-1]                    # (nr, nth-1)
        jt = np.arange(nth - 1)
        # stencil of the cell-centred radial gradient Gr (same as in grads): plus and minus neighbours per row
        ip = np.arange(nr) + 1; imn = np.arange(nr) - 1
        cpl = np.zeros(nr); cmi = np.zeros(nr)
        cpl[1:-1] = 1.0 / (s.rc[2:] - s.rc[:-2]); cmi[1:-1] = -cpl[1:-1]
        ip[0], imn[0] = 1, 0
        cpl[0] = 1.0 / (s.rc[1] - s.rc[0]); cmi[0] = -cpl[0]
        ip[-1], imn[-1] = nr - 1, nr - 2
        cpl[-1] = 0.0; cmi[-1] = -1.0 / (s.re[-1] - s.rc[-2])
        ra = I[:, :-1].ravel(); rb = I[:, 1:].ravel()
        for dj in (0, 1):
            for (iarr, carr) in ((ip, cpl), (imn, cmi)):
                cf = (0.5 * carr[:, None] * Ct).ravel()
                m = I[iarr[:, None], (jt + dj)[None, :]].ravel()
                rows += [ra, rb]; cols += [m, m]; vals += [cf, -cf]
        J = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                          shape=(s.N, s.N))
        return R, J

    def newton(s, u0, uout, kfun, src_V, flux_in, tol=1e-9, maxit=60, floor=1e-7):
        """Newton with the full flux Jacobian and backtracking; stops at tol or when it stalls below floor
        (round-off floor of the L1 relative residual is about 1e-8 on these grids)."""
        u = u0.copy()
        R, J = s.resid_jac(u, uout, kfun, src_V, flux_in)
        scale = np.abs(src_V).sum() + np.abs(flux_in).sum() + 1e-300
        nrm = np.abs(R).sum() / scale
        it = 0
        prev = np.inf
        while nrm > tol and it < maxit and not (nrm < floor and nrm > 0.5 * prev):
            prev = nrm
            du = spla.spsolve(J, -R.ravel()).reshape(u.shape)
            alpha = 1.0
            while True:
                un = u + alpha * du
                Rn, _ = s.resid_jac(un, uout, kfun, src_V, flux_in, want_jac=False)
                nn = np.abs(Rn).sum() / scale
                if nn < nrm or alpha < 1e-6:
                    break
                alpha *= 0.5
            u = un
            it += 1
            R, J = s.resid_jac(u, uout, kfun, src_V, flux_in)
            nrm = np.abs(R).sum() / scale
        return u, nrm, it

    def flux_sum(s, u, uout, kfun, flux_in):
        R, _ = s.resid_jac(u, uout, kfun, np.zeros((s.nr, s.nth)), flux_in, want_jac=False)
        return R

    def poisson_lu(s):
        _, J = s.resid_jac(np.zeros((s.nr, s.nth)), np.zeros(s.nth), k_pois,
                           np.zeros((s.nr, s.nth)), np.zeros(s.nth))
        return spla.splu(J)

    # ---------------------------------------------------------------- particles
    def cic_weights(s, r, th):
        fi = (np.log(r) - s.lc[0]) / s.dln
        i0 = np.floor(fi).astype(int)
        di = fi - i0
        fj = (th - s.tc[0]) / s.dth
        j0 = np.floor(fj).astype(int)
        dj = fj - j0
        i1 = np.clip(i0 + 1, 0, s.nr - 1); i0c = np.clip(i0, 0, s.nr - 1)
        j1 = np.clip(j0 + 1, 0, s.nth - 1); j0c = np.clip(j0, 0, s.nth - 1)
        di = np.clip(di, 0, 1); dj = np.clip(dj, 0, 1)
        idx = np.stack([i0c * s.nth + j0c, i1 * s.nth + j0c, i0c * s.nth + j1, i1 * s.nth + j1])
        w = np.stack([(1 - di) * (1 - dj), di * (1 - dj), (1 - di) * dj, di * dj])
        return idx, w

    def deposit(s, idx, w, q):
        return np.bincount(idx.ravel(), weights=(w * q[None, :]).ravel(), minlength=s.N).reshape(s.nr, s.nth)

    def interp(s, idx, w, f):
        return (f.ravel()[idx] * w).sum(axis=0)

    def ngp(s, r, th):
        i = np.clip(np.rint((np.log(r) - s.lc[0]) / s.dln).astype(int), 0, s.nr - 1)
        j = np.clip(np.rint((th - s.tc[0]) / s.dth).astype(int), 0, s.nth - 1)
        return i * s.nth + j

    def enclosed(s, sV_total, q_in, radii):
        """Charge (units M_b) within spheres of the given radii; linear in r^3 inside a shell."""
        shell = sV_total.sum(axis=1) / (4 * np.pi)
        cum = np.concatenate([[0.0], np.cumsum(shell)]) + q_in
        out = []
        for rr in np.atleast_1d(radii):
            i = np.searchsorted(s.re, rr) - 1
            i = min(max(i, 0), s.nr - 1)
            fr = (rr ** 3 - s.re[i] ** 3) / (s.re[i + 1] ** 3 - s.re[i] ** 3)
            out.append(cum[i] + fr * shell[i])
        return np.array(out)


def plummer_m(r, a):
    return r ** 3 / (r ** 2 + a ** 2) ** 1.5


def setup_body(body, footing):
    """Physical set-up in code units. Returns a dict."""
    a0 = FOOT[footing]
    if body == 'WB':
        GM = 1.5 * GM_SUN
        g_ext = 1.778e-10
        w = 229.8e3
        rM = np.sqrt(GM / a0)
        d = dict(kind='point', a_pl=None, x_e=g_ext / a0, w=w / np.sqrt(a0 * rM),
                 radii_phys=[2e3 * AU, 5e3 * AU, 10e3 * AU, 20e3 * AU],
                 radii_names=['2kAU', '5kAU', '10kAU', '20kAU'],
                 r_in=0.01, r_out=1000.0, nr=100, nth=48, r_fz=0.2, r_pmax=200.0, t_end=20.0,
                 R_GC_kpc=8.2)
    elif body == 'PAL4':
        GM = 1.53e4 * GM_SUN
        x_e = {'canonical': 0.092, 'alt': 0.084}[footing]
        w = 152e3
        rM = np.sqrt(GM / a0)
        r_h = 15.9 * PC
        a_pl = (r_h / rM) * np.sqrt(2 ** (2 / 3) - 1)     # Plummer: r_h(3D half-mass) = a / sqrt(2^(2/3) - 1)
        d = dict(kind='plummer', a_pl=a_pl, x_e=x_e, w=w / np.sqrt(a0 * rM),
                 radii_phys=[r_h], radii_names=['r_h'],
                 r_in=0.01, r_out=2000.0, nr=106, nth=48, r_fz=0.05, r_pmax=300.0, t_end=30.0,
                 R_GC_kpc=104.0)
    else:
        raise ValueError(body)
    d.update(body=body, footing=footing, a0=a0, GM=GM, rM=rM, T=np.sqrt(rM / a0))
    d['radii'] = [r / rM for r in d['radii_phys']]
    return d


def m_enc(cfg, r):
    if cfg['kind'] == 'point':
        return np.ones_like(np.asarray(r, float))
    return plummer_m(np.asarray(r, float), cfg['a_pl'])


def q_iso(cfg, r):
    """Isolated held charge within r (units M_b): r^2 (g - g_N), spherical, simple-mu law."""
    r = np.asarray(r, float)
    gN = m_enc(cfg, r) / r ** 2
    return r ** 2 * (law_g(gN) - gN)


def static_efe(cfg, grid=None, verbose=True):
    """Static held EFE solution (line-47 law, uniform external field along +z towards the host)."""
    g = grid or Grid(cfg['r_in'], cfg['r_out'], cfg['nr'], cfg['nth'])
    x_e = cfg['x_e']
    mu_e = (1 - EPS) * x_e / (1 + x_e)
    L_e = 1.0 / (1.0 + x_e)
    Ro = g.re[-1] * np.sin(g.tc); Zo = g.re[-1] * np.cos(g.tc)
    uout = -x_e * Zo - 1.0 / (mu_e * np.sqrt(1 + L_e) * np.sqrt(Ro ** 2 + Zo ** 2 / (1 + L_e)))
    # baryons on the grid
    if cfg['kind'] == 'point':
        s_b = np.zeros((g.nr, g.nth))
        m_in = 1.0
    else:
        a = cfg['a_pl']
        m_in = plummer_m(g.re[0], a)
        shellm = plummer_m(g.re[1:], a) - plummer_m(g.re[:-1], a)
        s_b = (4 * np.pi * shellm / (4 * np.pi / 3 * (g.re[1:] ** 3 - g.re[:-1] ** 3)))[:, None] * np.ones(g.nth)
        s_b *= 1.0  # exact shell masses: sum(s_b V)/(4 pi) = 1 - m_in - m_out
    gN_in = m_in / g.re[0] ** 2
    if gN_in > x_e:
        g_in = law_g(gN_in)
    else:
        g_in = gN_in / mu_e
    fa_in = gN_in * g.Ar[0]
    fh_in = (g_in - gN_in) * g.Ar[0]
    fp_in = g_in * g.Ar[0]
    # initial guess: external + spherical law potential
    rr = g.rc
    gl = law_g(m_enc(cfg, rr) / rr ** 2)
    pot = np.concatenate([[0.0], np.cumsum(gl[1:] * np.diff(rr))])
    pot = pot - pot[-1]
    u0 = -x_e * g.ZZ + pot[:, None] + uout.mean()
    psi, res, it = g.newton(u0, uout, k_aqual, s_b * g.V, fa_in, maxit=200)
    if verbose:
        print(f"  static AQUAL: residual {res:.2e} after {it} Newton steps")
    sV_ph = g.flux_sum(psi, uout, k_hold, fh_in)       # = s_ph * V (discrete hold operator)
    q_in = fh_in.sum() / (4 * np.pi)
    Rp, _ = g.resid_jac(psi, uout, k_pois, s_b * g.V + sV_ph, fp_in, want_jac=False)
    pois_res = np.abs(Rp).sum() / (np.abs(s_b * g.V + sV_ph).sum() + np.abs(fp_in).sum())
    return dict(grid=g, psi=psi, uout=uout, s_b=s_b, sV_ph=sV_ph, q_in=q_in, fa_in=fa_in, fh_in=fh_in,
                fp_in=fp_in, aqual_res=res, aqual_it=it, pois_consistency=pois_res, mu_e=mu_e, L_e=L_e)


# ======================================================================================= MBF10 additions
from scipy.optimize import brentq


def newton_chord(g, u0, uout, kfun, src_V, flux_in, cache, tol=1e-9, maxit=60, floor=1e-7):
    """Same stopping rule and tolerance as Grid.newton, but the factorised Jacobian (cache['lu']) is reused across
    calls (chord iterations) and refreshed only when an iteration contracts the residual by less than a half.
    A fresh factorisation takes a full Newton step with MBF6's backtracking."""
    u = u0.copy()
    R, _ = g.resid_jac(u, uout, kfun, src_V, flux_in, want_jac=False)
    scale = np.abs(src_V).sum() + np.abs(flux_in).sum() + 1e-300
    nrm = np.abs(R).sum() / scale
    it = 0
    nfac = 0
    prev = np.inf
    while nrm > tol and it < maxit and not (nrm < floor and nrm > 0.5 * prev):
        fresh = False
        if cache.get('lu') is None:
            _, J = g.resid_jac(u, uout, kfun, src_V, flux_in, want_jac=True)
            cache['lu'] = spla.splu(J.tocsc())
            fresh = True
            nfac += 1
        du = cache['lu'].solve(-R.ravel()).reshape(u.shape)
        alpha = 1.0
        while True:
            un = u + alpha * du
            Rn, _ = g.resid_jac(un, uout, kfun, src_V, flux_in, want_jac=False)
            nn = np.abs(Rn).sum() / scale
            if nn < nrm or alpha < 1e-6 or not fresh:
                break
            alpha *= 0.5
        if not fresh and nn > 0.5 * nrm and nrm > floor:
            cache['lu'] = None                   # stale: refactor at the current state
            if nn >= nrm:
                continue                         # reject the step
        u = un
        R = Rn
        prev = nrm
        nrm = nn
        it += 1
        if nfac > 20:
            break
    cache['nfac'] = cache.get('nfac', 0) + nfac
    return u, nrm, it


def r_t_law(cfg):
    """Radius where the body's isolated law field equals g_ext (code units)."""
    x_e = cfg['x_e']
    if cfg['kind'] == 'point':
        return float(np.sqrt((1.0 + x_e) / ((1.0 - EPS) * x_e ** 2)))
    f = lambda r: law_g(m_enc(cfg, r) / r ** 2) - x_e
    rr = np.exp(np.linspace(np.log(0.05), np.log(1000.0), 4000))
    gg = law_g(m_enc(cfg, rr) / rr ** 2)
    ipk = int(np.argmax(gg))
    return float(brentq(f, rr[ipk], 1000.0, xtol=1e-12))


def r_t_newton(cfg):
    return float(np.sqrt(1.0 / cfg['x_e']))


def cof_charge(cfg, st, R):
    """S-COF cell charges sV (without the layer): isolated held charge inside R, static EFE charge outside,
    the cell containing R split by volume. Returns sV, iR."""
    g = st['grid']
    sV = st['sV_ph'].copy()
    iR = int(np.searchsorted(g.re, R) - 1)
    qe = q_iso(cfg, g.re)                       # Q_iso(<edge)
    for i in range(iR):
        sV[i] = 4 * np.pi * (qe[i + 1] - qe[i]) * (g.dcos / 2.0)
    q_part = float(q_iso(cfg, np.array([R]))[0] - qe[iR])
    frac_out = (g.re[iR + 1] ** 3 - R ** 3) / (g.re[iR + 1] ** 3 - g.re[iR] ** 3)
    sV[iR] = 4 * np.pi * q_part * (g.dcos / 2.0) + st['sV_ph'][iR] * frac_out
    return sV, iR


def layer_rings(cfg, g, R):
    """Ring charges (in sV units) of the layer sigma = -3 (1 - mu_e) g_ext cos(theta)/(4 pi G), theta from +z
    (towards the host); G = M_b = 1. Returns the two cell indices, their weights, and sV per theta ring."""
    x_e = cfg['x_e']
    one_m_mue = (1.0 + EPS * x_e) / (1.0 + x_e)        # k_hold(x_e) = 1 - mu_e of the code's own hold operator
    sigma0 = -3.0 * one_m_mue * x_e / (4 * np.pi)
    ca = np.cos(g.te[:-1]); cb = np.cos(g.te[1:])
    q_ring = sigma0 * 2 * np.pi * R ** 2 * (ca ** 2 - cb ** 2) / 2.0
    fi = (np.log(R) - g.lc[0]) / g.dln
    iL = int(np.floor(fi))
    d = fi - iL
    return iL, 1.0 - d, d, 4 * np.pi * q_ring, sigma0
