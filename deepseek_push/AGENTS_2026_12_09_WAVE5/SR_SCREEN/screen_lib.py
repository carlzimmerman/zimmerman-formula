#!/usr/bin/env python3
"""SR_SCREEN core: vectorised two-variable screen grammar, exact anchor scorer,
and a geometric transition-width diagnostic.

All expressions are written in the dimensionless keys
    U = log10(T / s^-2) + 25      (U in about [-8, 13.2])
    G = log10(g_ext / (m s^-2)) + 10.5   (G in about [-1.0, 0.8])
so that numeric constants are O(1..60).  The physical form is recovered by
U -> log10 T + 25, G -> log10 g_ext + 10.5.  'params' below always counts the
fitted numeric constants, never the two variables and never integer operators
(square/cube are operators, a free exponent is a parameter).
"""
import math
import numpy as np

from anchor_bands import anchor_bands

EPS = 1e-12


# ------------------------------------------------------------------ primitives
def sig(z):
    return 1.0 / (1.0 + np.exp(-np.clip(z, -300.0, 300.0)))


def sig10(z):
    return 1.0 / (1.0 + np.power(10.0, np.clip(z, -300.0, 300.0)))


def sabs(x):
    return np.abs(x) + 1e-12


TEMPLATES = []


def T(name, expr, pnames, kinds, bounds, f, nvar=2, fixed=None, note=''):
    TEMPLATES.append(dict(name=name, expr=expr, pnames=list(pnames), kinds=list(kinds),
                          bounds=[tuple(b) for b in bounds], f=f, nvar=nvar,
                          fixed=fixed or {}, note=note, npar=len(pnames)))


def tid(name):
    for i, t in enumerate(TEMPLATES):
        if t['name'] == name:
            return i
    raise KeyError(name)


# =================================================================== GRAMMAR
# ---- A. scalar-field screens: S = sigma(P(U,G)) with P a 3-coefficient field
T('lin3', 'S=sigmoid(A*U+B*G+C)', ['A', 'B', 'C'], ['A', 'A', 'C'],
  [(-60, 60), (-60, 60), (-60, 60)], lambda U, G, p: sig(p[0] * U + p[1] * G + p[2]),
  note='the general 3-parameter logistic in the plane (HALI2 sig_lin covers only A<0)')
T('lin3_10', 'S=1/(1+10^(A*U+B*G+C))', ['A', 'B', 'C'], ['A', 'A', 'C'],
  [(-60, 60), (-60, 60), (-60, 60)], lambda U, G, p: sig10(p[0] * U + p[1] * G + p[2]),
  note='same family as lin3 (10-base is a rescaling)')
T('quad_gg', 'S=sigmoid(A*U+B*G+C*G^2)', ['A', 'B', 'C'], ['A', 'A', 'C'],
  [(-60, 60), (-60, 60), (-60, 60)], lambda U, G, p: sig(p[0] * U + p[1] * G + p[2] * G ** 2))
T('quad_gg0', 'S=sigmoid(A*U+B*G^2+C)', ['A', 'B', 'C'], ['A', 'A', 'C'],
  [(-60, 60), (-60, 60), (-60, 60)], lambda U, G, p: sig(p[0] * U + p[1] * G ** 2 + p[2]))
T('quad_uu', 'S=sigmoid(A*U+B*U^2+C*G)', ['A', 'B', 'C'], ['A', 'A', 'C'],
  [(-60, 60), (-60, 60), (-60, 60)], lambda U, G, p: sig(p[0] * U + p[1] * U ** 2 + p[2] * G))
T('quad_uu0', 'S=sigmoid(A*U+B*U^2+C)', ['A', 'B', 'C'], ['A', 'A', 'C'],
  [(-60, 60), (-60, 60), (-60, 60)], lambda U, G, p: sig(p[0] * U + p[1] * U ** 2 + p[2]))
T('cub_ggg', 'S=sigmoid(A*U+B*G+C*G^3)', ['A', 'B', 'C'], ['A', 'A', 'C'],
  [(-60, 60), (-60, 60), (-60, 60)], lambda U, G, p: sig(p[0] * U + p[1] * G + p[2] * G ** 3))
T('cub_uuu', 'S=sigmoid(A*U+B*U^3+C*G)', ['A', 'B', 'C'], ['A', 'A', 'C'],
  [(-60, 60), (-60, 60), (-60, 60)], lambda U, G, p: sig(p[0] * U + p[1] * U ** 3 + p[2] * G))
T('bilin_ug', 'S=sigmoid(A*U*G+B*G+C)', ['A', 'B', 'C'], ['A', 'A', 'C'],
  [(-60, 60), (-60, 60), (-60, 60)], lambda U, G, p: sig(p[0] * U * G + p[1] * G + p[2]))
T('bilin_ugU', 'S=sigmoid(A*U*G+B*U+C)', ['A', 'B', 'C'], ['A', 'A', 'C'],
  [(-60, 60), (-60, 60), (-60, 60)], lambda U, G, p: sig(p[0] * U * G + p[1] * U + p[2]))
T('expG3', 'S=sigmoid(A*exp(B*G)+C*U)', ['A', 'B', 'C'], ['A', 'A', 'A'],
  [(-60, 60), (-3, 3), (-60, 60)], lambda U, G, p: sig(p[0] * np.exp(np.clip(p[1] * G, -50, 50)) + p[2] * U))
T('expU3', 'S=sigmoid(A*exp(B*U)+C*G)', ['A', 'B', 'C'], ['A', 'A', 'A'],
  [(-60, 60), (-3, 3), (-60, 60)], lambda U, G, p: sig(p[0] * np.exp(np.clip(p[1] * U, -50, 50)) + p[2] * G))
T('absG3', 'S=sigmoid(A*|G|+B*U+C)', ['A', 'B', 'C'], ['A', 'A', 'C'],
  [(-60, 60), (-60, 60), (-60, 60)], lambda U, G, p: sig(p[0] * np.abs(G) + p[1] * U + p[2]))
T('sqrtG3', 'S=sigmoid(A*sqrt(|G|)+B*U+C)', ['A', 'B', 'C'], ['A', 'A', 'C'],
  [(-60, 60), (-60, 60), (-60, 60)], lambda U, G, p: sig(p[0] * np.sqrt(np.abs(G) + 1e-9) + p[1] * U + p[2]))
T('logG4', 'S=sigmoid(A*log(|G-G0|)+B*U+C)', ['A', 'G0', 'B', 'C'], ['A', 'G', 'A', 'C'],
  [(-60, 60), (-1.4, 1.2), (-60, 60), (-60, 60)],
  lambda U, G, p: sig(p[0] * np.log(np.abs(G - p[1]) + 1e-6) + p[2] * U + p[3]))
T('invG4', 'S=sigmoid(A/(G-G0)+B*U+C)', ['A', 'G0', 'B', 'C'], ['A', 'G', 'A', 'C'],
  [(-60, 60), (-1.4, 1.2), (-60, 60), (-60, 60)],
  lambda U, G, p: sig(np.clip(p[0] / (G - p[1] + 1e-9), -300, 300) + p[2] * U + p[3]))

# ---- B. products / ratios of two sigmoids, shared parameters (3)
T('prod_shared', 'S=sigmoid(A(U-U0))*sigmoid(A(G0-G))', ['A', 'U0', 'G0'], ['A', 'U', 'G'],
  [(-60, 60), (-8, 13.5), (-1.4, 1.2)],
  lambda U, G, p: sig(p[0] * (U - p[1])) * sig(p[0] * (p[2] - G)))
T('prod_shared2', 'S=sigmoid(A(U-U0))*sigmoid(A(G-G0))', ['A', 'U0', 'G0'], ['A', 'U', 'G'],
  [(-60, 60), (-8, 13.5), (-1.4, 1.2)],
  lambda U, G, p: sig(p[0] * (U - p[1])) * sig(p[0] * (G - p[2])))
T('sum_shared', 'S=clip(sigmoid(A(U-U0))+sigmoid(A(G0-G)),0,1)', ['A', 'U0', 'G0'], ['A', 'U', 'G'],
  [(-60, 60), (-8, 13.5), (-1.4, 1.2)],
  lambda U, G, p: np.clip(sig(p[0] * (U - p[1])) + sig(p[0] * (p[2] - G)), 0, 1))
T('sig_prod', 'S=sigmoid(A*(U-U0)*(G-G0))', ['A', 'U0', 'G0'], ['A', 'U', 'G'],
  [(-60, 60), (-8, 13.5), (-1.4, 1.2)],
  lambda U, G, p: sig(p[0] * (U - p[1]) * (G - p[2])))
T('sig_ratio', 'S=sigmoid(A*(U-U0)/(G-G0))', ['A', 'U0', 'G0'], ['A', 'U', 'G'],
  [(-60, 60), (-8, 13.5), (-1.4, 1.2)],
  lambda U, G, p: sig(np.clip(p[0] * (U - p[1]) / (G - p[2] + 1e-9), -300, 300)))
T('bump_u', 'S=sigmoid(A(U-U1))*sigmoid(A(U2-U))', ['A', 'U1', 'U2'], ['A', 'U', 'U'],
  [(-60, 60), (-8, 13.5), (-8, 13.5)],
  lambda U, G, p: sig(p[0] * (U - p[1])) * sig(p[0] * (p[2] - U)))
T('inv_bump_u', 'S=1-sigmoid(A(U-U1))*sigmoid(A(U2-U))', ['A', 'U1', 'U2'], ['A', 'U', 'U'],
  [(-60, 60), (-8, 13.5), (-8, 13.5)],
  lambda U, G, p: 1.0 - sig(p[0] * (U - p[1])) * sig(p[0] * (p[2] - U)))

# ---- C. stripes / ridges from a scalar field (3 coefficients, pinned power)
for k in (1, 2, 3, 4, 8):
    T(f'onstripe_k{k}', f'S=exp(-|A*U+B*G+C|^{k})', ['A', 'B', 'C'], ['A', 'A', 'C'],
      [(-60, 60), (-60, 60), (-60, 60)],
      (lambda kk: lambda U, G, p: np.exp(-np.abs(p[0] * U + p[1] * G + p[2]) ** kk))(k),
      note='S=1 ON the line, 0 away')
    T(f'offstripe_k{k}', f'S=1-exp(-|A*U+B*G+C|^{k})', ['A', 'B', 'C'], ['A', 'A', 'C'],
      [(-60, 60), (-60, 60), (-60, 60)],
      (lambda kk: lambda U, G, p: 1.0 - np.exp(-np.abs(p[0] * U + p[1] * G + p[2]) ** kk))(k),
      note='S=0 ON the line, 1 away')
# stripe with a quadratic field (parabola through the U-origin in the level set)
for k in (2, 4):
    T(f'onstripe_q_k{k}', f'S=exp(-|A*U+B*G+C*G^2|^{k})', ['A', 'B', 'C'], ['A', 'A', 'C'],
      [(-60, 60), (-60, 60), (-60, 60)],
      (lambda kk: lambda U, G, p: np.exp(-np.abs(p[0] * U + p[1] * G + p[2] * G ** 2) ** kk))(k))
    T(f'offstripe_q_k{k}', f'S=1-exp(-|A*U+B*G+C*G^2|^{k})', ['A', 'B', 'C'], ['A', 'A', 'C'],
      [(-60, 60), (-60, 60), (-60, 60)],
      (lambda kk: lambda U, G, p: 1.0 - np.exp(-np.abs(p[0] * U + p[1] * G + p[2] * G ** 2) ** kk))(k))
# stripe in a linear combination, boxy (this is the 1-D band-pass rotated)
for m in (2, 4, 8, 15):
    T(f'vband_m{m}', f'S=exp(-|(A*U+B*G+C)/w|^{m})'.replace('A*U+B*G+C', 'A*U+B*G+C'),
      ['A', 'B', 'C'], ['A', 'A', 'C'], [(-60, 60), (-60, 60), (-60, 60)],
      (lambda mm: lambda U, G, p: np.exp(-np.abs(p[0] * U + p[1] * G + p[2]) ** mm))(m),
      note=f'ON-stripe, boxiness {m}')
    T(f'offband_m{m}', f'S=1-exp(-|A*U+B*G+C|^{m})', ['A', 'B', 'C'], ['A', 'A', 'C'],
      [(-60, 60), (-60, 60), (-60, 60)],
      (lambda mm: lambda U, G, p: 1.0 - np.exp(-np.abs(p[0] * U + p[1] * G + p[2]) ** mm))(m),
      note=f'OFF-stripe, boxiness {m}')

# ---- D. clipped (piecewise-linear) versions -- same level sets, no smoothness
T('clip_lin3', 'S=clip(A*U+B*G+C,0,1)', ['A', 'B', 'C'], ['A', 'A', 'C'],
  [(-60, 60), (-60, 60), (-60, 60)], lambda U, G, p: np.clip(p[0] * U + p[1] * G + p[2], 0, 1))
T('clip_quad_gg', 'S=clip(A*U+B*G+C*G^2,0,1)', ['A', 'B', 'C'], ['A', 'A', 'C'],
  [(-60, 60), (-60, 60), (-60, 60)], lambda U, G, p: np.clip(p[0] * U + p[1] * G + p[2] * G ** 2, 0, 1))

# ---- E. nested band-pass families (the shape of HALI2's winner)
def _bp(U, p, m):
    """(1-exp(-|(U-U0)/w|^m)) / (1+10^(m(U2-U))) in U (T-only)."""
    dip = 1.0 - np.exp(-np.power(np.abs((U - p[0]) / p[1]), m))
    kill = sig10(m * (p[2] - U))
    return dip * kill


for m in (8, 12, 15, 16, 20):
    T(f'bp_pin_m{m}', f'S=(1-exp(-|(U-U0)/w|^{m}))/(1+10^({m}(U2-U)))',
      ['U0', 'w', 'U2'], ['U', 'P', 'U'], [(-8, 13.5), (0.3, 8), (-8, 13.5)],
      (lambda mm: lambda U, G, p: _bp(U, p, mm))(m),
      fixed={'m': m}, note=f'3 fitted + boxiness pinned to {m}')
T('bp_free', 'S=(1-exp(-|(U-U0)/w|^m))/(1+10^(m(U2-U)))',
  ['U0', 'w', 'm', 'U2'], ['U', 'P', 'A', 'U'], [(-8, 13.5), (0.3, 8), (1, 40), (-8, 13.5)],
  lambda U, G, p: _bp(U, [p[0], p[1], p[3]], p[2]), note='HALI2 4-parameter winner family (control)')

# ---- F. curved-boundary sigmoids (4 parameters; shape + steepness)
T('sig_quad_boundary', 'S=sigmoid(A*(U-U0-B*(G-G0)^2))', ['A', 'U0', 'B', 'G0'],
  ['A', 'U', 'A', 'G'], [(-60, 60), (-8, 13.5), (-60, 60), (-1.4, 1.2)],
  lambda U, G, p: sig(p[0] * (U - p[1] - p[2] * (G - p[3]) ** 2)),
  note='4 parameters: 3 shape + steepness (control for the 3-parameter question)')
T('sig_quad_boundary_pin', 'S=sigmoid(A*(U-U0-B*(G-G0)^2))', ['U0', 'B', 'G0'],
  ['U', 'A', 'G'], [(-8, 13.5), (-60, 60), (-1.4, 1.2)],
  lambda U, G, p: sig(20.0 * (U - p[0] - p[1] * (G - p[2]) ** 2)),
  fixed={'A': 20.0}, note='3 fitted, steepness pinned at 20/dex (a fitted choice, see report)')
T('sig_prod_boundary', 'S=sigmoid(A*(U-U0)*(G-G0)+B)', ['A', 'U0', 'G0', 'B'],
  ['A', 'U', 'G', 'C'], [(-60, 60), (-8, 13.5), (-1.4, 1.2), (-60, 60)],
  lambda U, G, p: sig(p[0] * (U - p[1]) * (G - p[2]) + p[3]))
T('gauss_tube', 'S=exp(-(A*(U-U0-B*(G-G0)^2))^2)', ['A', 'U0', 'B', 'G0'],
  ['A', 'U', 'A', 'G'], [(-60, 60), (-8, 13.5), (-60, 60), (-1.4, 1.2)],
  lambda U, G, p: np.exp(-(p[0] * (U - p[1] - p[2] * (G - p[3]) ** 2)) ** 2))

# ---- G. the HALI2 4-parameter band-pass, unshifted variables (regression control)
def bp_hal12(u, g):
    T0 = 1.9953e-25
    w = 2.78
    m = 15.0
    T2 = 1.2023e-29
    U0 = math.log10(T0) + 25.0
    U2 = math.log10(T2) + 25.0
    U = np.asarray(u, float) + 25.0 + 0.0 * np.asarray(g, float)
    return _bp(U, [U0, w, U2], m)


NOMINAL = dict(U0=math.log10(1.9953e-25) + 25.0, w=2.78, U2=math.log10(1.2023e-29) + 25.0, m=15.0)


def template_fun(ti, params):
    """Wrap a template as a physical-variable function f(u, g) -> S."""
    t = TEMPLATES[ti]
    p = [np.asarray(x, float) for x in params]

    def f(u, g):
        uu = np.asarray(u, float)
        gg = np.asarray(g, float)
        U = uu + 25.0 + 0.0 * gg
        G = gg + 10.5 + 0.0 * uu
        return t['f'](U, G, p)
    return f


# =================================================================== grids
def make_grids(footing='canonical', p4_state=1, nu=25, ng=5):
    A = anchor_bands(footing, p4_state)
    U = np.stack([np.linspace(a['ulo'] + 25.0, a['uhi'] + 25.0, nu) for a in A])[None, :, :, None]
    G = np.stack([np.linspace(a['glo'] + 10.5, a['ghi'] + 10.5, ng) for a in A])[None, :, None, :]
    return A, U, G


def eval_batch(ti, plist, U, G):
    """plist: list of K parameter tuples -> S with shape (K,5,nu,ng)."""
    t = TEMPLATES[ti]
    K = len(plist)
    shp = (K, 1, 1, 1)
    p = [np.asarray([q[i] for q in plist], float).reshape(shp) for i in range(t['npar'])]
    with np.errstate(all='ignore'):
        S = t['f'](U, G, p)
    return np.asarray(S, float)


def score_batch(S, bands):
    """Exact band extremes on the supplied grid. Returns n_ok, sumv, smin, smax, ok."""
    red = tuple(range(2, S.ndim))
    axes = tuple(range(1, S.ndim))
    finite = np.all(np.isfinite(S), axis=axes)
    inrange = np.all(S > -1e-9, axis=axes) & np.all(S < 1.0 + 1e-9, axis=axes)
    smin = np.nanmin(np.where(np.isfinite(S), S, np.nan), axis=red)
    smax = np.nanmax(np.where(np.isfinite(S), S, np.nan), axis=red)
    K = S.shape[0]
    n_ok = np.zeros(K, int)
    sumv = np.zeros(K)
    for k, a in enumerate(bands):
        if a['state'] == 1:
            v = np.maximum(0.0, 0.98 - smin[:, k])
        else:
            v = np.maximum(0.0, smax[:, k] - 0.02)
        n_ok += (v <= 1e-12).astype(int)
        sumv += v
    good = finite & inrange
    n_ok = np.where(good, n_ok, -1)
    sumv = np.where(good, sumv, 1e3)
    return n_ok, sumv, smin, smax, good


def loss_from(n_ok, sumv):
    """Scalar objective: maximise anchors first, then minimise the worst margin."""
    return (5.0 - np.asarray(n_ok, float)) * 10.0 + np.asarray(sumv, float)


# =================================================================== widths
def width_normal(Sfun, u_lo=-38.0, u_hi=-5.0, g_lo=-14.0, g_hi=-7.0, step=0.005,
                 band=(0.35, 0.65)):
    """Narrowest transition measured along the normal of the S=0.5 surface.

    For S = sigmoid(P) the 0.98->0.02 width along the gradient is exactly
    7.784/|grad P| = 7.784/|grad logit S|.  We evaluate that at every grid point
    whose S lies in `band` around 0.5 and report the minimum width.  This is the
    correct 'narrowest feature' measure: a wide strip that pinches to a narrow
    neck is reported at the neck, unlike an inscribed-disc thickness which
    reports the widest part.
    """
    nu = int(round((u_hi - u_lo) / step)) + 1
    ng = int(round((g_hi - g_lo) / step)) + 1
    if nu * ng > 12_000_000:
        step = math.sqrt((u_hi - u_lo) * (g_hi - g_lo) / 12_000_000)
        nu = int(round((u_hi - u_lo) / step)) + 1
        ng = int(round((g_hi - g_lo) / step)) + 1
    u = np.linspace(u_lo, u_hi, nu)
    g = np.linspace(g_lo, g_hi, ng)
    Sm = np.asarray(Sfun(u[:, None], g[None, :]), float)
    Sm = np.broadcast_to(Sm, (nu, ng)) if Sm.shape != (nu, ng) else Sm
    Sm = np.clip(np.nan_to_num(Sm, nan=0.0), 1e-12, 1 - 1e-12)
    L = np.log(Sm / (1 - Sm))
    L = np.clip(L, -200, 200)
    du = u[1] - u[0]
    dg = g[1] - g[0]
    Lu, Lg = np.gradient(L, du, dg)
    grad = np.sqrt(Lu ** 2 + Lg ** 2)
    mask = (Sm > band[0]) & (Sm < band[1])
    if not mask.any():
        return dict(width_dex=None, step_dex=round(du, 5), n_points=0,
                    grad_max=None, where=None)
    gm = grad[mask]
    i = int(np.argmax(gm))
    ii, jj = np.unravel_index(np.where(mask.ravel())[0][i], Sm.shape)
    wmin = 2 * math.log(49.0) / float(gm[i])
    return dict(width_dex=round(wmin, 5), step_dex=round(du, 5), n_points=int(mask.sum()),
                grad_max=float(gm[i]), where=[round(float(u[ii]), 3), round(float(g[jj]), 3)])


def width_report(Sfun, u_lo=-38.0, u_hi=-6.0, g_lo=-14.0, g_hi=-7.0, step=0.01,
                 max_cells=4_000_000):
    """Geometric transition widths on a dense (u,g) grid.

    thickness_2d : for every connected component of {0.02 < S < 0.98}, 2 x the
                   largest inscribed-disc radius (EDT) -- i.e. the narrowest
                   linear size of that transition feature, in dex.
    run_u        : min length of a run with 0.02<S<0.98 along u at fixed g.
    run_g        : the same along g at fixed u.
    """
    from scipy import ndimage
    nu = int(round((u_hi - u_lo) / step)) + 1
    ng = int(round((g_hi - g_lo) / step)) + 1
    if nu * ng > max_cells:
        step = math.sqrt((u_hi - u_lo) * (g_hi - g_lo) / max_cells)
        nu = int(round((u_hi - u_lo) / step)) + 1
        ng = int(round((g_hi - g_lo) / step)) + 1
    u = np.linspace(u_lo, u_hi, nu)
    g = np.linspace(g_lo, g_hi, ng)
    S = np.asarray(Sfun(u[:, None], g[None, :]), float)
    S = np.broadcast_to(S, (nu, ng)) if S.shape != (nu, ng) else S
    S = np.nan_to_num(S, nan=0.0, posinf=1.0, neginf=0.0)
    mid = (S > 0.02) & (S < 0.98)
    comps = []
    if mid.any():
        lab, n = ndimage.label(mid)
        for i in range(1, n + 1):
            m = lab == i
            edt = ndimage.distance_transform_edt(m, sampling=(step, step))
            thick = float(2.0 * edt.max())
            ii, jj = np.unravel_index(np.argmax(edt), edt.shape)
            comps.append(dict(thickness_dex=round(thick, 4),
                              area_dex2=round(float(m.sum()) * step * step, 3),
                              centre_u=round(float(u[ii]), 3), centre_g=round(float(g[jj]), 3)))
    runs_u, runs_g = [], []
    for j in range(0, ng, max(1, ng // 60)):
        row = mid[:, j]
        i = 0
        while i < nu:
            if row[i]:
                k = i
                while k < nu and row[k]:
                    k += 1
                runs_u.append(round(float(u[k - 1] - u[i]), 4))
                i = k
            else:
                i += 1
    for i in range(0, nu, max(1, nu // 60)):
        col = mid[i, :]
        j = 0
        while j < ng:
            if col[j]:
                k = j
                while k < ng and col[k]:
                    k += 1
                runs_g.append(round(float(g[k - 1] - g[j]), 4))
                j = k
            else:
                j += 1
    thick = min([c['thickness_dex'] for c in comps]) if comps else None
    return dict(step_dex=round(step, 4),
                thickness_2d_dex=thick,
                min_run_u_dex=(min(runs_u) if runs_u else None),
                min_run_g_dex=(min(runs_g) if runs_g else None),
                components=comps[:12], n_components=len(comps))


def in_unit_interval(Sfun, frac=0.05):
    """Cheap global S in [0,1] check on a coarse domain grid."""
    u = np.linspace(-38, -6, 161)
    g = np.linspace(-14, -7, 71)
    S = np.asarray(Sfun(u[:, None], g[None, :]), float)
    return bool(np.all(np.isfinite(S)) and S.min() > -1e-9 and S.max() < 1 + 1e-9), \
        float(np.nanmin(S)), float(np.nanmax(S))
