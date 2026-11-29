"""RGK1 (criteria 9d568f2392, section 2): the adopted layout's closed form, evaluated from the parameters that
rgk1_layout.py computes with XJ1's own profile_E at the nodes of XJ1's lens grid. Light module: numpy only.
Units: radii in r_M = sqrt(G M / a0) of the galaxy, masses in M (its baryonic mass). Modes (as xj1_lens3.profile_E):
  0 reference (above v*(z), or no settled radius): C_R(x) = X m_nfw(min(x, x_ta) / x_s) / m_t
  1 exact junction, x_set < x_ta: min(M_ph, X) inside x_set; C_in + t [C_R(x) - C_R(x_set)] outside
  2 x_set at x_ta: min(M_ph, X) + (X - C_in) min(x, x_ta) / x_ta
Adopts nothing. kappa = 1/2 and 5.41 FITTED."""
import math
import numpy as np

KEYS = ("X", "xs", "xta", "xf", "rM", "mt", "xset", "Cin", "CRs", "t", "mode")

def m_nfw(y):
    y = np.asarray(y, float); return np.log1p(y) - y / (1.0 + y)
def dm_nfw(y):
    y = np.asarray(y, float); return y / (1.0 + y) ** 2
def Mph(x):
    x = np.asarray(x, float); return np.sqrt(0.25 + x * x) - 0.5
def dMph(x):
    x = np.asarray(x, float); return x / np.sqrt(0.25 + x * x)

def M3(p, x):
    """cold enclosed mass (units M) at x (units r_M); p: dict of arrays broadcastable with x."""
    x = np.asarray(x, float)
    X, xs, xta, mt, xset, Cin, CRs, t, mode = (np.asarray(p[k], float) for k in ("X", "xs", "xta", "mt", "xset", "Cin", "CRs", "t", "mode"))
    CR = X * m_nfw(np.minimum(x, xta) / xs) / mt
    law = np.minimum(Mph(x), X)
    j = np.where(x <= xset, law, Cin + t * (CR - CRs))
    l2 = law + (X - Cin) * np.minimum(x, xta) / xta
    return np.where(mode == 0, CR, np.where(mode == 1, j, l2))

def pieces(p):
    """xj1_lens3.profile_E's pieces [(a, b, dM/dx)] for ONE node (p: dict of scalars)."""
    X, xs, xta, mt, xset, Cin, t, mode = (float(p[k]) for k in ("X", "xs", "xta", "mt", "xset", "Cin", "t", "mode"))
    xt = math.sqrt(X * (X + 1))
    dCR = lambda x, X=X, xs=xs, mt=mt: X * dm_nfw(np.asarray(x, float) / xs) / xs / mt
    if mode == 0: return [(0.0, xta, dCR)]
    pcs = [(0.0, min(xset, xt), dMph)]
    if mode == 1: pcs.append((xset, xta, (lambda x, t=t, f=dCR: t * f(x))))
    else:
        rem = X - Cin
        if rem > 0: pcs.append((0.0, xta, (lambda x, c=rem / xta: np.full_like(np.asarray(x, float), c))))
    return pcs

def node_params(G, ift, iv, i, j):
    """scalar parameter dict of grid node (log M index i, z index j) for footing index ift and variant index iv."""
    return {k: float(G[k][ift, iv, i, j]) for k in KEYS}

def corners(LMG, ZG, lm, z):
    """bilinear corner indices and weights on XJ1's grid (clipped as SRH1's cells_S clips)."""
    lm = np.asarray(lm, float); z = np.asarray(z, float)
    fi = np.clip((lm - LMG[0]) / (LMG[1] - LMG[0]), 0, len(LMG) - 1 - 1e-9); i = np.floor(fi).astype(np.int64); a = fi - i
    fj = np.clip((z - ZG[0]) / (ZG[1] - ZG[0]), 0, len(ZG) - 1 - 1e-9); j = np.floor(fj).astype(np.int64); b = fj - j
    return [(i, j, (1 - a) * (1 - b)), (i + 1, j, a * (1 - b)), (i, j + 1, (1 - a) * b), (i + 1, j + 1, a * b)]
