"""ROF1 (CRITERIA.md, sha256 in CRITERIA_SHA256.txt, section 3): the roll-off family. Light module (numpy only).
Units as RGK1's rgk1_layout_eval: radii in r_M = sqrt(G M_b / a0), masses in M_b.
Member names: ("A",) layout A (RGK1's E.M3, exact); ("K1", w); ("K2", w); ("K3", w) (w = inf -> sigma 1/2); ("LCAP",)
(S = 1: the capped law to x_ta); ("MT1", w) the inverted twin (used at single systems only, never in the chain).
Construction (mode 1 nodes, x_3 < x_ta): D(x) = int_0^x S dM_ph (stopped at X); E(x) = t' int_0^x (1 - S) dC_R,
t' = (X - D(x_ta)) / int_0^{x_ta} (1 - S) dC_R; M_S = D + E; M_S(x_ta) = X. Mode 0 / 2 nodes keep E.M3.
Adopts nothing. kappa = 1/2 and 5.41 FITTED."""
import math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_29", "RGK1_kids_stack_rows_adopted_rule"))
import rgk1_layout_eval as E          # read-only import of RGK1's evaluator
NU, NF = 2001, 16001                  # stored table points per node; integration points per node

def weight(member, x, x3, x2=None, x1=None, xzv=None):
    """S(x) for the radial members (K1, K2, LCAP, MT1); x array, node scalars."""
    x = np.asarray(x, float); kind = member[0]
    if kind == "LCAP": return np.ones_like(x)
    if kind in ("K1", "MT1"):
        w = float(member[1]); u = np.log(np.maximum(x, 1e-300) / x3)
        s = np.where(u <= 0, 1.0, np.exp(-u * u / (2 * w * w)) if w > 0 else 0.0)
        return s if kind == "K1" else np.where(u <= 0, 0.0, 1.0 - s)
    if kind == "K2":
        w = float(member[1]); L = np.log(np.array([x3, x2, x1, xzv], float)); assert np.all(np.diff(L) > 0), L
        lx = np.log(np.maximum(x, 1e-300))
        n = np.interp(lx, L, [3.0, 2.0, 1.0, 0.0])
        n = np.where(lx > L[3], -(lx - L[3]) / (L[3] - L[2]), n)
        return np.where(n >= 3.0, 1.0, np.exp(-(3.0 - n) ** 2 / (2 * w * w)))
    raise ValueError(member)

def sigma_K3(w, vratio):
    """K3: weight of layout A against the reference layout."""
    if not np.isfinite(w): return 0.5 * np.ones_like(np.asarray(vratio, float))
    return 1.0 / (1.0 + np.exp(np.log(np.asarray(vratio, float)) / w))

def node_curve(member, p, xlo=None):
    """for one mode-1 node (p: scalars incl. x1, x2, xzv): (ln-x grid from x_3 to x_ta, M_S on it, info).
    xlo: integrate from xlo instead of x_3 (the twin MT1, whose S is 0 inside x_3)."""
    X, xs, xta, mt, x3 = (float(p[k]) for k in ("X", "xs", "xta", "mt", "xset"))
    a = x3 if xlo is None else xlo
    lx = np.linspace(math.log(a), math.log(xta), NF); h = lx[1] - lx[0]; xm = np.exp(0.5 * (lx[1:] + lx[:-1]))   # midpoint rule
    S = weight(member, xm, x3, p.get("x2"), p.get("x1"), p.get("xzv"))
    fD = S * E.dMph(xm) * xm; fE = (1 - S) * X * E.dm_nfw(xm / xs) / xs / mt * xm
    cD = np.concatenate([[0.0], np.cumsum(fD * h)]); cE = np.concatenate([[0.0], np.cumsum(fE * h)])
    D0 = float(min(E.Mph(a), X)) if xlo is None else 0.0                 # MT1: no law mass below xlo
    E0 = 0.0 if xlo is None else float(X * E.m_nfw(a / xs) / mt)          # MT1: reference shape below xlo
    Du = D0 + cD; Dend = min(float(Du[-1]), X); Etot = E0 + cE[-1]
    tp = max(X - Dend, 0.0) / Etot if Etot > 0 else 0.0
    Mu = Du + tp * (E0 + cE)            # uncapped and smooth; the cold mass is min(Mu, X) (t' = 0 whenever the cap is reached)
    return lx, Mu, dict(t=tp, D_end=Dend, Cin=float(min(E.Mph(x3), X)))

def build_tables(member, P, nodes_mode1):
    """P: dict of node arrays (shape (nf, nm, nz)) incl. x1, x2, xzv; returns table (nf, nm, nz, NU) on u in [0, 1]
    (u = ln(x / x_3) / ln(x_ta / x_3)) and D_end, t' per node."""
    sh = P["X"].shape; T = np.zeros(sh + (NU,)); Dend = np.zeros(sh); TP = np.zeros(sh)
    sub = np.linspace(0, NF - 1, NU).round().astype(int); assert (NF - 1) % (NU - 1) == 0
    for idx in zip(*np.nonzero(nodes_mode1)):
        p = {k: float(P[k][idx]) for k in P}
        lx, M, inf = node_curve(member, p); T[idx] = M[sub]; Dend[idx] = inf["D_end"]; TP[idx] = inf["t"]
    return T, Dend, TP

def M3_member(member, p, x, tab=None):
    """cold enclosed mass (units M_b) for member at x; p: dict of arrays broadcastable with x (RGK1's keys plus vr);
    tab: for radial members, the node table gathered for these nodes, shape p-broadcast + (NU,)."""
    x = np.asarray(x, float); kind = member[0]
    if kind == "A": return E.M3(p, x)
    if kind == "K3":
        s = sigma_K3(float(member[1]), p["vr"]); pr = dict(p); pr["mode"] = np.zeros_like(np.asarray(p["mode"], float))
        return s * E.M3(p, x) + (1 - s) * E.M3(pr, x)
    X, xta, x3, mode = (np.asarray(p[k], float) for k in ("X", "xta", "xset", "mode"))
    law = np.minimum(E.Mph(x), X)
    span = np.log(np.maximum(xta, 1e-300) / np.maximum(x3, 1e-300))
    u = np.clip(np.log(np.maximum(x, 1e-300) / np.maximum(x3, 1e-300)) / np.where(span > 0, span, 1.0), 0.0, 1.0) * (NU - 1)
    i0 = np.minimum(u.astype(np.int64), NU - 2); f = u - i0
    if isinstance(tab, tuple):                 # ("flat", table raveled per footing, node index): no copy of the node rows
        _, Tf, nid = tab; base = nid * NU + i0; tv = Tf[base] * (1 - f) + Tf[base + 1] * f
    else:
        tv = np.take_along_axis(tab, i0[..., None], -1)[..., 0] * (1 - f) + np.take_along_axis(tab, (i0 + 1)[..., None], -1)[..., 0] * f
    m1 = np.where(x <= x3, law, np.where(x >= xta, X, np.minimum(tv, X)))
    return np.where(mode == 1, m1, E.M3(p, x))
