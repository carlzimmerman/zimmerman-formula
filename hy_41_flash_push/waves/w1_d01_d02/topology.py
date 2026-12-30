"""Topology tools for W1/D01+D02: axis saddles, Morse folds, 3-D sublevel components.

Information only; adopts nothing; moves no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import math

import numpy as np
from scipy.ndimage import label as nd_label
from scipy.optimize import brentq

import profiles as P


# --------------------------------------------------------------- axis ------
def axis_f(s, A, B, d, Omega=0.0, xcm=0.0):
    """dPhi_J/ds along the line A(0) -> B(d); + means Phi_J rises toward B.
    Omega = 0 recovers the inertial-frame pair potential (C1, C2).
    The B term changes sign at s = d (the distance from B is |d-s|)."""
    r = d - np.asarray(s, float)
    sgn = np.sign(r)
    sgn = np.where(sgn == 0, 1.0, sgn)
    return A.g(s) - sgn * B.g(np.abs(r)) - Omega * Omega * (np.asarray(s, float) - xcm)


def roots_axis(A, B, d, n=4001, pad=None, Omega=0.0, xcm=0.0):
    """All roots of dPhi_J/ds on (0, s_max), classified by the sign change.
    '+->-' is a local maximum of Phi_J = a neck saddle (L1 between the bodies,
    L2 beyond the satellite); '-->+' a local minimum (a well)."""
    if pad is None:
        pad = 6.0 * max(getattr(B, "a", None) or getattr(B, "b", None) or 0.1 * d,
                        getattr(A, "a", None) or getattr(A, "b", None) or 0.1 * d, 0.05 * d)
    smax = d + pad
    s = np.linspace(1e-6 * d, smax, n)
    f = axis_f(s, A, B, d, Omega, xcm)
    out = []
    for i in range(n - 1):
        if f[i] == 0.0:
            f[i] = 1e-30
        if f[i] * f[i + 1] < 0:
            lo, hi = s[i], s[i + 1]
            r = brentq(lambda x: axis_f(x, A, B, d, Omega, xcm), lo, hi, xtol=1e-12, rtol=1e-14)
            kind = "saddle" if (f[i] > 0 > f[i + 1]) else "min"
            out.append(dict(s=r, kind=kind,
                            phi=float(A.phi(r) + B.phi(abs(d - r))
                                      - 0.5 * Omega * Omega * (r - xcm) ** 2)))
    return out


def critical(A, B, d, s, Omega=0.0, xcm=0.0):
    """Hessian index and eigenvalues of the pair potential (Jacobi frame if Omega>0)."""
    H = P.hess_pair(s, 0.0, 0.0, A, (0, 0, 0), B, (d, 0, 0))
    if Omega:
        H[0, 0] -= Omega * Omega
        H[1, 1] -= Omega * Omega
    w = np.linalg.eigvalsh(H)
    return dict(x=s, phi=float(A.phi(s) + B.phi(abs(d - s))
                               - 0.5 * Omega * Omega * (s - xcm) ** 2),
                eigs=w.tolist(), index=int(np.sum(w < 0)))


def saddle(A, B, d, Omega=0.0, xcm=0.0, l1=True):
    """The L1 neck saddle (between the bodies) of Phi_J; l1=False returns L2 (beyond B).
    Only critical points of Morse index exactly 1 count (a +->- root that has flattened
    to index 0 is a well, not a neck: this is where the fold happens)."""
    r = [q for q in roots_axis(A, B, d, Omega=Omega, xcm=xcm) if q["kind"] == "saddle"]
    cand = []
    for q in r:
        c = critical(A, B, d, q["s"], Omega=Omega, xcm=xcm)
        if c["index"] == 1:
            c["hill_radius"] = abs(d - q["s"])
            cand.append(c)
    if l1:
        cand = [q for q in cand if q["x"] < d]
        return max(cand, key=lambda z: z["x"]) if cand else None
    cand = [q for q in cand if q["x"] > d]
    return min(cand, key=lambda z: z["x"]) if cand else None


def well_bottom(A, B, d, Omega=0.0, xcm=0.0):
    """Phi_J at the *lesser* body's centre.  This is the energy of the material at the
    bottom of B's well (the satellite's core)."""
    return float(A.phi(d) + B.phi(0.0) - 0.5 * Omega * Omega * (d - xcm) ** 2)


def barrier(A, B, d, Omega=0.0, xcm=0.0):
    """Smallest Jacobi barrier around B: min(Phi_J(L1), Phi_J(L2)) - Phi_J(B centre),
    and the L1 Hill radius.  The satellite keeps its own leaf iff ½u0² < barrier."""
    s1 = saddle(A, B, d, Omega=Omega, xcm=xcm, l1=True)
    s2 = saddle(A, B, d, Omega=Omega, xcm=xcm, l1=False)
    cand = [x for x in (s1, s2) if x is not None]
    if not cand:
        return None
    best = min(cand, key=lambda z: z["phi"])
    return dict(barrier=best["phi"] - well_bottom(A, B, d, Omega, xcm),
                l1=s1, l2=s2, controlling=("L1" if best is s1 else "L2"),
                hill_radius=(s1["hill_radius"] if s1 is not None else None))


def has_saddle(A, B, d, Omega=0.0, xcm=0.0):
    return saddle(A, B, d, Omega=Omega, xcm=xcm) is not None


def fold_separation(A, B, dmax=None, dmin=None, n=44, Omega=0.0, xcm=0.0):
    """Largest d at which the index-1 neck saddle is still *above* B's well bottom:
    Phi_s(d) = Phi_A(d) + Phi_B(0).  Below that separation the saddle has annihilated
    with the lesser minimum (Morse fold) and the two wells are one sublevel component.
    Bisection on the monotone difference."""
    if dmax is None:
        dmax = 5.0 * (getattr(A, "r_edge", 100.0) + getattr(B, "r_edge", 100.0))
    if dmin is None:
        dmin = 1e-4 * dmax
    def margin(d):
        s = saddle(A, B, d, Omega=Omega, xcm=xcm)
        return -1e30 if s is None else s["phi"] - well_bottom(A, B, d, Omega, xcm)
    ds = np.geomspace(dmin, dmax, n)
    mg = np.array([margin(float(x)) for x in ds])
    if mg[-1] <= 0:
        return float(dmax), "no-margin-at-dmax"
    if mg[0] > 0:
        return float(dmin), "margin-at-dmin"
    i = int(np.argmax(mg > 0))            # first d with a positive margin
    lo, hi = float(ds[i - 1]), float(ds[i])   # lo: merged, hi: separate
    for _ in range(60):
        mid = math.sqrt(lo * hi)
        if margin(mid) > 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi), "fold"


# --------------------------------------------------------------- 3-D -------
def grid_phi(profA, cA, profB, cB, half, n):
    ax = np.linspace(-half, half, n)
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing="ij")
    X = X + cA[0] - 0.0
    return P.phi_pair(X, Y, Z, profA, cA, profB, cB), ax


def sublevel_stats(phi, levels):
    """Number of connected components of {phi < c} at each level (6-connectivity),
    the merge events, and the leaf count curve (the Reeb graph's leaf number)."""
    out = []
    prev = None
    for c in levels:
        lab, n = nd_label(phi < c)
        out.append((float(c), int(n)))
        prev = n
    return out


def merges_from_curve(curve):
    """Levels at which the component count drops: the index-1 saddles (grid values)."""
    ev = []
    for (c0, n0), (c1, n1) in zip(curve[:-1], curve[1:]):
        if n1 < n0:
            ev.append((0.5 * (c0 + c1), n0, n1))
    return ev


def leaf_label(phi, ax, level, point):
    """Component index of {phi < level} containing `point` (a grid point)."""
    lab, n = nd_label(phi < level)
    i = int(np.argmin(np.abs(ax - point[0])))
    j = int(np.argmin(np.abs(ax - point[1])))
    k = int(np.argmin(np.abs(ax - point[2])))
    return int(lab[i, j, k]), int(n)
