"""DR4KN1 shared helpers (FROZEN_CRITERIA.md, criteria a8fa3e3cb7): grid, cell statistics and the path-1 fit.
POST HOC, information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
No line here says data confirm, support, rule out or close anything."""
import numpy as np

HDR = "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing."
MEDGES = [0.0, 0.98, 1.24, 1.51, 1.86, 99.0]
SBINS = [0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0]
NK, NB = 5, 12
NCELL = NK * NB
DROP = {"U": [], "V": [0 * NB + 11, 4 * NB + 0]}       # V K1 x 20-30 kAU, V K5 x 0.3-0.5 kAU (criteria section 2)
VTCAP = 6.0
W = 0.25
PGRID = np.round(np.arange(-1.0, 2.5 + 1e-9, 0.02), 4)
MUT_CELL = 2 * NB + 6                                    # K3 x 3-5 kAU (TW-X)
MUT_FAC = 1.15


def used_cells(sample):
    return np.array([i for i in range(NCELL) if i not in DROP[sample]])


def cell_id(s, M):
    k = np.searchsorted(MEDGES, M, "right") - 1
    b = np.searchsorted(SBINS, s, "right") - 1
    ok = (k >= 0) & (k < NK) & (b >= 0) & (b < NB) & (s >= SBINS[0]) & (s < SBINS[-1])
    return np.where(ok, k * NB + b, -1)


def cell_stats(s, vt, M, cells, sel=None):
    """per used cell: median vtilde (vtilde < 6), count, mean log10 M, mean log10 s (members with vtilde < 6)."""
    s = np.asarray(s, float); vt = np.asarray(vt, float); M = np.asarray(M, float)
    cid = cell_id(s, M)
    ok = (vt < VTCAP) & (cid >= 0)
    if sel is not None:
        ok &= sel
    cid = np.where(ok, cid, -1)
    order = np.argsort(cid, kind="stable")
    cs = cid[order]
    med = np.full(len(cells), np.nan); n = np.zeros(len(cells), int); lm = np.full(len(cells), np.nan); ls = np.full(len(cells), np.nan)
    lo = np.searchsorted(cs, cells, "left"); hi = np.searchsorted(cs, cells, "right")
    for i in range(len(cells)):
        idx = order[lo[i]:hi[i]]
        n[i] = len(idx)
        if n[i]:
            med[i] = np.median(vt[idx]); lm[i] = np.mean(np.log10(M[idx])); ls[i] = np.mean(np.log10(s[idx]))
    return med, n, lm, ls


def logistic(u):
    return 0.5 * (1.0 + np.tanh(0.5 * u))


def profile(E, sig, lm, ls, cls, p, full=False):
    """chi2 minimised over z0 (and, analytically, over the five class offsets and A) at fixed p; criteria section 4."""
    w = 1.0 / sig ** 2
    z = p * lm - ls
    z0 = np.arange(np.min(z) - 0.5, np.max(z) + 0.5 + 1e-9, 0.01)
    L = logistic((z[None, :] - z0[:, None]) / W)                      # (nz0, ncell)
    Et = E.copy(); Lt = L.copy()
    with np.errstate(all="ignore"):          # D-KN1-01: spurious matmul flags on this BLAS; finiteness asserted below
        for c in np.unique(cls):
            m = cls == c
            wm = w[m]
            Et[m] = E[m] - np.sum(wm * E[m]) / np.sum(wm)
            Lt[:, m] = L[:, m] - (np.sum(L[:, m] * wm[None, :], axis=1) / np.sum(wm))[:, None]
        sLL = np.sum(Lt ** 2 * w[None, :], axis=1)
        sLE = np.sum(Lt * (w * Et)[None, :], axis=1)
    sEE = np.sum(w * Et ** 2)
    assert np.all(np.isfinite(sLL)) and np.all(np.isfinite(sLE)) and np.isfinite(sEE)
    good = sLL > 1e-12
    chi = np.where(good, sEE - np.where(good, sLE ** 2 / np.where(good, sLL, 1.0), 0.0), sEE)
    j = int(np.argmin(chi))
    if not full:
        return float(chi[j])
    A = float(sLE[j] / sLL[j]) if good[j] else 0.0
    off = {}
    for c in np.unique(cls):
        m = cls == c
        off[int(c)] = float(np.sum(w[m] * (E[m] - A * L[j, m])) / np.sum(w[m]))
    model = np.array([off[int(c)] for c in cls]) + A * L[j]
    return dict(chi2=float(chi[j]), z0=float(z0[j]), A=A, off=off, model=model, resid=(E - model) / sig)


def pscan(E, sig, lm, ls, cls):
    chi = np.array([profile(E, sig, lm, ls, cls, p) for p in PGRID])
    j = int(np.argmin(chi))
    lim = chi[j] + 1.0
    # left edge
    i = j
    while i > 0 and chi[i - 1] <= lim:
        i -= 1
    if i == 0:
        left, lopen = PGRID[0], True
    else:
        a, b = chi[i - 1], chi[i]
        left, lopen = PGRID[i - 1] + (lim - a) / (b - a) * (PGRID[i] - PGRID[i - 1]), False
    i = j
    while i < len(PGRID) - 1 and chi[i + 1] <= lim:
        i += 1
    if i == len(PGRID) - 1:
        right, ropen = PGRID[-1], True
    else:
        a, b = chi[i], chi[i + 1]
        right, ropen = PGRID[i] + (lim - a) / (b - a) * (PGRID[i + 1] - PGRID[i]), False
    sp = max(0.5 * (right - left), 0.01)
    def at(p):
        return float(chi[int(np.argmin(np.abs(PGRID - p)))])
    return dict(p=float(PGRID[j]), sig=float(sp), left=float(left), right=float(right), open=bool(lopen or ropen),
                chi2_min=float(chi[j]), chi2_acc=at(0.5), chi2_spd=at(1.0), chi2_sep=at(0.0), prof=chi)


def combine(a, b):
    w1, w2 = 1 / a["sig"] ** 2, 1 / b["sig"] ** 2
    return dict(p=float((w1 * a["p"] + w2 * b["p"]) / (w1 + w2)), sig=float(1 / np.sqrt(w1 + w2)))


def assign(p, sp, pL, semL, pC, semC, far=3.0):
    dL = abs(p - pL) / np.hypot(sp, semL)
    dC = abs(p - pC) / np.hypot(sp, semC)
    if dL < 2 and dC >= far:
        return "ACCELERATION", dL, dC
    if dC < 2 and dL >= far:
        return "ORBITAL SPEED", dL, dC
    return "none", dL, dC
