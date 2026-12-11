#!/usr/bin/env python3
"""DRV1 addendum A10: the variational AQUAL solver (FROZEN_CRITERIA_A10.md section 1). Library module.

E(phi) = sum_f w_f (a0^2 / 8 pi G) fB(|g_f| / a0) + sum_c M_c phi_c,  g_f = (n_f, t_f) = B_f phi + b_f (HLZ1's default
face field), w_f = A_f d_f / 2; fB(x) = x^2 - 2x + 2 log(1 + x) = F(x^2). This is A8's latE fB with d = 2. Newton on
grad E with the exact Hessian and Armijo backtracking; stop on the V1 line (scaled gradient <= 10 x max(floor, 2.87e-13)).
Amendment V2F (FROZEN_CRITERIA_A10_AMENDMENT_V2F.md): zero-normal transverse faces on the symmetric plane, the axis
and Neumann sides; merit fallback (max scaled gradient) in the line search and full Newton steps once the max scaled gradient is <= 1e-6. The frozen version is drv1_a10_var_frozen.py.
solve_aqual_var has hlz1_core.solve_aqual's signature and return (phi, its, metric)."""
import math, json, os
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

LOG = {"path": None}


def fB(x):
    return x * x - 2 * x + 2 * np.log1p(x)


def operators(g, phib):
    """Sparse B_n, B_t (faces x cells), offsets b_n, weights w, and the normal-face cell pairs (a, b; b = -1 boundary)."""
    if g.bc0 not in ("sym",):
        raise ValueError("variational solver: only the symmetric z = 0 plane is implemented")
    nR, nz = g.nR, g.nz
    Rc, zc, Rf, zf = g.Rc, g.zc, g.Rf, g.zf

    def grad1(c, sym_first, mirror_first):
        n = len(c); rows, cols, vals = [], [], []
        if mirror_first:
            dn = c[1] + c[0]
        else:
            dn = c[1] - c[0]
        rows += [0, 0]; cols += [1, 0]; vals += [1 / dn, -1 / dn]
        for i in range(1, n - 1):
            d = c[i + 1] - c[i - 1]; rows += [i, i]; cols += [i + 1, i - 1]; vals += [1 / d, -1 / d]
        d = c[-1] - c[-2]; rows += [n - 1, n - 1]; cols += [n - 1, n - 2]; vals += [1 / d, -1 / d]
        return sparse.csr_matrix((vals, (rows, cols)), shape=(n, n))

    DR = sparse.kron(grad1(Rc, False, True), sparse.identity(nz), format="csr")
    DZ = sparse.kron(sparse.identity(nR), grad1(zc, False, g.bc0 == "sym"), format="csr")

    def fwd_avg(c, f):
        n = len(c); d = c[1:] - c[:-1]; wl = (f[1:-1] - c[:-1]) / d
        F = sparse.diags([-1 / d, 1 / d], [0, 1], shape=(n - 1, n), format="csr")
        A = sparse.diags([1 - wl, wl], [0, 1], shape=(n - 1, n), format="csr")
        return F, A, d

    IR, IZ = sparse.identity(nR), sparse.identity(nz)
    Bn, Bt, bn, w, pa, pb = [], [], [], [], [], []
    idx = np.arange(nR * nz).reshape(nR, nz)
    # interior R faces
    F, A, d = fwd_avg(Rc, Rf)
    Bn.append(sparse.kron(F, IZ)); Bt.append(sparse.kron(A, IZ) @ DZ); bn.append(np.zeros((nR - 1) * nz))
    w.append((0.5 * g.ARf[1:-1] * d[:, None]).ravel()); pa.append(idx[:-1].ravel()); pb.append(idx[1:].ravel())
    if g.bcR == "dir":
        dout = Rf[-1] - Rc[-1]; cells = idx[-1]
        Bn.append(sparse.csr_matrix((np.full(nz, -1 / dout), (np.arange(nz), cells)), shape=(nz, nR * nz)))
        Bt.append(DZ[cells]); bn.append(np.asarray(phib["R"], float) / dout)
        w.append(0.5 * g.ARf[-1] * dout); pa.append(cells); pb.append(np.full(nz, -1))
    F, A, d = fwd_avg(zc, zf)
    Bn.append(sparse.kron(IR, F)); Bt.append(sparse.kron(IR, A) @ DR); bn.append(np.zeros(nR * (nz - 1)))
    w.append((0.5 * g.Azf[:, 1:-1] * d[None, :]).ravel()); pa.append(idx[:, :-1].ravel()); pb.append(idx[:, 1:].ravel())
    if g.bcz == "dir":
        dout = zf[-1] - zc[-1]; cells = idx[:, -1]
        Bn.append(sparse.csr_matrix((np.full(nR, -1 / dout), (np.arange(nR), cells)), shape=(nR, nR * nz)))
        Bt.append(DR[cells]); bn.append(np.asarray(phib["z"], float) / dout)
        w.append(0.5 * g.Azf[:, -1] * dout); pa.append(cells); pb.append(np.full(nR, -1))
    nf_hlz = sum(len(x) for x in w)
    # V2F (amendment): zero-normal faces carrying the transverse component on zero-flux boundaries
    def extra(cells, Trows, wts):
        m = len(cells)
        Bn.append(sparse.csr_matrix((m, nR * nz))); Bt.append(Trows); bn.append(np.zeros(m))
        w.append(np.asarray(wts, float)); pa.append(cells); pb.append(np.full(m, -2))
    if g.bc0 == "sym":
        cells = idx[:, 0]; extra(cells, DR[cells], 0.5 * g.Azf[:, 0] * zc[0])
    wa = 0.5 * g.ARf[0] * Rc[0]
    if np.any(wa > 0):
        cells = idx[0]; extra(cells, DZ[cells], wa)
    if g.bcR != "dir":
        cells = idx[-1]; extra(cells, DZ[cells], 0.5 * g.ARf[-1] * (Rf[-1] - Rc[-1]))
    if g.bcz != "dir":
        cells = idx[:, -1]; extra(cells, DR[cells], 0.5 * g.Azf[:, -1] * (zf[-1] - zc[-1]))
    return dict(nf_hlz=nf_hlz, Bn=sparse.vstack(Bn, format="csr"), Bt=sparse.vstack(Bt, format="csr"), bn=np.concatenate(bn),
                w=np.concatenate(w), pa=np.concatenate(pa), pb=np.concatenate(pb), phib=phib, g=g)


def pieces(op, phi, a0, G):
    n = op["Bn"] @ phi + op["bn"]; t = op["Bt"] @ phi
    x = np.hypot(n, t) / a0
    mu = x / (1 + x)
    return n, t, x, mu


def energy(op, phi, Mc, a0, G):
    n, t, x, mu = pieces(op, phi, a0, G)
    return float(np.sum(op["w"] * fB(x)) * a0 * a0 / (8 * math.pi * G) + np.dot(Mc, phi))


def gradient(op, phi, Mc, a0, G):
    n, t, x, mu = pieces(op, phi, a0, G)
    k = op["w"] * mu / (4 * math.pi * G)
    gr = op["Bn"].T @ (k * n) + op["Bt"].T @ (k * t) + Mc
    sc = abs(op["Bn"]).T @ np.abs(k * n) + abs(op["Bt"]).T @ np.abs(k * t) + np.abs(Mc)
    return gr, sc


def hessian(op, phi, a0, G):
    n, t, x, mu = pieces(op, phi, a0, G)
    with np.errstate(invalid="ignore", divide="ignore"):
        c2 = np.where(x > 0, 1 / (1 + x) ** 2 / (a0 * a0 * x), 0.0)
    k = op["w"] / (4 * math.pi * G)
    Bn, Bt = op["Bn"], op["Bt"]
    Dnn = sparse.diags(k * (mu + c2 * n * n)); Dtt = sparse.diags(k * (mu + c2 * t * t)); Dnt = sparse.diags(k * c2 * n * t)
    return (Bn.T @ Dnn @ Bn + Bn.T @ Dnt @ Bt + Bt.T @ Dnt @ Bn + Bt.T @ Dtt @ Bt).tocsc()


def floor_line(op, phi):
    pa, pb = op["pa"], op["pb"]
    keep = pb != -2
    pa, pb = pa[keep], pb[keep]
    va = phi[pa]
    vb = np.where(pb >= 0, phi[np.maximum(pb, 0)], 0.0)
    # boundary values for boundary faces, in the order operators() appended them
    nb = (pb < 0)
    if nb.any():
        g = op["g"]; vals = []
        if g.bcR == "dir": vals.append(np.asarray(op["phib"]["R"], float))
        if g.bcz == "dir": vals.append(np.asarray(op["phib"]["z"], float))
        vb[nb] = np.concatenate(vals)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = (np.abs(va) + np.abs(vb)) / np.abs(va - vb)
    ratio = np.where(np.isfinite(ratio), ratio, 1e300)
    fl = np.zeros(len(phi))
    np.maximum.at(fl, pa, ratio)
    np.maximum.at(fl, np.maximum(pb, 0)[pb >= 0], ratio[pb >= 0])
    return 2.2e-16 * 14 * fl


def poinc_check(op):
    M = (op["Bn"].T @ op["Bn"]).tocsc()
    try:
        lu = splu(M); d = np.abs(lu.U.diagonal())
        return bool(np.all(d > 1e-14 * d.max()))
    except RuntimeError:
        return False


def solve_aqual_var(g, Mc, phi_bc, a0, phi0, tol=None, maxit=100, relax=None, mut=None, region=None, stop=None, G=None):
    if mut:
        raise ValueError("variational solver: mutations not supported")
    import hlz1_core as C
    G = C.G if G is None else G
    phib = g.bvals(phi_bc); op = operators(g, phib)
    shape = phi0.shape; M = Mc.ravel().astype(float); phi = phi0.ravel().astype(float).copy()
    pc = poinc_check(op)
    E = energy(op, phi, M, a0, G); it = 0
    for it in range(1, maxit + 1):
        gr, sc = gradient(op, phi, M, a0, G)
        r = np.abs(gr) / sc
        line = 10 * np.maximum(floor_line(op, phi), 2.87e-13)
        if np.all(r <= line):
            break
        H = hessian(op, phi, a0, G)
        dphi = splu(H).solve(-gr)
        s = 1.0; slope = float(np.dot(gr, dphi)); g0 = float(np.max(r / line))
        while float(np.max(r)) > 1e-6:                          # globalise far out; pure Newton once close
            En = energy(op, phi + s * dphi, M, a0, G)
            if abs(En - E) <= 1e-14 * abs(E):                       # below E's rounding: merit max scaled gradient
                gn, sn = gradient(op, phi + s * dphi, M, a0, G)
                if float(np.max(np.abs(gn) / sn / line)) < g0 or s < 1e-6:
                    break
            elif En <= E + 1e-4 * s * slope or s < 1e-6:
                break
            s *= 0.5
        phi = phi + s * dphi; E = energy(op, phi, M, a0, G)
        if stop is not None:
            stop()
    gr, sc = gradient(op, phi, M, a0, G); r = np.abs(gr) / sc
    fl = floor_line(op, phi); line = 10 * np.maximum(fl, 2.87e-13)
    rec = dict(cells=int(len(phi)), its=it, rmax=float(r.max()), ratio_max=float(np.max(r / line)),
               floor_med=float(np.median(fl)), floor_max=float(fl.max()), V1=bool(np.all(r <= line)), poinc=pc)
    if LOG["path"]:
        with open(LOG["path"], "a") as fh:
            fh.write(json.dumps(rec) + "\n")
    return phi.reshape(shape), it, float(np.max(r / line))
