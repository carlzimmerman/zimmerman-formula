"""OPR11 blind, step 1: the push between two equal charged halos under the threshold clock, weak pull.
Own method: split-step (augmented Lagrangian, as for a yield-stress fluid) on triangles round the axis; the corner of the energy at zero push is kept exact.
Units: D0 = 1, R = 1 (one charge alone has flux 1 at r = 1, so Q = 4 pi). The middle plane z = 0 is a mirror. The push on one body = integral over that plane of the energy density w(E).
w = D0 E for E < D0, (E^2 + D0^2)/2 above (weak pull: flux = push above the threshold).
python3 b_twobody.py <kind point|halo> <h> ; output b_twobody_<kind>_<h>.out/json"""
import os, sys, json, math, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np, scipy.sparse as sp; from scipy.sparse.linalg import splu
HERE = os.path.dirname(os.path.abspath(__file__)); LG = []
def P(s): print(s, flush=True); LG.append(s)
def mesh(Lr, Lz, h):
    nr, nz = int(round(Lr / h)), int(round(Lz / h)); r, z = np.arange(nr + 1) * h, np.arange(nz + 1) * h; I = lambda i, j: i * (nz + 1) + j
    i, j = np.meshgrid(np.arange(nr), np.arange(nz), indexing="ij"); i, j = i.ravel(), j.ravel(); e = (i + j) % 2 == 0; a, b, c, d = I(i, j), I(i + 1, j), I(i + 1, j + 1), I(i, j + 1)
    T = np.concatenate([np.c_[a, b, c][e], np.c_[a, c, d][e], np.c_[a, b, d][~e], np.c_[b, c, d][~e]]); X = np.c_[np.repeat(r, nz + 1), np.tile(z, nr + 1)]; p = X[T]
    det = (p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1]) - (p[:, 2, 0] - p[:, 0, 0]) * (p[:, 1, 1] - p[:, 0, 1])
    gr = np.stack([p[:, 1, 1] - p[:, 2, 1], p[:, 2, 1] - p[:, 0, 1], p[:, 0, 1] - p[:, 1, 1]], 1) / det[:, None]; gz = np.stack([p[:, 2, 0] - p[:, 1, 0], p[:, 0, 0] - p[:, 2, 0], p[:, 1, 0] - p[:, 0, 0]], 1) / det[:, None]
    n = len(T); R_ = np.repeat(np.arange(n), 3); Gr, Gz = (sp.csr_matrix((g.ravel(), (R_, T.ravel())), (n, len(X))) for g in (gr, gz)); cen = p.mean(1); w = 2 * np.pi * cen[:, 0] * abs(det) / 2
    return X, T, Gr, Gz, w, cen, p
def source(X, T, w, p, d, kind, s):
    """nodal charges of a ball round z = d/2, total 4 pi. point: even ball of radius s; halo: density 1/r out to 1, i.e. flux exactly D0 inside"""
    q = np.zeros(len(X)); bc = [(a / 6 + 1 / 18, b / 6 + 1 / 18, (6 - a - b - 1) / 6 + 2 / 9 - 1 / 18 - .0) for a in range(6) for b in range(6 - a)]; bc = np.array(bc); bc[:, 2] = 1 - bc[:, 0] - bc[:, 1]
    for l in bc:
        x = np.einsum("tkc,k->tc", p, l); rr = np.hypot(x[:, 0], x[:, 1] - d / 2); f = (rr < s) * 1. if kind == "point" else np.where(rr < 1, 1 / np.maximum(rr, .02), 0); f = f * x[:, 0]
        if d / 2 < (s if kind == "point" else 1): r2 = np.hypot(x[:, 0], x[:, 1] + d / 2); f = f + x[:, 0] * ((r2 < s) * 1. if kind == "point" else np.where(r2 < 1, 1 / np.maximum(r2, .02), 0))      # mirror body reaching over the plane
        area = w / (2 * np.pi * p.mean(1)[:, 0])
        for k in range(3): q += np.bincount(T[:, k], f * area * l[k], len(X))
    return q * 4 * np.pi / q.sum()
def solve(M, d, kind, D0=1., s=.35, rr=1., it=4000, tol=2e-6, bc=None):
    X, T, Gr, Gz, w, cen, p = M; q = source(X, T, w, p, d, kind, s); Lr, Lz = X[:, 0].max(), X[:, 1].max(); fix = (X[:, 0] > Lr - 1e-9) | (X[:, 1] > Lz - 1e-9); fr = ~fix
    W = sp.diags(w); K = (Gr.T @ W @ Gr + Gz.T @ W @ Gz).tocsc(); ps = np.zeros(len(X))
    if bc is not None: ps[fix] = bc(X[fix])
    Kf = K[fr][:, fr]; lu = splu(Kf, permc_spec="MMD_AT_PLUS_A"); off = K[fr][:, fix] @ ps[fix]
    er = ez = lr = lz = np.zeros(len(w)); F0 = 0; hist = []
    if D0 == 0: ps[fr] = lu.solve(q[fr] - off); er, ez = Gr @ ps, Gz @ ps; E = np.hypot(er, ez); return dict(X=X, cen=cen, w=w, E=E, lr=er, lz=ez, ps=ps, dens=E * E / 2)
    for k in range(it):
        ps[fr] = lu.solve((q + Gr.T @ (w * (rr * er - lr)) + Gz.T @ (w * (rr * ez - lz)))[fr] / rr - off); gr, gz = Gr @ ps, Gz @ ps; a, b = lr + rr * gr, lz + rr * gz; m = np.hypot(a, b)
        e = np.where(m <= D0, 0, np.where(m <= D0 * (1 + rr), (m - D0) / rr, m / (1 + rr))); f = e / np.maximum(m, 1e-300); er, ez = a * f, b * f; lr, lz = a - rr * er, b - rr * ez
        if k % 100 == 99:
            res = math.sqrt((w * ((gr - er) ** 2 + (gz - ez) ** 2)).sum() / (w * (er ** 2 + ez ** 2)).sum()); hist.append(res)
            if res < tol: break
    E = np.hypot(er, ez); return dict(X=X, cen=cen, w=w, E=E, lr=lr, lz=lz, ps=ps, dens=np.where(E < D0, D0 * E, (E * E + D0 * D0) / 2), res=res, it=k + 1, gap=float((w * (np.where(E < D0, D0 * E, (E * E + D0 * D0) / 2))).sum()))
def plane(S, h):
    """push on one body = integral of the energy density over the middle plane; mean of the first layer of triangles, straightened to z = 0 with the second"""
    a = [(S["w"] * S["dens"])[(S["cen"][:, 1] > k * h) & (S["cen"][:, 1] < (k + 1) * h)].sum() / h for k in range(2)]; return a[0], 1.5 * a[0] - .5 * a[1]
def maxwell(S, h, zc):
    """the same push from the flat plane z = zc (stress D_z E_z - w), which must agree wherever no charge lies between"""
    k = (S["cen"][:, 1] > zc) & (S["cen"][:, 1] < zc + h); E = S["E"][k]; L = np.hypot(S["lr"], S["lz"])[k]; ez = E * S["lz"][k] / np.maximum(L, 1e-300); return (S["w"][k] * (S["dens"][k] - S["lz"][k] * ez)).sum() / h
if __name__ == "__main__":
    kind, h = sys.argv[1], float(sys.argv[2]); t0 = time.time(); pt = lambda d: (4 * np.pi) ** 2 / (4 * np.pi * d * d); out = {}
    M = mesh(3.4, 4.8, h)
    if kind == "point":
        for d in (1., 2.): S = solve(M, d, kind, 0., bc=lambda x: sum(1 / np.hypot(x[:, 0], x[:, 1] - y * d / 2) for y in (1, -1))); f0, f1 = plane(S, h); u = 1 - 0; far = np.pi * 4 * d ** 2 * 0; tail = 2 * np.pi * sum([2 * (r / (r * r + d * d / 4) ** 1.5) ** 2 * r * .01 for r in np.arange(3.405, 80, .01)]); P(f"CHECK no threshold, d = {d:g} R: push over the point rate {(f1 + tail) / pt(d):.4f} (within .03: {'PASS' if abs((f1 + tail) / pt(d) - 1) < .03 else 'FAIL'}); tail beyond the grid {tail / pt(d):.3f} by hand")
        S = solve(M, 0., kind, 1., s=.35); S["E"] = S["E"] / 2      # both on the origin: one body with charge 8 pi, edge at sqrt 2
        rr = np.hypot(*S["cen"].T); o = rr > 2 ** .5 * 1.06; P(f"CHECK one body alone (charge doubled, so its edge is sqrt 2): largest push beyond 1.06 edges {2 * S['E'][o].max():.4f} D0, at half the edge {np.mean(2 * S['E'][abs(rr - .707) < h]):.3f} (true 4.0); iterations {S['it']}")
    for x in (.35, .5, .625, .75, .85, .9, .95, 1., 1.05, 1.1, 1.15, 1.2, 1.25, 1.35, 1.5):
        d = 2 * x; S = solve(M, d, kind); a, b = plane(S, h); m = maxwell(S, h, .15 * d) if kind == "point" and d / 2 - .35 > .16 * d else float("nan"); out[x] = b / pt(d); P(f"{kind} d/(R1+R2) = {x:5.3f}: left of the push {b / pt(d):.4f} (first layer {a / pt(d):.4f}; plane at .15 d {m / pt(d):.4f}); residual {S['res']:.1e} after {S['it']}; {time.time() - t0:.0f} s")
    json.dump(out, open(f"{HERE}/b_twobody_{kind}_{h:g}.json", "w"), indent=0); open(f"{HERE}/b_twobody_{kind}_{h:g}.out", "w").write("\n".join(LG) + "\n")
