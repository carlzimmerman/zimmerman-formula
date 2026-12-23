"""OPR11 A1: push between two equal halos of the threshold clock, weak pull. Units: D0 = 1, one halo's reach R = 1 (charge 1, flux 1/r^2). J = sum F(|grad xi|) - charge * xi minimised on an axisymmetric grid by Kacanov steps
(conductivity k(E) = max(1, 1/max(E, delta)) falls with E, so every step lowers J). Middle plane z = 0 is a mirror. Push = integral of F over the middle plane / (4 pi) in units of the point rate 1/d^2.
python3 -B opr11_two.py -> opr11_two.out/.json. Information only."""
import json, os, sys, time, numpy as np, scipy.sparse as sp; from scipy.sparse.linalg import splu; from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); L = []; BAD = 0
def P(s=""): print(s, flush=True); L.append(s)
def ck(ok, s):
    global BAD; BAD += not ok; P(("PASS " if ok else "FAIL ") + s)
def grid(n, h, L_, x0=0.):
    """fine cells of size h up to x0 + ..., then stretched to L_"""
    e = [0.]
    while e[-1] < x0: e.append(e[-1] + h)
    s = h
    while e[-1] < L_: s *= 1.045; e.append(e[-1] + s)
    return np.array(e)
def solve(d, delta, thr=True, h=.035, box=9., single=False, soft=.22, nit=400):
    """d: distance of the two centres (in R1 + R2 = 2). single: one body in free space, mirror far away is not used: box from -box to box"""
    z0 = d if not single else 0.                                                     # centre at z0 (half distance = d in units of 2R/2 = R)
    s = grid(0, h, box, 1.4); zu = grid(0, h, box, z0 + 1.4)
    z = zu if not single else np.r_[-zu[:0:-1], zu]
    ns, nz = len(s) - 1, len(z) - 1; sc, zc = .5 * (s[1:] + s[:-1]), .5 * (z[1:] + z[:-1]); ds, dz = np.diff(s), np.diff(z); A = np.pi * (s[1:] ** 2 - s[:-1] ** 2); V = np.outer(A, dz); I = np.arange(ns * nz).reshape(ns, nz)
    S_, Z_ = np.meshgrid(sc, zc, indexing="ij"); r = np.hypot(S_, Z_ - z0); q = np.exp(-(r / soft) ** 2 / 2); q *= V; q *= 4 * np.pi / q.sum()                          # div D = q, total 4 pi: D = 1/r^2 outside
    As = np.outer(2 * np.pi * s[1:-1], dz) / (sc[1:] - sc[:-1])[:, None]; Az = A[:, None] / (zc[1:] - zc[:-1])[None, :]; Bs = 2 * np.pi * s[-1] * dz / (s[-1] - sc[-1]); Bz = A / (z[-1] - zc[-1]); Bz0 = A / (zc[0] - z[0])
    x = np.zeros((ns, nz)); k = np.ones((ns, nz)); last = None
    def emag(x):
        gs = np.zeros((ns + 1, nz)); gz = np.zeros((ns, nz + 1)); gs[1:-1] = (x[1:] - x[:-1]) / (sc[1:] - sc[:-1])[:, None]; gs[-1] = -x[-1] / (s[-1] - sc[-1]); gz[:, 1:-1] = (x[:, 1:] - x[:, :-1]) / (zc[1:] - zc[:-1])[None, :]; gz[:, -1] = -x[:, -1] / (z[-1] - zc[-1])
        if single: gz[:, 0] = x[:, 0] / (zc[0] - z[0])
        return np.sqrt(.5 * (gs[1:] ** 2 + gs[:-1] ** 2) + .5 * (gz[:, 1:] ** 2 + gz[:, :-1] ** 2))
    def force(E):
        F = np.where(E < 1, E, .5 + .5 * E ** 2) if thr else .5 * E ** 2
        if thr: F = np.where(E < delta, .5 * E ** 2 / delta + 0 * E, F - .5 * delta)
        return (F[:, 0] * A).sum() / (4 * np.pi) * (2 * z0) ** 2                                                          # over the point rate 1/(2 z0)^2
    for it in range(nit):
        ks, kz = 2 * k[1:] * k[:-1] / (k[1:] + k[:-1]), 2 * k[:, 1:] * k[:, :-1] / (k[:, 1:] + k[:, :-1]); a, b = ks * As, kz * Az; dg = np.zeros((ns, nz)); dg[1:] += a; dg[:-1] += a; dg[:, 1:] += b; dg[:, :-1] += b; dg[-1] += k[-1] * Bs; dg[:, -1] += k[:, -1] * Bz
        if single: dg[:, 0] += k[:, 0] * Bz0
        M = sp.csc_matrix((np.r_[dg.ravel(), -a.ravel(), -a.ravel(), -b.ravel(), -b.ravel()], (np.r_[I.ravel(), I[1:].ravel(), I[:-1].ravel(), I[:, 1:].ravel(), I[:, :-1].ravel()], np.r_[I.ravel(), I[:-1].ravel(), I[1:].ravel(), I[:, :-1].ravel(), I[:, 1:].ravel()])))
        x = splu(M).solve(q.ravel()).reshape(ns, nz); E = emag(x)
        if not thr: break
        k = np.maximum(1, 1 / np.maximum(E, delta)); f = force(E) if not single else E[np.abs(r - 1.6) < .1].max()
        if last is not None and it > 25 and abs(f - last) < 2e-4 * max(abs(f), .02): break
        last = f
    if single: return dict(it=it + 1, E=[float(np.median(E[np.abs(r - a_) < .06])) for a_ in (.6, .8, 1.3, 1.6, 2., 3.)])
    return dict(it=it + 1, f=float(force(E)))
def job(a): return solve(*a[:2], **a[2])
if __name__ == "__main__":
    t0 = time.time(); D = [.25, .4, .5, .6, .75, .9, 1., 1.1, 1.25, 1.5, 1.8, 2.2]; J = [(1., .02, dict(thr=False, box=40.)), (1.8, .02, dict(thr=False, box=40.)), (0., .02, dict(single=True)), (0., .005, dict(single=True))] + [(d, .02, {}) for d in D] + [(d, .005, {}) for d in D if d in (.5, .9, 1., 1.25, 1.8)] + [(1., .02, dict(h=.025)), (1., .02, dict(box=14.)), (.25, .02, dict(soft=.08, h=.02)), (.4, .02, dict(soft=.08, h=.02))]
    with ProcessPoolExecutor(4) as ex: R = list(ex.map(job, J))
    for j, r in zip(J, R): P(f"d/(R1+R2) {j[0]:g}, delta {j[1]:g} {j[2]}: " + (f"push {r['f']:.3f} of the point rate" if "f" in r else "E at r = 0.6 0.8 1.3 1.6 2 3: " + " ".join(f"{x:.3f}" for x in r["E"])) + f"  ({r['it']} steps)")
    ck(all(abs(R[i]["f"] - 1) < .03 for i in (0, 1)), "without a threshold the push is Coulomb's"); ck(all(max(R[i]["E"][2:]) < .03 for i in (2, 3)), "one body alone: no push outside its reach"); m = {(j[0], j[1]): r["f"] for j, r in zip(J[4:4 + len(D) + 5], R[4:4 + len(D) + 5])}
    dd = max(abs(m[d, .02] - m[d, .005]) for d in (.5, .9, 1., 1.25, 1.8)); ck(dd < .05, f"the two roundings agree: {dd:.3f}"); ck(abs(R[-4]["f"] - m[1., .02]) < .05 and abs(R[-3]["f"] - m[1., .02]) < .05, "finer cells and a larger box agree")
    P(f"{time.time() - t0:.0f} s"); P("ALL PASS" if not BAD else f"{BAD} FAIL"); json.dump(dict(d=D, f=[m[d, .02] for d in D], f5={str(d): m[d, .005] for d in (.5, .9, 1., 1.25, 1.8)}), open(HERE + "/opr11_two.json", "w"), indent=0); open(HERE + "/opr11_two.out", "w").write("\n".join(L) + "\n"); sys.exit(BAD > 0)
