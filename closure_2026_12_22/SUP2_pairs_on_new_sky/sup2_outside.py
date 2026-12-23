"""SUP2 addendum A4: the whole-field law's forecast when the pull of everything outside is switched on. The extra pull is F(g_N + e) - F(e), F(g) = g (sqrt(1/4 + a0/|g|) - 1/2), e = a uniform Newtonian pull from outside in a random direction, given as the TRUE pull g_e in units of a0 (e = g_e^2 / (a0 + g_e)). Flux through cylinders as in SUP1 (sup1_law.py). Real KiDS pairs of SUP1's sample, depths from the simulated pairs. python3 -B sup2_outside.py [fine] -> sup2_outside.out, .json. Uses no lensing but SUP1's published singles. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import os, sys, json, time; os.environ["OPENBLAS_NUM_THREADS"] = "1"; sys.dont_write_bytecode = True; import numpy as np; from concurrent.futures import ProcessPoolExecutor; HERE = os.path.dirname(os.path.abspath(__file__)); W = os.path.join(HERE, "..", "..", "_external_data"); sys.path.insert(0, os.path.join(HERE, "..", "SUP1_do_two_pull_like_two")); from sup1_law import XS, ring, A0, Gk, KMS2, dsig
fine = "fine" in sys.argv; GE = [0., .02, .025, .03, .035, .04, .045, .05, .06, .07] if fine else [0., .003, .01, .02, .03, .05, .1]; FT = ("canonical", "alt"); OUT = []; T0 = time.time(); NS = 240
def P(s): print(s, flush=True); OUT.append(s)
F = lambda g, a0: g * (np.sqrt(.25 + a0 / KMS2 / np.maximum(np.sqrt((g ** 2).sum(0)), 1e-30)) - .5)
def newton(x, y, z, pos, M):
    g = np.zeros((3,) + np.broadcast(x, y, z).shape)
    for p, m in zip(pos, M): dx, dy, dz = x - p[0], y - p[1], z - p[2]; r3 = (dx * dx + dy * dy + dz * dz + 1.) ** 1.5; g -= Gk * m / r3 * np.stack(np.broadcast_arrays(dx, dy, dz))
    return g
def dsig_e(R, pos, M, a0, L, es, nphi=32, nz=121):
    """sup1_law.dsig with an outside pull; one answer per e in es (vectors, km^2/s^2/kpc)"""
    h = .03; X = np.concatenate([R * np.exp(-h), R, R * np.exp(h)]); ph = (np.arange(nphi) + .5) * 2 * np.pi / nphi; t = np.linspace(-1, 1, nz); z = L * np.sinh(5 * t) / np.sinh(5); wz = np.gradient(z); c, s = np.cos(ph), np.sin(ph); xg, wg = np.polynomial.legendre.leggauss(16); rr = X[:, None] * (xg + 1) / 2; n = len(R); b = sum(m * (R > np.hypot(p[0], p[1])) for p, m in zip(pos, M))
    gs = newton(X[:, None, None] * c[None, :, None], X[:, None, None] * s[None, :, None], z[None, None], pos, M); gc = [newton(rr[:, :, None] * c, rr[:, :, None] * s, sg * L, pos, M) for sg in (1, -1)]; out = []
    for e in es:
        ex = lambda g: F(g + e.reshape(3, *[1] * (g.ndim - 1)), a0) - F(e.reshape(3, 1), a0).reshape(3, *[1] * (g.ndim - 1)); f = ex(gs); side = ((f[0] * c[None, :, None] + f[1] * s[None, :, None]).mean(1) * wz).sum(1) * 2 * np.pi * X; cap = sum((sg * ex(g)[2].mean(2) * rr * wg).sum(1) * X / 2 * 2 * np.pi for sg, g in zip((1, -1), gc)); Mx = -(side + cap) / (4 * np.pi * Gk); lo, mid, hi = Mx[:n], Mx[n:2 * n], Mx[2 * n:]; out.append(((mid + b) / (np.pi * R ** 2) - (hi - lo) / (np.pi * R ** 2 * (np.exp(2 * h) - np.exp(-2 * h)))) / 1e6)
    return np.array(out)
C = np.load(os.path.join(W, "sup1_a2", "new_pool", "_external_data", "sup1", "cat.npz")); S = np.load(os.path.join(W, "sup1_a2", "new_0", "_external_data", "sup1", "sim.npz")); rng = np.random.default_rng(4); pk = np.sort(rng.choice(len(C["d"]), NS, False)); DLs = rng.choice(np.minimum(S["dl"], 1600), NS); U = rng.normal(size=(NS, 3)); U /= np.linalg.norm(U, axis=1)[:, None]; TH = rng.random((NS, 2)) * 2 * np.pi
def one(i):
    d = float(C["d"][pk[i]]); d = d * 1e3 if d < 1 else d; dl = DLs[i]; m1, m2 = 1.3 * 10 ** C["l1"][pk[i]], 1.3 * 10 ** C["l2"][pk[i]]; L = 1000. + dl / 2; o = []
    for ft in FT:
        a0 = A0[ft]; es = [U[i] * (g * g / (1 + g) * a0 / KMS2 + 1e-12) for g in GE]; pr = dsig_e(XS, [(d / 2, 0, dl / 2), (-d / 2, 0, -dl / 2)], [m1, m2], a0, L, es); su = sum(dsig_e(XS, [(d / 2 * np.cos(t), d / 2 * np.sin(t), 0)], [m], a0, L, es) for t, m in zip(TH[i], (m1, m2))); o.append([[ring(a) for a in pr], [ring(a) for a in su]])
    return o
if __name__ == "__main__":
    a = dsig_e(XS, [(60, 0, 50), (-60, 0, -50)], [1e11, 1e11], A0["canonical"], 1000., [np.array([0, 0, 1e-12])])[0]; b = dsig(XS, [(60, 0, 50), (-60, 0, -50)], [1e11, 1e11], A0["canonical"], 1000.); P(f"known answer: without outside pull this program over sup1_law.py {np.round((a / b).min(), 5)} to {np.round((a / b).max(), 5)}")
    with ProcessPoolExecutor(6) as ex: V = np.array(list(ex.map(one, range(NS), chunksize=4)))              # pair, footing, pair/sum, g_e, ring
    m = V.mean(0); meas, err = np.array([20.45, 20.92, 12.53, 6.37, 2.46]), np.array([1.36, 1.35, 1.01, 1.09, .54]); w0 = np.array([.04, .09, .17, .27, .42]); J = {}
    P(f"measured sum of singles on KiDS sky (SUP1, corrected): {meas} +- {err} Msun/pc^2")
    for f, ft in enumerate(FT):
        sh = w0 / m[f, 1, 0]                                                                              # SUP1's ring weights are shape times weight; per unit signal
        for j, g in enumerate(GE): q = m[f, 0, j] / m[f, 1, j]; Q = float((sh * m[f, 0, j]).sum() / (sh * m[f, 1, j]).sum()); c2 = float((((meas - m[f, 1, j]) / err) ** 2).sum()); A = float((m[f, 1, j] * meas / err ** 2).sum() / (m[f, 1, j] ** 2 / err ** 2).sum()); c3 = float((((meas - A * m[f, 1, j]) / err) ** 2).sum()); J[f"{ft}|{g}"] = dict(Q=Q, rings=q.tolist(), chi2=c2, scale=A, chi2_scaled=c3); P(f"{ft}, outside pull {g:.3f} a0: pair over sum by ring {np.round(q, 3)}, weighted {Q:.3f}; law's singles {np.round(m[f, 1, j], 1)}, chi-square {c2:.1f} for 5; best factor on the whole signal {A:.2f}, then {c3:.1f} for 4")
    json.dump(J, open(os.path.join(HERE, f"sup2_outside{'_fine' * fine}.json"), "w"), indent=0); P(f"{time.time() - T0:.0f} s"); open(os.path.join(HERE, f"sup2_outside{'_fine' * fine}.out"), "w").write("\n".join(OUT) + "\n")
