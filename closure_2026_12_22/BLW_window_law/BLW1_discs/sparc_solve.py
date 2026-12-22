#!/usr/bin/env python3
"""BLW1: T = log10(g_window / (nu g_N)) on SPARC for P and L, three windows, both footings, at QX8's five U nodes.  sparc_solve.py [--workers 3] [--mutate | --fine | --rings (gas in flat rings, as QX8) | --thick (both scale heights doubled)]"""
import sys, time
from blwlib import *
import qx8 as Q8
NODES = Q8.NODES; MUT = "--mutate" in sys.argv; FINE = "--fine" in sys.argv; VAR = "rings" if "--rings" in sys.argv else "thick" if "--thick" in sys.argv else ""; SHP = ("ball",) if MUT or VAR else W.SHAPES; TAG = "_MUTATE" if MUT else "_fine" if FINE else "_" + VAR if VAR else ""; PD = os.path.join(CACHE, "sparc" + TAG + "_" + hashlib.sha256(open(os.path.join(HERE, "blw1.c"), "rb").read() + open(os.path.join(HERE, "blwlib.py"), "rb").read()).hexdigest()[:8]); os.makedirs(PD, exist_ok=True)
def model(q):
    """QX8's mass model on this lane's own direct Newton sums. Returns components (gas, disc, bulge at U = 1) and their in-plane pulls at R."""
    R = np.asarray(q["R"], float); Rd = max(q["meta"]["Rdisk"], .05); ZF = 2. if VAR == "thick" else 1.; ZG = Q8.ZG * ZF; zd = ZF * .196 * Rd ** .633; Rl = R[-1]; r0 = 1e-2 * min(R[0], Rd); C, g = [], []
    kn = np.concatenate([[0.], R, [1.1 * Rl]]); hat = lambda i, r: np.where(r < R[0], float(i == 0), np.interp(r, kn[1:], np.eye(len(R) + 1)[i])); y = np.sign(q["Vgas"]) * q["Vgas"] ** 2 / R      # gas: surface density linear between the measured radii (DEPARTURES D1)
    B = np.array([[newton_annulus(x, lambda r: hat(i, r), 0. if i < 2 else kn[i], kn[i + 2], ZG, 1, extra=(kn[i + 1],)) for i in range(len(R))] for x in R]); w = np.zeros(len(R))
    if VAR == "rings": ed = np.concatenate([[0.], np.sqrt(R[:-1] * R[1:]), [1.1 * Rl]]); B = np.array([[newton_annulus(x, lambda r: np.ones_like(r), a, b, ZG, 1) for a, b in zip(ed[:-1], ed[1:])] for x in R])
    if np.any(y > 0):
        # as QX8: the fit is made in V^2
        Bv = B * R[:, None]; yv = y * R; cn = np.maximum(np.linalg.norm(Bv, axis=0), 1e-300)
        try: w = nnls(Bv / cn, yv, maxiter=200 * len(R))[0] / cn
        except RuntimeError: w = lsq_linear(Bv / cn, yv, bounds=(0, np.inf), max_iter=10000).x / cn
    if w.sum() > 0: C.append(Comp(0, 1, ZG, (lambda r: w[np.clip(np.searchsorted(ed, r, side="right") - 1, 0, len(w) - 1)]) if VAR == "rings" else (lambda r: np.interp(r, kn[1:], np.append(w, 0.))), r0, kn[-1])); g.append(B @ w)
    else: C.append(None); g.append(np.zeros(len(R)))
    SB = np.asarray(q["SBd"], float) * 1e6; pos = SB > 0
    if pos.sum() >= 2:
        lR, lS = R[pos], np.log(SB[pos]); rm = lR[-1] + 6 * Rd; Sig = lambda r: np.exp(np.where(r <= lR[-1], np.interp(r, lR, lS), lS[-1] - (r - lR[-1]) / Rd)); C.append(Comp(0, 0, zd, Sig, r0, rm)); g.append(np.array([newton_annulus(x, Sig, 0., rm, zd, 0, extra=lR) for x in R]))
    else: C.append(None); g.append(np.zeros(len(R)))
    Vb = np.asarray(q["Vbul"], float)
    if np.any(Vb > 0):
        Mr = np.maximum.accumulate(np.maximum(Vb ** 2 * R / G, 0)); rr = np.concatenate([[0], R]); rs = np.concatenate([np.diff(np.concatenate([[0], Mr])) / (4 / 3 * np.pi * np.diff(rr ** 3)), [0.]]); C.append(Comp(1, 0, 0, lambda r: rs[np.clip(np.searchsorted(rr, r, side="right") - 1, 0, len(rs) - 1)], r0, Rl)); g.append(G * Mr / R ** 2)
    else: C.append(None); g.append(np.zeros(len(R)))
    return R, zd, C, np.array(g)
def one(a):
    gi, sh = a; out = os.path.join(PD, f"{sh}_{gi:03d}.npz")
    if os.path.exists(out): return gi
    q = Q8.load_sparc()[gi]; mf = os.path.join(PD, f"model_{gi:03d}.npy"); R, zd, C, g = model(q); use = [k for k in range(3) if C[k] is not None]; coef = np.array([[1., U, 1.4 * U] for U in NODES]); gN = coef @ g; n = len(R); T = np.zeros((2, 2, 5, n)); nt = np.full((5, n), np.nan)      # T[member P/L][footing]
    if use:
        F = Field([C[k] for k in use], sh, R[0], min(zd, Q8.ZG), 3e2 * R[-1], refine=1.5 if FINE or VAR == "rings" else 1., mut=MUT)
        for j, r in enumerate(R):
            o = F.pull(r, 0., coef[:, use]); nt[:, j] = np.where(gN[:, j] > 0, -o[:, 0, 0] / np.where(gN[:, j] > 0, gN[:, j], 1), np.nan)
            for f in range(2):
                a0 = math.exp(F.a0[f]); full = gN[:, j] - o[:, 1 + f, 0]; L = full + o[:, 3 + f, 0]
                for m, gx in ((0, full), (1, L)): ok = (gx > 0) & (gN[:, j] > 0); T[m, f, :, j] = np.where(ok, np.log10(np.where(ok, gx, 1) / np.where(ok, nu(gN[:, j] / a0) * gN[:, j], 1)), 0.)
        F.close()
    v2 = (np.sign(q["Vgas"]) * q["Vgas"] ** 2 + .5 * q["Vdisk"] ** 2 + .7 * q["Vbul"] ** 2) / R; np.savez(out + ".tmp.npz", T=T, nt=nt, gN=gN, rec=(g[0] + .5 * g[1] + .7 * g[2]) / np.where(np.abs(v2) > 0, v2, 1)); os.replace(out + ".tmp.npz", out); return gi
if __name__ == "__main__":
    from multiprocessing import Pool
    GAL = Q8.load_sparc(); n = len(GAL); idx = range(0, n, 15) if FINE else range(n); nw = int(sys.argv[sys.argv.index("--workers") + 1]) if "--workers" in sys.argv else 3; t = time.time()
    for s in SHP: Htab(s, MUT)
    J = [(i, s) for s in SHP for i in idx]
    with Pool(nw) as p:
        for k, _ in enumerate(p.imap_unordered(one, J), 1):
            if k % 50 == 0 or k == len(J): print(k, "of", len(J), f"[{time.time() - t:.0f} s]", flush=True)
    D = {}
    for s in SHP:
        Z = [np.load(os.path.join(PD, f"{s}_{i:03d}.npz")) for i in idx]
        for key in ("T", "nt", "gN", "rec"): D[f"{s}_{key}"] = np.concatenate([z[key] for z in Z], axis=-1).astype(np.float32 if key != "T" else float)
    D["count"] = np.array([len(GAL[i]["R"]) for i in idx]); D["idx"] = np.array(list(idx)); np.savez_compressed(os.path.join(HERE, f"sparc_T{TAG}.npz"), **D); print("DONE")
