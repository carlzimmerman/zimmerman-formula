"""WBM27 step 1: how well does Gaia DR4 show a second star close to a first one? Taken from UNRELATED neighbours (another distance, so there by chance) in our local table (stars with a parallax over 1.75 mas): on the sky they should lie evenly, so what is missing close in is what Gaia does not show. No companion is looked at here.
argv: count FIRST LAST (parts of 60) | sum       -> _external_data/wbm27/sight_*.npz, sight.npz
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, time; sys.dont_write_bytecode = True
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
H = Path(__file__).resolve().parent; REPO = H.parents[1]; OUT = REPO / "_external_data" / "wbm27"; AS = np.pi / 648000
TH = np.array([.2, .3, .4, .5, .6, .7, .85, 1., 1.2, 1.5, 2., 2.5, 3., 5., 8., 12.]); DG = np.array([-.01, 1, 2, 3, 4, 5, 6, 7, 9]); GB = np.array([5., 10, 12, 14, 16])


def table():
    sys.path.insert(0, str(REPO / "closure_2026_12_24" / "WBM8_blind_rebuild")); import wbm8_data as D; z = np.load(D.SIDE / "stage_A.npz"); return {k: z[k] for k in ("source_id", "ra", "dec", "parallax", "parallax_error", "phot_g_mean_mag", "pmra", "pmdec", "bp_rp", "ruwe", "b")}


def unit(ra, dec): r, d = np.radians(ra), np.radians(dec); return np.stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)], 1)


if __name__ == "__main__":
    if sys.argv[1] == "count":
        t0 = time.time(); T = table(); X = unit(T["ra"], T["dec"]); tree = cKDTree(X, balanced_tree=False, compact_nodes=False); G, p, e = T["phot_g_mean_mag"].astype(float), T["parallax"], T["parallax_error"].astype(float); first = np.flatnonzero((G > GB[0]) & (G < GB[-1]) & (e < .1)); part = np.random.default_rng(27).integers(0, 60, len(first)); print("table and tree %.0f s, stars %d" % (time.time() - t0, len(first)), flush=True)
        N, S = np.zeros((4, len(TH) - 1, len(DG) - 1)), np.zeros(4)
        for k in range(int(sys.argv[2]), int(sys.argv[3])):
            i = first[part == k]; L = tree.query_ball_point(X[i], TH[-1] * AS, workers=2); n = np.fromiter(map(len, L), int, len(L)); a = np.repeat(i, n); b = np.concatenate([np.asarray(x, int) for x in L]); q = a != b; a, b = a[q], b[q]; th = np.linalg.norm(X[a] - X[b], axis=1) / AS; dg = G[b] - G[a]
            far = (abs(p[a] - p[b]) > 6 * np.hypot(e[a], e[b]) + .3 * np.maximum(p[a], p[b])) & (e[b] < 1.0); g = np.digitize(G[a], GB) - 1; H3, _ = np.histogramdd(np.stack([g[far], th[far], dg[far]], 1), (np.arange(5) - .5, TH, DG)); N += H3; S += np.bincount(np.digitize(G[i], GB) - 1, minlength=4)
        np.savez(OUT / ("sight_%s.npz" % sys.argv[2]), N=N, S=S); print("parts", sys.argv[2:4], "stars", S, "unrelated neighbours", int(N.sum()), "%.0f s" % (time.time() - t0))
    else:
        Z = [np.load(f) for f in sorted(OUT.glob("sight_*.npz"))]; N, S = sum(z["N"] for z in Z), sum(z["S"] for z in Z); A = np.pi * (TH[1:] ** 2 - TH[:-1] ** 2); out = TH[:-1] >= 5; dens = N[:, out].sum(1) / A[out].sum(); E = dens[:, None, :] * A[None, :, None]; np.savez(OUT / "sight.npz", N=N, E=E, S=S); print("stars", S)
        for g in (slice(0, 4), 0, 1, 2, 3): n, x = (N[g].sum(0), E[g].sum(0)) if isinstance(g, slice) else (N[g], E[g]); print("G", "5 to 16" if isinstance(g, slice) else GB[g:g + 2], "| share shown (found / expected) by angle (rows) and brightness difference", DG[1:]); [print("   %4.2f-%4.2f  " % (TH[i], TH[i + 1]), "  ".join("%4.2f (%5.0f)" % (n[i, j] / x[i, j], x[i, j]) for j in range(len(DG) - 1))) for i in range(len(TH) - 1)]
