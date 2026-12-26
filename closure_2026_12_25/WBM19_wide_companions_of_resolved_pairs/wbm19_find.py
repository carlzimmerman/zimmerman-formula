"""WBM19 step 1: resolved inner pairs with one more star far out. The wide pair is (centre of mass of the inner pair, outer star). Counts, separations, distances and expected errors only; the outer motions go into a locked file that only the reading opens.
argv: find | shift (the same search around places moved by one degree: chance companions) | count
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys
for k_ in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(k_, "1")
sys.dont_write_bytecode = True
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
np.seterr(all="ignore")
HERE = Path(__file__).resolve().parent; REPO = HERE.parents[1]; sys.path.insert(0, str(REPO / "closure_2026_12_25" / "WBM17_pairs_with_a_solved_star")); import wbm17_lib as L
B, P, W = L.B, L.P, L.W; OUT = REPO / "_external_data" / "wbm19"; AS = 206264.806; COLS = ("ra", "dec", "parallax", "parallax_error", "pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag", "bp_rp", "ruwe", "ipd_frac_multi_peak", "radial_velocity", "radial_velocity_error", "b")
SIN, SOUT = 2.0, 60.0                                                  # inner pairs under 2 kAU, outer stars from 0.6 to 60 kAU


def stars():
    f = OUT / "bright.npz"
    if not f.exists():
        z = np.load(B.SIDE / "stage_A.npz"); q = np.flatnonzero((z["phot_g_mean_mag"] < 18.5) & (z["parallax"] > 20 * z["parallax_error"]) & (abs(z["b"]) > 12)); av = np.load(B.SIDE / "AV_sfd98.npz")["av"][q]; np.savez(f, source_id=z["source_id"][q], av=av, **{k: z[k][q] for k in COLS})
    z = np.load(f); return {k: z[k] for k in z.files}


def search(S, shift=0.):
    n = len(S["ra"]); X, _, _ = B.triad(S["ra"], S["dec"]); T = cKDTree(X, leafsize=32, balanced_tree=False, compact_nodes=False); p, e = S["parallax"], S["parallax_error"]; G = S["phot_g_mean_mag"]
    d, j = T.query(X, k=5, distance_upper_bound=float(SIN * p.max() / AS), workers=2); i = np.repeat(np.arange(n), 4); j = j[:, 1:].ravel(); th = d[:, 1:].ravel() * AS; q = np.isfinite(th); i, j, th = i[q], j[q], th[q]
    first = (G[i] < G[j]) | ((G[i] == G[j]) & (i < j)); q = first & (th < SIN * p[i]) & (th > .5) & (abs(p[i] - p[j]) < np.where(th < 4, 6, 3) * np.hypot(e[i], e[j])); i, j, th = i[q], j[q], th[q]
    dm = np.hypot(S["pmra"][i] - S["pmra"][j], S["pmdec"][i] - S["pmdec"][j]); q = dm < .44428 * p[i] ** 1.5 * th ** -.5 + 2 * np.hypot(S["pmra_error"][i], S["pmra_error"][j]); i, j, th, dm = i[q], j[q], th[q], dm[q]; print("inner pairs, 0.5 arcsec to %.0f kAU:" % SIN, len(i))
    w1, w2 = e[i] ** -2., e[j] ** -2.; pc = (w1 * p[i] + w2 * p[j]) / (w1 + w2); D = 1e3 / pc; m1, m2 = [L.mass(G[k] - 5 * np.log10(D / 10)) for k in (i, j)]; f = m1 / (m1 + m2); C = f[:, None] * X[i] + (1 - f)[:, None] * X[j]; C /= np.linalg.norm(C, axis=1)[:, None]
    if shift: ra, de = np.degrees(np.arctan2(C[:, 1], C[:, 0])), np.degrees(np.arcsin(C[:, 2])); C, _, _ = B.triad((ra + shift / np.cos(np.radians(de))) % 360, de)
    mc = f[:, None] * np.stack([S["pmra"][i], S["pmdec"][i]], 1) + (1 - f)[:, None] * np.stack([S["pmra"][j], S["pmdec"][j]], 1); H = T.query_ball_point(C, SOUT * pc / AS, workers=2); k = np.repeat(np.arange(len(H)), [len(x) for x in H]); c = np.concatenate([np.asarray(x, int) for x in H if len(x)]); q = (c != i[k]) & (c != j[k]); k, c = k[q], c[q]
    to = 2 * np.arcsin(.5 * np.linalg.norm(C[k] - X[c], axis=1)) * AS; so = to / pc[k]; ec = (w1 + w2)[k] ** -.5; lim = .44428 * pc[k] ** 1.5 * to ** -.5 + 2 * np.sqrt(S["pmra_error"][c] ** 2 + np.maximum(S["pmra_error"][i[k]], S["pmra_error"][j[k]]) ** 2)
    q = (so > .6) & (so > 2 * th[k] / pc[k]) & (abs(pc[k] - p[c]) < 3 * np.hypot(e[c], ec)) & (np.hypot(mc[k, 0] - S["pmra"][c], mc[k, 1] - S["pmdec"][c]) < lim); k, c, to, so = k[q], c[q], to[q], so[q]
    return dict(i=i[k], j=j[k], c=c, to=to, so=so, ti=th[k], si=th[k] / pc[k], f=f[k], m1=m1[k], m2=m2[k], dmi=dm[k], pair=k, npair=np.array(len(i)))


if __name__ == "__main__":
    S = stars(); print("stars", len(S["ra"]))
    if sys.argv[1] == "find": R = search(S); print("inner pair with a third star at 0.6 to 60 kAU:", len(R["c"])); np.savez(OUT / "triples.npz", **R)
    if sys.argv[1] == "shift":
        for n, x in enumerate((1., -1., 2., -2.)): R = search(S, x); print("moved by %.0f degrees: chance companions" % x, len(R["c"])); np.savez(OUT / ("chance_%d.npz" % n), **R)
