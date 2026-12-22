"""RDS1, addendum A2: is the quadratic in the four table errors good where the sharper test uses it (two errors added: sd 1.41, or 2.1 with errors x 1.5)? Exact bends at fresh normal draws against the quadratic. Made-up errors only. python3 -B sharp_poly_check.py <foot> <halo>"""
import sys, runpy; from rds1_lib import *; foot, halo = sys.argv[1:3]; h, g = 0.2, 0.5; Mc, Rc, rc = counted(); M, R2, rs = (M0, R0, rs0) if halo == "table" else (AMOUNT[foot][int(halo[1]) - 1] * Mc, Rc, rc); be = np.polyfit(np.log10(Mb), np.log10(M), 1)[0]
def poly(u): return np.concatenate([np.ones((1,) + u.shape[1:]), u] + [(u[i] * u[j])[None] for i in range(4) for j in range(i, 4)])
Z = np.load(os.path.join(XD, f"sharp_poly_{foot}_{halo}_{h}_{g}.npz")); rng = np.random.default_rng(77)
for sd in (1.0, 1.41, 2.1):
    r = {k: [] for k in ("rigid", "live1", "live2")}
    for _ in range(12):
        u = sd * rng.normal(size=4); f1, f2, fh, fc = 10 ** (np.array([0.2, 0.1, 0.2, 0.1]) * u); Mo = M * f1 ** be * fh; c = (Mo / M) ** (1 / 3); b = bends_raw(foot, h, g, Mb * f1, T50 * f2, Mo, R2 * c, rs * c * fc, OB, KAP[h])
        for k in r: r[k].append(np.exp(poly(u[:, None])[:, 0] @ Z[k]) / b[k])
    for k in r: q = np.array(r[k]); print(f"{foot} {halo} {k} sd {sd}: quadratic over exact, 2.5 16 50 84 97.5 per cent {np.nanpercentile(q, [2.5, 16, 50, 84, 97.5]).round(3)}; exact bends not positive {np.mean(~(q > 0)):.4f}", flush=True)
