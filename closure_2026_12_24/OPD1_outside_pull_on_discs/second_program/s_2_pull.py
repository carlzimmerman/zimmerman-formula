"""Pull at each disc from the map's own galaxies: arrows added one by one; and the same with the map turned about us 60 times."""
from s_1_tools import *
import io, contextlib, time
from scipy import fft
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree
t0 = time.time(); src = open(os.path.join(sur.C23, 'SND2_discs_on_tested_distances', 'second_program', 's_1_map.py')).read()
src = src[:src.index("vel = vel + VEXT[:")]; ns = {'__name__': 'map'}          # the frozen map's own program, run again, nothing saved
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src, 'map', 'exec'), ns)
o, r, L, n = (ns[k] for k in ('o', 'r', 'L', 'n')); X = (n[o] * r[o, None]).astype(np.float32); w = (L[o] / (ns['rho'] / CELL ** 3) * BETA * 100 / (4 * np.pi)).astype(np.float32)
cz2, n2, lab = ns['cz'][o], n[o], ns['lab'][o]; print('galaxies with a place', len(w), ' seconds %.0f' % (time.time() - t0), flush=True)
N2 = 2 * NG; k = np.fft.fftfreq(N2, 1 / N2) * CELL; K = np.stack(np.meshgrid(k, k, k, indexing='ij')).astype(np.float32); rr2 = (K ** 2).sum(0)
def grid(mass, s):
    D = fft.rfftn(mass.astype(np.float32), s=(N2,) * 3, workers=2); g = (rr2 + s * s) ** -1.5
    return np.stack([fft.irfftn(D * fft.rfftn(-K[i] * g, workers=2), s=(N2,) * 3, workers=2)[:NG, :NG, :NG] for i in range(3)])
back = grid(ns['vol'] * (BETA * 100 / (4 * np.pi) * CELL ** 3), .7)             # even background, to be taken off
far4 = grid(ns['paint'](X.astype(float), w.astype(float)), 4.) - back
at = lambda F, p: np.stack([map_coordinates(F[i], (p.T + BOX / 2) / CELL, order=1, mode='nearest') for i in range(3)], 1)
SOFT = (.7, 2., 4.)
def direct(p, own):
    """Flow velocity (km/s) at places p, for each softening; own: list of (disc, galaxy) pairs left out."""
    out = np.zeros((len(SOFT), len(p), 3))
    for a in range(0, len(p), 40):
        q = p[a:a + 40].astype(np.float32); dx = [X[None, :, i] - q[:, None, i] for i in range(3)]; d2 = dx[0] ** 2 + dx[1] ** 2 + dx[2] ** 2
        for j, s in enumerate(SOFT):
            g = w * (d2 + np.float32(s * s)) ** np.float32(-1.5); m = (own[0] >= a) & (own[0] < a + 40); g[own[0][m] - a, own[1][m]] = 0
            for i in range(3): out[j, a:a + 40, i] = np.einsum('ij,ij->i', g, dx[i])
    return out - at(back, p) + VEXT
d, M, F = sur.load(); T = cKDTree(n2)
def owns(D):
    P = T.query_ball_point(unit(D.ra, D.dec), np.radians(1 / 60)); c = D.Dz.values * 70
    pr = [(i, j) for i, l in enumerate(P) for j in l if abs(cz2[j] - c[i]) < 300]; return np.array(pr).T
ow = owns(d); print('discs with an own entry', len(np.unique(ow[0])), 'of', len(d)); V = direct(places(d), ow); print('direct sums done, seconds %.0f' % (time.time() - t0), flush=True)
Vz = direct(places(d, 'Dz'), ow); mv = rfs.speeds(M, d) * 600
for j, s in enumerate(SOFT):
    a = V[j].ravel(); b = mv.ravel(); print('softened at %.1f: against the map streams: r %.3f, slope %.3f; length middle %.0f km/s = %.4f a0, nine in ten above %.4f, one in ten above %.4f a0' % (s, np.corrcoef(a, b)[0, 1], (a @ b) / (b @ b), *(np.median(np.linalg.norm(V[j], axis=1)) * np.array([1, TO_A0])), *(np.percentile(np.linalg.norm(V[j], axis=1), [10, 90]) * TO_A0)))
f = at(far4, places(d)) + VEXT; print('far pull off the grid against arrows: r %.4f, slope %.3f' % (np.corrcoef(f.ravel(), V[2].ravel())[0, 1], (f.ravel() @ V[2].ravel()) / (V[2] ** 2).sum()))
TG = cKDTree(X); REACH = 15.
def quick(p):
    """Far pull off the grid; softer ones by adding the near galaxies' difference (all within 15 Mpc/h)."""
    f = at(far4, p) + VEXT; S = cKDTree(p).sparse_distance_matrix(TG, REACH, output_type='coo_matrix'); i, j = S.row, S.col; d2 = S.data ** 2; dx = X[j] - p[i]; out = []
    for s in SOFT[:2]: g = w[j] * ((d2 + s * s) ** -1.5 - (d2 + 16.) ** -1.5); out.append(f + np.stack([np.bincount(i, g * dx[:, c], len(p)) for c in range(3)], 1))
    return np.stack(out + [f])
q = quick(places(d)); no = np.setdiff1d(np.arange(len(d)), ow[0]); l = lambda v: np.log10(np.linalg.norm(v[no], axis=1)); print('quick way for the turned maps against arrows, discs without own entry: full, scatter of log pull %.3f, middle shift %+.3f' % (np.std(l(q[0]) - l(V[0])), np.median(l(q[0]) - l(V[0]))), flush=True)
rng = np.random.default_rng(131); p0 = places(d); tu = np.array([np.linalg.norm(quick(p0 @ R), axis=2) for R in rfs.turns(60, rng)]) * TO_A0
# made-up check of blur: every group of the map and every disc moved along the line of sight, pull read again
gi = np.unique(lab, return_inverse=True)[1]; blur = []; X0 = X.copy()
for sg, sd in ((100, 150), (150, 250), (200, 300)):
    X = (X0 + n2 * (rng.normal(0, sg / 100, gi.max() + 1)[gi])[:, None]).astype(np.float32); TG = cKDTree(X); far4 = grid(ns['paint'](X.astype(float), w.astype(float)), 4.) - back
    blur.append(np.linalg.norm(quick(p0 + unit(d.ra, d.dec) * rng.normal(0, sd / 100, len(d))[:, None]), axis=2) * TO_A0)
np.savez(os.path.join(EXT, 'pull.npz'), p=np.linalg.norm(V, axis=2) * TO_A0, pz=np.linalg.norm(Vz, axis=2) * TO_A0, turned=tu.astype(np.float32), quick=np.linalg.norm(q, axis=2) * TO_A0, blur=np.array(blur), ra=d.ra.values)
print('turned maps: middle full pull %.4f a0, far %.4f; seconds %.0f' % (np.median(tu[:, 0]), np.median(tu[:, 2]), time.time() - t0))
