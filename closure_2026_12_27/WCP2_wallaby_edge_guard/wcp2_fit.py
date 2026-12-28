"""WCP2 (wcp1_fit.py with a smooth gas profile and an edge guard): a rotating disc of gas fitted straight to a hydrogen cube (WALLABY: 6 arcsec pixels, 30 arcsec beam, 18.5 kHz channels).
fit(cube, freq, start=None) finds the galaxy by itself: no mask, tilt or curve of the survey's team is used.
Rings 15 arcsec wide; one centre, speed, tilt, angle and spread for the whole disc; speed free in each ring (held smooth), gas in each ring solved for, never negative.
Speeds are in the galaxy's own frame, c (f_sys/f - 1). Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED."""
import numpy as np
from scipy.ndimage import gaussian_filter, label, binary_dilation
from scipy.optimize import least_squares, nnls
from scipy.special import erf
import scipy.sparse as sp
C = 299792.458; PIX = 6.0; BEAM = 30.0; SB = BEAM / 2.3548 / PIX; RING = 15.0; PB = 1.1331 * (BEAM / PIX) ** 2; MSUN = 9.83     # 1 Jy/beam km/s = 9.83 Msun/pc2 at 30 arcsec
D2R = np.pi / 180


def basis(q, V, sv, edge, shape, nr, thick=0.0, bend=None, rng=None):
    """cube of each ring at 1 Msun/pc2 face-on, in Jy/beam. q: x0 y0 (pixels) vsys inc pa(degrees, from north to east, receding side); edge: channel edges in km/s, rising"""
    ny, nx = shape; R, P, W, K = [], [], [], []
    for k in range(nr):
        for j in range(3):
            r = RING * (k + (j + .5) / 3); n = max(16, int(np.ceil(2 * np.pi * r / 5.0))); p = (np.arange(n) + .5 * (j % 2)) * 2 * np.pi / n
            R.append(np.full(n, r)); P.append(p); W.append(np.full(n, 2 * np.pi * r * RING / 3 / n / PIX ** 2)); K.append(np.full(n, k))
    R, P, W, K = map(np.concatenate, (R, P, W, K)); inc = np.full(len(R), q[3]); pa = np.full(len(R), q[4])
    if bend is not None: t = np.clip((R / (nr * RING) - .5) / .5, 0, 1); inc = np.clip(inc + bend[0] * t, 5, 89); pa = pa + bend[1] * t
    i, a = inc * D2R, pa * D2R; X, Y = R * np.cos(P), R * np.sin(P) * np.cos(i)
    if thick: Y = Y + rng.normal(0, thick, len(R)) * np.sin(i)
    x = q[0] + (-X * np.sin(a) - Y * np.cos(a)) / PIX; y = q[1] + (X * np.cos(a) - Y * np.sin(a)) / PIX          # east is to the left
    rc = RING * (np.arange(nr) + .5); vr = np.interp(R, np.r_[0, rc], np.r_[0, V]) * np.cos(P) * np.sin(i) + q[2]
    G = .5 * (1 + erf((edge[None, :] - vr[:, None]) / (np.sqrt(2) * sv))); F = np.diff(G, axis=1) / np.diff(edge)[None, :] * (W / MSUN)[:, None]
    ix, iy = np.floor(x).astype(int), np.floor(y).astype(int); fx, fy = x - ix, y - iy; I, J, U = [], [], []; n = np.arange(len(R))
    for dx, dy, w in ((0, 0, (1 - fx) * (1 - fy)), (1, 0, fx * (1 - fy)), (0, 1, (1 - fx) * fy), (1, 1, fx * fy)):
        xx, yy = ix + dx, iy + dy; ok = (xx >= 0) & (xx < nx) & (yy >= 0) & (yy < ny); I.append((K * ny * nx + yy * nx + xx)[ok]); J.append(n[ok]); U.append(w[ok])
    M = sp.csr_matrix((np.concatenate(U), (np.concatenate(I), np.concatenate(J))), shape=(nr * ny * nx, len(R))) @ F
    B = M.reshape(nr, ny, nx, -1).astype(np.float32); return gaussian_filter(gaussian_filter(B, SB, axes=(1,), truncate=3.5), SB, axes=(2,), truncate=3.5)


def find(cube, rms, at=None):
    """the galaxy's own patch: smoothed, above 3.5 sigma, joined; the patch at (or nearest to) the given place, else the brightest"""
    s = gaussian_filter(np.nan_to_num(cube), (1.3, SB, SB)); n = 1.4826 * np.median(abs(s - np.median(s))); L, k = label(s > 3.5 * n, structure=np.ones((3, 3, 3)))
    if not k: return None
    f = np.bincount(L.ravel(), weights=np.nan_to_num(cube).ravel()); f[0] = 0
    if at is not None:
        b = L[:, max(0, int(at[1]) - 4):int(at[1]) + 5, max(0, int(at[0]) - 4):int(at[0]) + 5].ravel(); b = np.bincount(b[b > 0], minlength=k + 1); f = f * (b > 0)
        if f.max() <= 0: return None
    m = L == f.argmax(); z = np.zeros((3, 3, 3), bool); z[1] = True; z[:, 1, 1] = True; return binary_dilation(m, z, iterations=4)


def guard(r, V, last):
    """past half the reach: stop before a ring that falls 0.08 dex below what a pull with all its mass inside would leave, or leaps by 0.06 dex"""
    top = np.maximum.accumulate(V * np.sqrt(r))
    for k in range(max(2, (last + 1) // 2), last + 1):
        if np.log10(V[k] * np.sqrt(r[k]) / top[k]) < -.08 or np.log10(V[k] / V[k - 1]) > .06: return k - 1, last - k + 1
    return last, 0


def fit(cube, freq, at=None, starts=(0, -14, 14), full=False):
    if freq[0] < freq[-1]: cube, freq = cube[::-1], freq[::-1]                                   # speed rises with index
    cube = np.nan_to_num(np.asarray(cube, float)); lo = cube[cube < 0]; rms = np.sqrt((lo ** 2).mean()); m = find(cube, rms, at)
    if m is None: return dict(ok=False, why="not found")
    zz, yy, xx = [np.where(m.any(ax))[0] for ax in ((1, 2), (0, 2), (0, 1))]; z0, z1 = zz[0], zz[-1] + 1; y0, y1 = max(0, yy[0] - 5), min(cube.shape[1], yy[-1] + 6); x0, x1 = max(0, xx[0] - 5), min(cube.shape[2], xx[-1] + 6)
    d = cube[z0:z1, y0:y1, x0:x1]; mk = m[z0:z1, y0:y1, x0:x1]; f = freq[z0:z1]; fs = f.mean(); v = C * (fs / f - 1); e = np.r_[v[0] - (v[1] - v[0]) / 2, (v[1:] + v[:-1]) / 2, v[-1] + (v[-1] - v[-2]) / 2]
    dm = np.where(mk, d, 0); m0 = np.clip(dm.sum(0), 0, None); Y, X = np.mgrid[:m0.shape[0], :m0.shape[1]]; w = m0 / m0.sum(); cx, cy = (w * X).sum(), (w * Y).sum()
    if at is not None: cx, cy = at[0] - x0, at[1] - y0
    sp1 = np.clip(dm.sum((1, 2)), 0, None); h = np.where(sp1 > .2 * np.sort(sp1)[-3:].mean())[0]; va, vb = v[h[0]], v[h[-1]]; vs = (va + vb) / 2; hw = (vb - va) / 2
    g = m0 > .15 * m0.max(); m1 = np.where(g, (dm * v[:, None, None]).sum(0) / np.maximum(m0, 1e-30), 0); A = np.c_[X[g] - cx, Y[g] - cy, np.ones(g.sum())]; c = np.linalg.lstsq(A * np.sqrt(m0[g])[:, None], m1[g] * np.sqrt(m0[g]), rcond=None)[0]; pa = np.degrees(np.arctan2(-c[0], c[1]))
    ca, sa = np.cos(pa * D2R), np.sin(pa * D2R); maj, mnr = -(X - cx) * sa + (Y - cy) * ca, (X - cx) * ca + (Y - cy) * sa; s1, s2 = (w * maj ** 2).sum() - SB ** 2, (w * mnr ** 2).sum() - SB ** 2; ba = np.sqrt(np.clip(s2, .02, None) / max(s1, .5)); inc = np.degrees(np.arccos(np.clip(ba, .15, .9)))
    sig = 1.4826 * np.median(abs(cube - np.median(cube))) * np.sqrt(np.maximum(mk.sum(0), 1)); prof = [(m0 / sig)[(abs(mnr) < 2.5) & (abs(abs(maj) * PIX - RING * (k + .5)) < RING / 2)] for k in range(40)]
    nr = 0
    while nr < 40 and prof[nr].size and prof[nr].mean() > 3: nr += 1
    if nr < 3: return dict(ok=False, why="too small", nr=nr)
    nr = min(nr, 24); noise = 1.4826 * np.median(abs(cube - np.median(cube))) * np.sqrt(PB); wh = np.where(mk)

    D2 = np.diff(np.eye(nr), 2, axis=0); DD = D2.T @ D2 / 1.0 ** 2; sm = np.r_[25.0, 15.0, np.full(max(nr - 4, 0), 8.0)][:nr - 2]          # second steps: gas 1 Msun/pc2; speed 25, 15, then 8 km/s

    def solve(p, out=False):
        B = basis(p[:5], np.exp(p[6:]), p[5], e, m0.shape, nr); A = B.reshape(nr, -1, len(f))[:, wh[1] * m0.shape[1] + wh[2], wh[0]].T.astype(float); b = d[wh]; N = A.T @ A; N[np.diag_indices(nr)] += 1e-9 * np.trace(N); N = N + DD * noise ** 2
        T = np.linalg.cholesky(N); s, _ = nnls(T.T, np.linalg.solve(T, A.T @ b)); res = (b - A @ s) / noise; V = np.exp(p[6:]); pr = np.r_[D2 @ s, np.diff(V, 2) / sm, (p[5] - 10) / 3.0, (V[0] - V[1]) / 60.0]
        return (np.r_[res, pr], s, np.linalg.inv(N) * noise ** 2) if out else np.r_[res, pr]
    best = None; rc = RING * (np.arange(nr) + .5)
    for t in starts:
        i0 = np.clip(inc + t, 20, 84); V0 = np.maximum(hw / np.sin(i0 * D2R), 12) * (1 - np.exp(-rc / 20.0)); p0 = np.r_[cx, cy, vs, i0, pa, 10.0, np.log(V0)]
        lo_, hi_ = np.r_[cx - 5, cy - 5, vs - 60, 10, pa - 60, 4, np.full(nr, np.log(3))], np.r_[cx + 5, cy + 5, vs + 60, 88, pa + 60, 25, np.full(nr, np.log(600))]
        go = lambda p, n: least_squares(solve, np.clip(p, lo_ + 1e-6, hi_ - 1e-6), bounds=(lo_, hi_), x_scale=np.r_[1, 1, 5, 10, 10, 3, np.full(nr, .2)], diff_step=1e-3, max_nfev=n)
        try: r = go(p0, 8)
        except np.linalg.LinAlgError: continue
        if best is None or r.cost < best.cost: best = r
    if best is not None: best = go(best.x, 20)
    if best is None: return dict(ok=False, why="no fit")
    p = best.x; _, s, cs = solve(p, True); es = np.sqrt(np.diag(cs)); N = best.jac.T @ best.jac; cov = np.linalg.pinv(N); er = np.sqrt(np.diag(cov)); last = nr - 1
    # neighbouring rings share a beam, so gas is judged two rings at a time, from the outside in
    while last > 1 and (s[last] + s[last - 1]) / 2 < 3 * np.sqrt(max(cs[last, last] + cs[last - 1, last - 1] + 2 * cs[last, last - 1], 0)) / 2: last -= 1
    last, cut = guard(rc, np.exp(p[6:]), last)
    o = dict(ok=True, cut=int(cut), x=float(p[0] + x0), y=float(p[1] + y0), f_sys=float(fs / (1 + p[2] / C)), inc=float(p[3]), e_inc=float(er[3]), pa=float(p[4] % 360), sv=float(p[5]), r=rc.tolist(), V=np.exp(p[6:]).tolist(), eV=(np.exp(p[6:]) * er[6:]).tolist(), S=s.tolist(), eS=es.tolist(), last=int(last), chi2=float(2 * best.cost / max(mk.sum() / PB, 1)), sn=float(dm.sum() / (noise / np.sqrt(PB) * np.sqrt(mk.sum() * PB))), nr=int(nr))
    return o


def at_radius(o, r):
    return float(np.interp(r, np.r_[0, o["r"]], np.r_[0, o["V"]]))
