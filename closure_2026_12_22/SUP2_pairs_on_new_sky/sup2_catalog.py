"""SUP2 step 1 (FROZEN_CRITERIA.md): lone pairs (part A, SUP1's rules) and lone groups of three or more (part B) with matched singles, on DECADE or KiDS sky. Reads no shear. python3 -B sup2_catalog.py <A|B|W|C> <decade|kids|kidsold|deep> -> _external_data/sup2/<part>_<sky>/cat.npz. W = part A's wide row (0.6 dex, up to 11.6); C = SDSS pairs (deep = its stricter depth row)."""
import os, sys, time; os.environ["OPENBLAS_NUM_THREADS"] = "1"; sys.dont_write_bytecode = True; import numpy as np; from astropy.io import fits; from scipy.spatial import cKDTree; from scipy.sparse import coo_matrix; from scipy.sparse.csgraph import connected_components
HERE = os.path.dirname(os.path.abspath(__file__)); X = os.path.join(HERE, "..", "..", "_external_data"); W = os.path.join(X, "sup2"); sys.path.insert(0, os.path.join(HERE, "..", "SUP1_do_two_pull_like_two")); from sup1_catalog import DC, flat, match, CC
SEEDS = [20261222 + i for i in range(5)]; FN = os.path.join("desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits")
def P(s): print(s, flush=True)
def load(old=False):
    D = fits.open(os.path.join(X, FN) if old else os.path.join(X, "mss1", "shadow", "repo", "_external_data", FN), memmap=True)[1].data; ra, de, z = (np.array(D[n], float) for n in ("RA", "DEC", "Z")); s = (z > .05) & (z < .5); lm, q, fl, ap = (np.array(D[n])[s].astype(float) for n in ("LOGMSTAR", "QUIESCENT", "Z_ASSIGNED_FLAG", "APP_MAG_R")); return ra[s], de[s], z[s], lm, q, fl, ap
def cells(sky, M, ra, de):
    R0, D0, C = (float(sky[k]) for k in ("R0", "D0", "C")); r = (ra - R0) % 360 if float(sky["wrap"]) else ra - R0; i, j = np.floor(r / C).astype(int), np.floor((de - D0) / C).astype(int); g = (i >= 0) & (j >= 0) & (i < M.shape[0]) & (j < M.shape[1]); o = np.zeros(len(ra), bool); o[g] = M[i[g], j[g]]; return o
def skies(sky, ra, de):
    """in the sky wanted; and a label (fresh KiDS cells, or DECADE north)"""
    k = dict(np.load(os.path.join(X, "fsk1", "sky.npz"))); k["wrap"] = 0.; F, O = cells(k, k["FRESH"], ra, de), cells(k, k["OLD"], ra, de); ki = (F | O) & (ra > 120) & (ra < 245) & (np.abs(de) < 6.9)
    if sky.startswith("kids"): return ki, F
    n = dict(np.load(os.path.join(W, "sky_C.npz" if sky in ("sdss", "deep") else "sky_A.npz"))); return cells(n, n["M"], ra, de) & ~(F | O), (ra > 95) & (ra < 285)
def main(part, sky):
    if part == "C": D = np.load(os.path.join(W, "sdss.npz")); ra, de, z, lm, q = (D[k].astype(float) for k in ("ra", "dec", "z", "lm", "red")); fl = ap = np.zeros(len(z))
    else: ra, de, z, lm, q, fl, ap = load(sky == "kidsold")
    two = part in "AC"; z0, z1 = (.04, .2) if part == "C" else (.08, .45); r, d = np.radians(ra), np.radians(de); u = np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]; DA = DC(z) / (1 + z); spec = (fl == 0) | (fl == -1); on, lab_ = skies(sky, ra, de); top = 11.4 if two else 11.6; dex = .4 if two else .6; on = on & D["new"] & (lm - (.4 if sky == "deep" else .2) > D["lim"]) if part == "C" else on
    big = np.flatnonzero(on & spec & (lm >= 10.5) & (lm < top) & (z > z0) & (z < z1)); S = np.flatnonzero(spec & (lm >= 10.1)); U = np.flatnonzero(~spec); bad = np.zeros(len(big), bool)
    if len(U): a, n = flat(cKDTree(u[U]).query_ball_point(u[big], .3 / DA[big], workers=2)); bad[a[ap[U[n]] < ap[big[a]] + .5]] = True
    T = cKDTree(u[S]); G_, H_, A_, V_ = [], [], [], []
    for i in range(0, len(big), 60000): b = big[i:i + 60000]; a, n = flat(T.query_ball_point(u[b], 1. / DA[b], workers=2)); g, h = b[a], S[n]; dv = np.abs(z[h] - z[g]) / (1 + z[g]) * CC; k = (g != h) & (dv < 1000) & (lm[h] > lm[g] - (.4 if two else 1.)); A_.append(a[k] + i); G_.append(g[k]); H_.append(h[k]); V_.append(dv[k])
    a, g, h, dv = map(np.concatenate, (A_, G_, H_, V_)); dist = np.sqrt(((u[h] - u[g]) ** 2).sum(1)) * DA[g]; near = lm[h] > lm[g] - .4; cnt = np.bincount(a[near], minlength=len(big)); sing = big[(cnt == 0) & ~bad]
    if two:
        one = np.full(len(z), -1); w1 = cnt[a] == 1; one[g[w1]] = h[w1]; ok = np.zeros(len(z), bool); ok[big[~bad]] = True; k = w1 & (g < h) & (one[h] == g) & ok[g] & ok[h] & (dist >= .02) & (dist < .3) & (dv < 500); mem = np.c_[g[k], h[k]]; dd, vv = dist[k], dv[k]; mem = [m for m in mem]
    else:                        # linked by 300 kpc and 500 km/s among galaxies above 10.5; nobody else above the lightest member less 0.4 dex within 1 Mpc and 1000 km/s
        p = np.full(len(z), -1); p[big] = np.arange(len(big)); k = (p[h] >= 0) & (dist < .3) & (dv < 500); nc, l = connected_components(coo_matrix((np.ones(k.sum()), (p[g[k]], p[h[k]])), shape=(len(big),) * 2), directed=False); N = np.bincount(l); lo, hi = np.full(nc, 99.), np.zeros(nc); np.minimum.at(lo, l, lm[big]); np.maximum.at(hi, l, lm[big]); no = np.zeros(nc, bool); no[l[bad]] = True; lg = l[p[g]]; lh = np.where(p[h] >= 0, l[p[h]], -1); no[lg[(lm[h] > lo[lg] - .4) & (lh != lg)]] = True; want = (N == 2) if part == "W" else (N >= 3) & (N <= 8); c = np.flatnonzero(want & ~no & (hi - lo < dex)); o = np.argsort(l, kind="stable"); st = np.searchsorted(l[o], np.arange(nc + 1)); mem = [big[o[st[t]:st[t + 1]]] for t in c]
        dd = np.array([np.sqrt(((u[m][:, None] - u[m][None]) ** 2).sum(-1)).max() * DA[m[0]] for m in mem]); vv = np.array([np.ptp(z[m]) / (1 + z[m[0]]) * CC for m in mem])
        if part == "W": k = (dd >= .02) & (dd < .3); mem, dd, vv = [m for m, x in zip(mem, k) if x], dd[k], vv[k]
    own = np.repeat(np.arange(len(mem)), [len(m) for m in mem]); fm = np.concatenate(mem); P(f"{part} {sky}: singles {len(sing):,}; systems {len(mem):,} with {len(fm):,} members {np.bincount([len(m) for m in mem]).tolist()}"); K = 20; F = []
    for sd in SEEDS:
        rng = np.random.default_rng(sd)
        if two: mA, mB = (match(lm[x], z[x], q[x] == 1, lm[sing], z[sing], q[sing] == 1, K, rng) for x in (fm[::2], fm[1::2])); f = np.empty((len(fm), K), int); f[::2], f[1::2] = mA, mB
        else: f = match(lm[fm], z[fm], q[fm] == 1, lm[sing], z[sing], q[sing] == 1, K, rng)
        F.append((f, rng))
    good = np.ones(len(mem), bool); good[own[(F[0][0][:, 0] < 0)]] = False; km = good[own]; new = np.cumsum(good) - 1; fm, own = fm[km], new[own[km]]; mem = [m for m, x in zip(mem, good) if x]; dd, vv = dd[good], vv[good]; ns = len(mem); wt = np.ones(len(fm)) if two else 10 ** (lm[fm] - 11); cen = np.stack([np.bincount(own, wt * u[fm, i], ns) for i in range(3)], 1); cen /= np.linalg.norm(cen, axis=1)[:, None]; zp = np.bincount(own, z[fm]) / np.bincount(own); off = np.repeat(dd / 2, 2) if two else np.sqrt(((u[fm] - cen[own]) ** 2).sum(1)) * DA[fm]
    fr, fd, fz, sid = [], [], [], []
    for f, rng in F:
        f = f[km]
        if two: fp = np.concatenate([f[::2], f[1::2]], 1); th = rng.random(fp.shape) * 2 * np.pi; t = np.empty((len(fm), K)); t[::2], t[1::2] = th[:, :K], th[:, K:]
        else: t = rng.random(f.shape) * 2 * np.pi
        s = sing[f]; o = np.degrees(off[:, None] / DA[s]); fr.append(ra[s] + o * np.cos(t) / np.cos(np.radians(de[s]))); fd.append(de[s] + o * np.sin(t)); fz.append(z[s]); sid.append(s)
    P(f"  kept {ns:,}; z median {np.median(zp):.3f}, log star mass of members {np.median(lm[fm]):.3f}, widest separation median {np.median(dd) * 1e3:.0f} kpc; mean member less single: log star mass {np.mean(lm[fm] - lm[np.concatenate(sid, 1)].mean(1)):+.4f}, z {np.mean(z[fm] - np.concatenate(fz, 1).mean(1)):+.4f}")
    o = os.path.join(W, f"{part}_{sky}"); os.makedirs(o, exist_ok=True); cr = np.degrees(np.arctan2(cen[:, 1], cen[:, 0])) % 360
    np.savez(os.path.join(o, "mem.npz"), ra=cr, dec=np.degrees(np.arcsin(cen[:, 2])), z=zp, d=dd * 1e3, dv=vv, own=own, lm=lm[fm], red=q[fm] == 1, mz=z[fm], off=off * 1e3, mra=ra[fm], mde=de[fm], n=np.bincount(own), lab=lab_[fm[np.searchsorted(own, np.arange(ns))]], fra=np.stack(fr), fde=np.stack(fd), fz=np.stack(fz), sid=np.stack(sid))
if __name__ == "__main__": T0 = time.time(); main(*sys.argv[1:3]); P(f"  {time.time() - T0:.0f} s")
