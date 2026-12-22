"""SUP1 step 1 (FROZEN_CRITERIA.md, 46dd81fda5): lone pairs, lone singles, matched singles with shifted centres. Reads no shear. -> _external_data/sup1/cat.npz"""
import os, sys, time; os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np; from astropy.io import fits; from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); EXT = os.path.join(HERE, "..", "..", "_external_data"); W = os.path.join(EXT, "sup1"); CC = 299792.458; T0 = time.time(); L_ = []
def P(s): print(s, flush=True); L_.append(s)
def DC(z, n=4096): zz = np.linspace(0, 1.5, n); E = np.sqrt(.3 * (1 + zz) ** 3 + .7); return np.interp(z, zz, np.r_[0, np.cumsum(.5 * (1 / E[1:] + 1 / E[:-1]) * np.diff(zz))]) * CC / 70
def flat(nb): n = np.array([len(x) for x in nb]); return np.repeat(np.arange(len(nb)), n), np.concatenate([np.asarray(x, int) for x in nb])
def match(lm, z, red, sl, sz, sred, K, rng):
    """K singles per member: within 0.05 dex and 0.02 in z, same colour; widened once to 0.1 and 0.04; -1 where fewer"""
    out = np.full((len(lm), K), -1)
    for c in (True, False):
        S = np.flatnonzero(sred == c); T = cKDTree(np.c_[sl[S] / .05, sz[S] / .02]); m = np.flatnonzero(red == c)
        for f in (1., 2.):
            m = m[out[m, 0] < 0]
            for t, n in zip(m, T.query_ball_point(np.c_[lm[m] / .05, z[m] / .02], f, p=np.inf)):
                if len(n) >= 5: out[t] = S[rng.choice(np.asarray(n), K, len(n) < K)]
    return out
if __name__ == "__main__":
    D = fits.open(os.path.join(EXT, "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data
    ra, de, z = (np.array(D[n], float) for n in ("RA", "DEC", "Z")); s = (np.abs(de) < 7.5) & (ra > 119) & (ra < 246) & (z > .05) & (z < .5); ra, de, z = ra[s], de[s], z[s]; lm, q, fl, ap = (np.array(D[n])[s].astype(float) for n in ("LOGMSTAR", "QUIESCENT", "Z_ASSIGNED_FLAG", "APP_MAG_R"))
    r, d = np.radians(ra), np.radians(de); u = np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]; DA = DC(z) / (1 + z); spec = (fl == 0) | (fl == -1)
    sk = np.load(os.path.join(EXT, "fsk1", "sky.npz")); FR, OL = sk["FRESH"], sk["OLD"]; R0, D0, C = (float(sk[k]) for k in ("R0", "D0", "C")); i, j = np.clip(((ra - R0) / C).astype(int), 0, FR.shape[0] - 1), np.clip(((de - D0) / C).astype(int), 0, FR.shape[1] - 1)
    big = np.flatnonzero((FR | OL)[i, j] & (ra > R0) & (ra < 245) & (np.abs(de) < 6.9) & spec & (lm >= 10.5) & (lm < 11.4) & (z > .08) & (z < .45)); S = np.flatnonzero(spec & (lm >= 10.1)); U = np.flatnonzero(~spec)
    a, n = flat(cKDTree(u[U]).query_ball_point(u[big], .3 / DA[big], workers=2)); bad = np.zeros(len(big), bool); bad[a[ap[U[n]] < ap[big[a]] + .5]] = True
    a, n = flat(cKDTree(u[S]).query_ball_point(u[big], 1. / DA[big], workers=2)); g, h = big[a], S[n]; dv = np.abs(z[h] - z[g]) / (1 + z[g]) * CC; k = (g != h) & (dv < 1000) & (lm[h] > lm[g] - .4); a, g, h, dv = a[k], g[k], h[k], dv[k]; dist = np.sqrt(((u[h] - u[g]) ** 2).sum(1)) * DA[g]
    cnt = np.bincount(a, minlength=len(big)); one = np.full(len(z), -1); w1 = cnt[a] == 1; one[g[w1]] = h[w1]; ok = np.zeros(len(z), bool); ok[big[~bad]] = True; sing = big[(cnt == 0) & ~bad]
    k = w1 & (g < h) & (one[h] == g) & ok[g] & ok[h] & (dist >= .02) & (dist < .3) & (dv < 500); A, B, d_, v_ = g[k], h[k], dist[k], dv[k]; P(f"singles {len(sing):,}; pairs {len(A):,}")
    rng = np.random.default_rng(20261222); K = 20; mA, mB = (match(lm[x], z[x], q[x] == 1, lm[sing], z[sing], q[sing] == 1, K, rng) for x in (A, B)); k = (mA[:, 0] >= 0) & (mB[:, 0] >= 0); A, B, d_, v_, mA, mB = (x[k] for x in (A, B, d_, v_, mA, mB)); P(f"pairs with singles for each member {len(A):,}; z median {np.median(z[A]):.3f}, log star mass {np.median(np.r_[lm[A], lm[B]]):.3f}, d median {np.median(d_) * 1e3:.0f} kpc, both red {np.mean((q[A] == 1) & (q[B] == 1)):.2f}")
    m = u[A] + u[B]; m /= np.linalg.norm(m, axis=1)[:, None]; zp = .5 * (z[A] + z[B]); F = np.concatenate([mA, mB], 1); th = rng.random(F.shape) * 2 * np.pi; f = sing[F]; off = np.degrees(d_[:, None] / 2 / DA[f])
    P(f"mean member less single: log star mass {np.mean(np.c_[lm[A], lm[B]].mean(1) - lm[f].mean(1)):+.4f}, z {np.mean(zp - z[f].mean(1)):+.4f}")
    np.savez(os.path.join(W, "cat.npz"), ra=np.degrees(np.arctan2(m[:, 1], m[:, 0])) % 360, dec=np.degrees(np.arcsin(m[:, 2])), z=zp, d=d_ * 1e3, dv=v_, l1=lm[A], l2=lm[B], r1=q[A] == 1, r2=q[B] == 1, fresh=FR[i[A], j[A]], fra=ra[f] + off * np.cos(th) / np.cos(np.radians(de[f])), fde=de[f] + off * np.sin(th), fz=z[f], flm=lm[f], ffresh=FR[i[f], j[f]], sid=f); P(f"{time.time() - T0:.0f} s"); open("sup1_catalog.out", "w").write("\n".join(L_) + "\n")
