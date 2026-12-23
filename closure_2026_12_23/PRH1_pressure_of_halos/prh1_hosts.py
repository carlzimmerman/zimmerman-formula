"""PRH1 step 1: hosts and their companions, by one rule for the sky and for two simulated universes.
Host: log star mass 10.6 or more; nobody within 1.5 Mpc (projected, physical) and 2,000 km/s as heavy as the host less 0.1 dex. Companions: every galaxy with a measured redshift above the shell's star mass, 40 to 2,500 kpc, within 4,000 km/s.
python3 -B prh1_hosts.py sky|um|tng -> _external_data/prh1/hosts_<name>.npz. Reads no shear and prints no speed. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, time; os.environ["OPENBLAS_NUM_THREADS"] = "1"; sys.dont_write_bytecode = True
import numpy as np; from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", ".."); X = os.path.join(ROOT, "_external_data"); W = os.path.join(X, "prh1"); UP = os.path.join(ROOT, "closure_2026_12_22"); CC = 299792.458
SH = np.array([.05, .09, .15, .20, .26, .32]); LIM = np.array([9.5, 10., 10.3, 10.6, 10.8]); EB = np.array([10.6, 10.9, 11.2, 11.5, 11.8, 12.6]); RX, VX, DM, RO, RI, VO = 1.5, 2000., .1, 2.5, .04, 4000.; T0 = time.time()
def P(*a): print(*a, flush=True)
zz_ = np.linspace(0, 1, 4096); E_ = np.sqrt(.3 * (1 + zz_) ** 3 + .7); CO = np.r_[0, np.cumsum(.5 * (1 / E_[1:] + 1 / E_[:-1]) * np.diff(zz_))] * CC / 70.; DC = lambda z: np.interp(z, zz_, CO)
def flat(L): n = np.fromiter((len(x) for x in L), int, len(L)); return np.repeat(np.arange(len(L)), n), np.concatenate([np.asarray(x, int) for x in L]) if n.sum() else np.zeros(0, int)
def pick(ra, de, z, lm, spec, on, VC=VX):
    """sky: work in slices of redshift; returns host index and pairs (host number, galaxy, R kpc, dv)"""
    u = np.c_[np.cos(np.radians(de)) * np.cos(np.radians(ra)), np.cos(np.radians(de)) * np.sin(np.radians(ra)), np.sin(np.radians(de))]; H, PI, PJ, PR, PV = [], [], [], [], []; nh = 0; step = .01
    for z0 in np.arange(SH[0], SH[-1] - 1e-9, step):
        h = np.flatnonzero(on & spec & (lm >= EB[0]) & (z >= z0) & (z < z0 + step) & (z < SH[-1])); s = np.flatnonzero(spec & (z > z0 - .018 * (1 + z0)) & (z < z0 + step + .018 * (1 + z0)) & (lm > 9.4))
        if not len(h): continue
        T = cKDTree(u[s]); DA = DC(z[h]) / (1 + z[h]); hv = s[lm[s] > EB[0] - DM - .01]; TH = cKDTree(u[hv]); a, j = flat(TH.query_ball_point(u[h], RX / DA, workers=2)); g = hv[j]; dv = (z[g] - z[h[a]]) / (1 + z[h[a]]) * CC; bad = np.bincount(a[(g != h[a]) & (np.abs(dv) < VC) & (lm[g] > lm[h[a]] - DM)], minlength=len(h)) > 0; h = h[~bad]; DA = DA[~bad]
        q = np.searchsorted(SH, z[h], "right") - 1; a, j = flat(T.query_ball_point(u[h], RO / DA, workers=2)); g = s[j]; R = np.sqrt(((u[g] - u[h[a]]) ** 2).sum(1)) * DA[a] * 1e3; dv = (z[g] - z[h[a]]) / (1 + z[h[a]]) * CC; k = (g != h[a]) & (R > RI * 1e3) & (np.abs(dv) < VO) & (lm[g] > LIM[q[a]]); H.append(h); PI.append(a[k] + nh); PJ.append(g[k]); PR.append(R[k]); PV.append(dv[k]); nh += len(h)
    return np.concatenate(H), *(np.concatenate(v) for v in (PI, PJ, PR, PV))
def sky():
    sys.path.insert(0, os.path.join(UP, "SUP2_pairs_on_new_sky")); sys.argv = ["x", "1"]; import sup2_catalog as S2
    from astropy.io import fits; D = fits.open(os.path.join(X, "mss1", "shadow", "repo", "_external_data", S2.FN), memmap=True)[1].data; ra, de, z = (np.array(D[n], float) for n in ("RA", "DEC", "Z")); s = (z > .02) & (z < .36); ra, de, z = ra[s], de[s], z[s]; lm, q, fl, ap, mh = (np.array(D[n])[s].astype(float) for n in ("LOGMSTAR", "QUIESCENT", "Z_ASSIGNED_FLAG", "APP_MAG_R", "M_HALO")); spec = (fl == 0) | (fl == -1)
    kid = S2.skies("kids", ra, de)[0]; dec = S2.skies("decade", ra, de)[0]; H, I, J, R, V = pick(ra, de, z, lm, spec, kid | dec); un = np.flatnonzero(~spec); u = lambda i: np.c_[np.cos(np.radians(de[i])) * np.cos(np.radians(ra[i])), np.cos(np.radians(de[i])) * np.sin(np.radians(ra[i])), np.sin(np.radians(de[i]))]
    a, j = flat(cKDTree(u(un)).query_ball_point(u(H), .5 / (DC(z[H]) / (1 + z[H])), workers=2)); hid = np.bincount(a[ap[un[j]] < ap[H[a]] + .25], minlength=len(H)) > 0                                   # an unmeasured galaxy about as bright within 500 kpc
    np.savez(os.path.join(W, "hosts_sky.npz"), ra=ra[H], dec=de[H], z=z[H], lm=lm[H], red=q[H] == 1, kids=kid[H], hid=hid, mh=mh[H], I=I, R=R, V=V, lc=lm[J], rc=q[J] == 1); return z[H], lm[H], I, R, V, dict(kids=kid[H], hid=hid)
def table(z, lm, I, R, V, ex):
    c = np.digitize(lm, EB) - 1; q = np.digitize(z, SH) - 1; P(f"hosts {len(z):,}; pairs out to 2.5 Mpc and 4,000 km/s {len(I):,}; " + "; ".join(f"{k} {np.mean(v):.2f}" for k, v in ex.items()))
    Rc = np.array([280, 380, 560, 880, 1300.])
    for a in range(5):
        for b in range(5):
            h = (c == a) & (q == b); k = h[I] & (R < Rc[a]); n = (k & (np.abs(V) < 1500)).sum(); g = (k & (np.abs(V) > 2500)).sum(); P(f"  log star mass {EB[a]:.1f} to {EB[a + 1]:.1f}, z {SH[b]:.2f} to {SH[b + 1]:.2f}: hosts {h.sum():6d}, pairs inside {Rc[a]:.0f} kpc and 1,500 km/s {n:6d}, chance ones {g:5d}, true per host {(n - g) / max(h.sum(), 1):.2f}")
if __name__ == "__main__":
    os.makedirs(W, exist_ok=True); table(*sky()) if sys.argv[1] == "sky" else None; P(f"{time.time() - T0:.0f} s")
