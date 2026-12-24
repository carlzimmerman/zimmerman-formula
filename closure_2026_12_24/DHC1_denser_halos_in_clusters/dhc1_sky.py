"""DHC1: who lives in a cluster, from positions and redshifts alone (FROZEN_CRITERIA.md section 3). python3 -B dhc1_sky.py -> dhc1_sky.out and _external_data/dhc1/sky.npz. Reads no dynamical mass and no random speed of any galaxy. Information only; adopts nothing."""
import glob, os, numpy as np; from scipy.spatial import cKDTree; from astropy.io import fits
ME = os.path.dirname(os.path.abspath(__file__)); X = os.path.join(os.path.dirname(os.path.dirname(ME)), "_external_data"); C = 299792.458; H0 = 70.; OM = .3
zg = np.linspace(0, .25, 2501); Ez = np.sqrt(OM * (1 + zg)**3 + 1 - OM); DC = np.r_[0, np.cumsum((1 / Ez[1:] + 1 / Ez[:-1]) / 2 * np.diff(zg))] * C / H0; da = lambda z: np.interp(z, zg, DC) / (1 + z); E = lambda z: np.sqrt(OM * (1 + z)**3 + 1 - OM)
def xyz(ra, de): r, d = np.radians(ra), np.radians(de); return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]
def gap(v): v = np.sort(v); n = len(v); i = np.arange(1, n); return np.sqrt(np.pi) / (n * (n - 1)) * np.sum(i * (n - i) * np.diff(v))
def redshifts():
    p = os.path.join(X, "dhc1", "sdssz.npy")
    if not os.path.exists(p): Z = [np.genfromtxt(q, delimiter=",", skip_header=2, usecols=(1, 2, 3)) for q in sorted(glob.glob(os.path.join(X, "lam1_sdss_specobj_2026_11_03", "dyn_ra*.csv")))]; np.save(p, np.vstack([z for z in Z if z.ndim == 2]))
    S = np.load(p); S = S[(S[:, 2] > .008) & (S[:, 2] < .17)]; q = cKDTree(xyz(S[:, 0], S[:, 1])).query_pairs(2 / 206265., output_type="ndarray"); k = np.ones(len(S), bool); k[q[:, 1]] = False; return S[k]
def systems(S):
    P = xyz(S[:, 0], S[:, 1]); T = cKDTree(P); z = S[:, 2]; sel = np.flatnonzero((z > .015) & (z < .13)); N = np.zeros(len(S), int)
    for i, l in zip(sel, T.query_ball_point(P[sel], 2 * np.sin(.35 / da(z[sel])))): l = np.asarray(l); N[i] = (abs(z[l] - z[i]) * C / (1 + z[i]) < 1000).sum()
    used = np.zeros(len(S), bool); out = []
    for i in sel[np.argsort(-N[sel], kind="stable")]:
        if N[i] < 8 or used[i]: continue
        cen = P[i].copy(); zc = z[i]; s = 600.; ok = True
        for it in range(12):
            r2 = np.sqrt(3) * s / (10 * H0 * E(zc)); R = min(max(r2, .6), 1.) if it < 3 else r2; l = np.asarray(T.query_ball_point(cen, 2 * np.sin(R / da(zc) / 2)))
            for _ in range(2):
                m = abs(z[l] - zc) * C / (1 + zc) < min(3 * s, 3000) if len(l) else np.zeros(0, bool)
                if m.sum() < 8: ok = False; break
                zc = np.median(z[l][m])
            if not ok: break
            v = (z[l] - zc) * C / (1 + zc); m = abs(v) < min(3 * s, 3000)
            if m.sum() < 8: ok = False; break
            s2 = gap(v[m]); q = l[m]
            if it < 4: w = N[q]; c = P[q[w >= np.sort(w)[-max(5, len(w) // 5)]]].mean(0); cen = c / np.linalg.norm(c)
            if abs(s2 - s) < 2 and it >= 4: s = s2; break
            s = s2
        used[i] = True
        if not ok or s < 150: continue
        r2 = np.sqrt(3) * s / (10 * H0 * E(zc)); l = np.asarray(T.query_ball_point(cen, 2 * np.sin(1.5 * r2 / da(zc) / 2))); mm = abs(z[l] - zc) * C / (1 + zc) < 3 * s; d = np.linalg.norm(P[l] - cen, axis=1) * da(zc); used[l[mm]] = True
        out.append((np.degrees(np.arctan2(cen[1], cen[0])) % 360, np.degrees(np.arcsin(cen[2])), zc, s, r2, (mm & (d < r2)).sum()))
    O = np.array(out); O = O[np.argsort(-O[:, 5], kind="stable")]; Q = xyz(O[:, 0], O[:, 1]); alive = np.ones(len(O), bool); keep = []
    for i in range(len(O)):
        if alive[i]: keep.append(i); alive &= ~((np.linalg.norm(Q - Q[i], axis=1) * da(O[i, 2]) < .5 * O[i, 4]) & (abs(O[:, 2] - O[i, 2]) * C / (1 + O[i, 2]) < 2 * O[i, 3]))
    return O[keep]
KNOWN = dict(Coma=(194.95, 27.98, .0231, 960), A2199=(247.16, 39.55, .0302, 760), A2142=(239.58, 27.23, .0909, 1050), A85=(10.46, -9.30, .0555, 950), A2029=(227.73, 5.74, .0773, 1000), A119=(14.07, -1.25, .0442, 830), A1367=(176.1, 19.8, .0220, 780), A1795=(207.22, 26.59, .0625, 790), A2255=(258.1, 64.1, .0806, 1100), A2063=(230.76, 8.64, .0349, 730), A2670=(358.55, -10.42, .0762, 850), A1650=(194.67, -1.76, .0838, 790))      # places, redshifts and spreads from memory of the literature, rounded
def near(O, Px, z, sm, nm, vmax=2.5):      # nearest system in units of r200 among those with sigma >= sm, n >= nm
    Q = O[(O[:, 3] >= sm) & (O[:, 5] >= nm)]; B = np.full(len(z), 99.); V = np.full(len(z), 99.); J = np.full(len(z), -1)
    for j, q in enumerate(Q): d = np.linalg.norm(Px - xyz(q[0], q[1])[0], axis=1) * da(q[2]) / q[4]; v = abs(z - q[2]) * C / (1 + q[2]) / q[3]; m = (v < vmax) & (d < B); B[m] = d[m]; V[m] = v[m]; J[m] = j
    return B, V, J, Q
if __name__ == "__main__":
    out = []; say = lambda s: (print(s, flush=True), out.append(s)); S = redshifts(); O = systems(S); say(f"{len(S)} redshifts; {len(O)} systems; clusters (sigma >= 500 km/s, 30 or more inside r200): {((O[:, 3] >= 500) & (O[:, 5] >= 30)).sum()}"); bad = 0
    for k, (r, d, z, s) in KNOWN.items():
        a = np.degrees(np.linalg.norm(xyz(O[:, 0], O[:, 1]) - xyz(r, d), axis=1)); j = np.flatnonzero((a < .3) & (abs(O[:, 2] - z) < .006) & (abs(O[:, 3] / s - 1) < .25)); bad += len(j) < 1; say(f"{'PASS' if len(j) else 'FAIL'} {k}: " + ("; ".join(f"{a[t]:.2f} deg off, z {O[t, 2]:.4f}, sigma {O[t, 3]:.0f} (published about {s}), {O[t, 5]:.0f} members" for t in j[:1])))
    a = fits.open(os.path.join(X, "lam1_dynpop_2026_11_03", "SDSSDR17_MaNGA_JAM_v2.fits"))[1].data; P = xyz(a["obj_ra"], a["obj_dec"]); z = a["z"].astype(float); first = np.zeros(len(a), bool); first[np.unique(a["mangaid"], return_index=True)[1]] = True
    B, V, J, Q = near(O, P, z, 500, 30); BS, VS, JS, QS = near(O, P, z, 300, 10); BA, VA, JA, QA = near(O, P, z, 200, 10); use = first & (a["Qual"] >= 1) & (z > .015) & (z < .13) & (a["nsa_elpetro_mass"] > 9.8); r = a["nsa_elpetro_absmag"][:, 4].astype(float)
    top = np.zeros(len(a), bool)      # the brightest MaNGA galaxy within 0.1 r200 of a centre
    for j in range(len(Q)):
        m = np.flatnonzero((J == j) & (B < .1) & (V < 1.5))
        if len(m): top[m[np.argmin(r[m])]] = True
    inside = use & (B < .5) & (V < 1.5) & ~top; lone = use & (BS > 3); say(f"MaNGA galaxies used {use.sum()}; inside (voting zone) {inside.sum()} in {len(np.unique(J[inside]))} clusters, median sigma {np.median(Q[J[inside], 3]):.0f} km/s; lone {lone.sum()}; brightest at a centre, left out {(top & use).sum()}")
    np.savez(os.path.join(X, "dhc1", "sky.npz"), use=use, inside=inside, lone=lone, top=top, B=B, V=V, J=J, zc=np.where(J >= 0, Q[J, 2], np.nan), sc=np.where(J >= 0, Q[J, 3], np.nan), BA=BA, VA=VA, JA=JA, sA=np.where(JA >= 0, QA[JA, 3], np.nan), zA=np.where(JA >= 0, QA[JA, 2], np.nan))
    say("cluster check: " + ("PASS" if not bad else f"{bad} FAIL")); say("DHC1; information only; adopts nothing; changes no gate word"); open(os.path.join(ME, "dhc1_sky.out"), "w").write("\n".join(out) + "\n"); raise SystemExit(int(bad > 0))
