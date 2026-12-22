#!/usr/bin/env python3
"""ENV2 step 3: what the simulation needs from the sky. (a) how often a bright-sample galaxy near a lens (3 Mpc across, any redshift) has a real redshift, by brightness, angle to the lens and crowding, and per lens; (b) the volume-weighted list of
real galaxies (mass at the real distance, brightness, error of the photometric redshift) from which simulated galaxies take their properties; (c) star masses by number per volume from the DESI group catalogue on 2,680 square degrees, moved to the lens list's scale.
No neighbour is looked up by redshift, no shear is read. nice -n 10 python3 -B env2_comp.py -> scratch comp.npz, env2_comp.out. Information only; adopts nothing."""
from env2_lib import *
from astropy.io import fits
from scipy.spatial import cKDTree
P = Out("env2_comp"); p = load("pool"); ok = p["ok"]; h = np.isfinite(p["zs"]); D3 = 3 / 60 * D2R; north = p["dec"] > -15; q = np.flatnonzero(ok & north); U = unit(p["ra"][q], p["dec"][q]); T = cKDTree(U); r = p["r"][q]; hz = h[q]
cr = T.query_ball_point(U, 2 * np.sin(D3 / 2), return_length=True) - 1; CR = np.quantile(cr[hz], [1 / 3, 2 / 3]); ci = np.digitize(cr, CR); P(f"pool in the north {len(q):,}; bright galaxies within 3 arcmin, thirds at {CR}")
l = np.flatnonzero((p["V"] & h & (p["zs"] > .05) & (p["zs"] < .5))[q]); ang = 3 / DA(p["zs"][q[l]]); RB = np.array([0, 17, 18, 18.5, 19, 19.5, 19.8, 20.01]); SB = np.array([0, 15, 30, 60, 120, 1e5]) / 3600 * D2R; N = np.zeros((len(RB) - 1, len(SB) - 1, 3)); S = N * 0; ex = np.zeros(len(l)); se = ex * 0
sub = np.random.default_rng(3).permutation(len(l)); LN = [None] * 2
def loop(ix, f):
    for i0 in range(0, len(ix), 2000):
        t = ix[i0:i0 + 2000]; L = T.query_ball_point(U[l[t]], 2 * np.sin(ang[t] / 2)); n = np.array([len(x) for x in L]); j = np.concatenate([np.asarray(x, int) for x in L]); k = np.repeat(t, n); g = j != l[k]; f(k[g], j[g])
def tab(k, j): s = 2 * np.arcsin(np.linalg.norm(U[j] - U[l[k]], axis=1) / 2); a = (np.digitize(r[j], RB) - 1).clip(0, len(RB) - 2), np.digitize(s, SB) - 1, ci[j]; np.add.at(N, a, 1); np.add.at(S, a, hz[j])
loop(sub[:20000], tab); C = S / np.maximum(N, 1); pr = S.sum((1, 2)) / N.sum((1, 2)); P("share of galaxies near a lens with a real redshift, by brightness: " + ", ".join(f"r<{b}: {v:.2f}" for b, v in zip(RB[1:], pr)))
P("   by angle to the lens (r < 19.5), under 15, 30, 60, 120 arcsec, beyond: " + ", ".join(f"{v:.2f}" for v in S[:5].sum((0, 2)) / N[:5].sum((0, 2)))); P("   by crowding third (r < 19.5): " + ", ".join(f"{v:.2f}" for v in S[:5].sum((0, 1)) / N[:5].sum((0, 1))) + "; r 19.5 to 20: " + ", ".join(f"{v:.2f}" for v in S[5:].sum((0, 1)) / N[5:].sum((0, 1))))
def per(k, j): b = r[j] < 19.5; np.add.at(ex, k[b], pr[(np.digitize(r[j[b]], RB) - 1).clip(0, len(RB) - 2)]); np.add.at(se, k[b], hz[j[b]])
loop(np.arange(len(l)), per); cl = np.where(ex > 0, se / np.maximum(ex, 1e-9), 1.); P(f"completeness round each lens over the mean, 5, 25, 50, 75, 95 per cent: {np.round(np.quantile(cl, [.05, .25, .5, .75, .95]), 2)}")
# (b) twins, one for each unit of volume: r < 20, z_max from brightness with the K term measured here
g = np.flatnonzero(ok & h & (p["zs"] > .08) & (p["zs"] < .5) & np.isfinite(p["lms"]) & (p["r"] < 20) & ~p["masked"]); f0 = p["r"][g] - 5 * np.log10(DLUM(p["zs"][g])); KS = []
for a, zt in ((10.7, .2), (10.9, .22), (11.1, .28), (11.3, .3)): s = (np.abs(p["lms"][g] - a) < .05) & (p["zs"][g] > .1) & (p["zs"][g] < zt); zz = np.arange(.11, zt, .02); KS.append(np.polyfit(zz, [np.median(f0[s & (np.abs(p["zs"][g] - x) < .01)]) for x in zz], 1)[0])
KS = float(np.mean(KS))        # only where nine in ten are brighter than r 19.4
P(f"how brightness at given mass and distance runs with redshift (K term and evolution together): {KS:+.2f} z")
zg = np.linspace(.01, .8, 4000); lim = 5 * np.log10(DLUM(zg)) + KS * zg; q0 = f0 - KS * p["zs"][g]
zm = np.interp(20 - q0, lim, zg); wt = 1 / np.maximum(CHI(np.minimum(zm, .5)) ** 3 - CHI(.08) ** 3, 1e6); wt /= pr[(np.digitize(p["r"][g], RB) - 1).clip(0, len(RB) - 2)]; t = np.random.default_rng(4).choice(len(g), 400000, p=wt / wt.sum()); t = t[np.argsort(p["lms"][g[t]])]
rs = np.argsort(p["r"][g]); tw = dict(m=p["lms"][g[t]], q=q0[t], r=p["r"][g[rs]], dz=((p["zp"] - p["zs"]) / (1 + p["zs"]))[g[rs]]); s = tw["dz"]; P(f"all of them: photometric redshift less real, over 1+z: median {np.median(s):+.4f}, scatter {1.4826 * np.median(np.abs(s - np.median(s))):.4f}, over 0.05 in {np.mean(np.abs(s) > .05):.3f}")
# (c) number per volume, DESI masses, 0.01 < z < 0.22, r < 19.5
d = fits.open(os.path.join(EXT, "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"))[1].data; z, m, f, am = (np.array(d[k]).astype(float) for k in ("Z", "LOGMSTAR", "Z_ASSIGNED_FLAG", "APP_MAG_R")); m = m - .14 * (f == -1); k = (z > .02) & (z < .22) & (am < 19.5) & (m > 7.5)
zm = np.interp(19.5 - (am[k] - 5 * np.log10(DLUM(z[k])) - KS * z[k]), lim, zg); V = 2680 * D2R ** 2 / 3 * (CHI(np.clip(zm, .021, .22)) ** 3 - CHI(.02) ** 3); m = m[k]; o = np.argsort(-m); n = np.cumsum(1 / V[o]); mg = np.arange(8.4, 12.3, .05); lgn = np.interp(-mg, -m[o], np.log10(n))
e = np.isfinite(p["gmm"]) & np.isfinite(p["lms"]) & (p["gmm"] > 7); gb = np.arange(8.5, 11.7, .2); md = np.array([np.median((p["lms"] - p["gmm"])[e & (np.abs(p["gmm"] - x) < .1)]) for x in gb]); P("lens list's mass less DESI's, by DESI mass: " + ", ".join(f"{x:.1f}: {v:+.2f}" for x, v in zip(gb, md)))
mk = mg + np.interp(mg, gb, md); P("number per cubic Mpc above a mass on the lens list's scale: " + ", ".join(f"{x}: {10 ** np.interp(x, mk, lgn):.2e}" for x in (9, 9.5, 10, 10.5, 11, 11.3)))
kk = np.flatnonzero(p["V"] & h & (p["zs"] > .05) & (p["zs"] < .5)); assert np.array_equal(kk, np.sort(q[l]))
np.savez(os.path.join(W, "comp.npz"), RB=RB, SB=SB, CR=CR, C=C, pr=pr, N=N, lrow=q[l], cl=cl, KS=KS, mk=mk, lgn=lgn, **{"tw_" + a: b for a, b in tw.items()}); P.save()
