"""KMP3W, AFTER THE FACT: made-up skies in two simulated universes with their real motions. The law holds exactly with one scale; distances come from cz / 70, counts are made in redshift space. How big a slope do motions alone make, and how much of a true change by place comes through?
python3 -B -W ignore kmp3_after_mock.py um|tng -> kmp3_after_mock_<um|tng>.out"""
import sys, os; NM = sys.argv[1]; HERE = os.path.dirname(os.path.abspath(__file__)); O1 = os.path.join(HERE, "..", "OPC1_optical_discs_in_crowds"); sys.path.insert(0, O1); src = open(O1 + "/opc1_halos.py").read(); keep = HERE; sys.argv = ["x", NM]; __file__ = O1 + "/opc1_halos.py"; exec(compile(src[:src.index("for fr, dens, mix")].split('if __name__')[0], "h", "exec")); HERE = keep
import numpy as np, pandas as pd; from scipy.spatial import cKDTree
OUT = []
def say(*q): t_ = " ".join(map(str, q)); print(t_, flush=True); OUT.append(t_)
rng = np.random.default_rng(31); DN = 1.3e-3; H0 = 70.; real = pd.read_csv(X + "/kmp3/fresh.csv"); LL = float(LL); raw = np.mod(pos.astype(float), LL); nb = int(DN * LL ** 3); lim = np.sort(mo)[-nb]; big = mo > lim; ms_ = mo
say(NM, "box", round(LL), "Mpc; star-forming galaxies above 8.8:", int((sf & (mo > 8.8)).sum()), "; big above", round(lim, 2), "; spread of one velocity part", round(float(vel[big][:, 0].std())), "km/s for the big ones,", round(float(vel[sf & (mo > 8.8)][:, 0].std())), "for discs")
ed = np.histogram2d(real.lms, real.D, bins=[np.arange(8.4, 11.61, .2), np.arange(20, 121, 10)])[0]; R = {k: [] for k in ("fake", "true place -0.10", "clean", "lone fake")}; SC = .05 / .21
def fit(e, y, m, D, w): z = lambda v: (v - v.mean()) / v.std(); l = z(np.log10(D)); j = np.floor((m - 8) / .25).astype(int); Xx = np.stack([(j == q) * 1. for q in np.unique(j)] + [(j == q) * (m - m[j == q].mean()) for q in np.unique(j) if (j == q).sum() > 60] + [l, l * l, l ** 3], 1); return np.linalg.lstsq(np.c_[y, Xx] * w[:, None] ** .5, e * w ** .5, rcond=None)[0][0]
for it in range(16):
    c = rng.random(3) * LL; f = lambda k: (raw[k] - c + LL / 2) % LL - LL / 2; bp = f(big); r = np.linalg.norm(bp, axis=1); half = min(LL / 2, 150.); k = (r > 3) & (r < half); bp, r, v = bp[k], r[k], vel[big][k]; mb_ = ms_[big][k]; u = bp / r[:, None]; s_ = r + (v * u).sum(1) / H0; B_ = u * s_[:, None]; T = cKDTree(B_); sky = cKDTree(u)
    g = np.flatnonzero(sf & (mo > 8.5) & (mo < 11.6)); p = f(g); d = np.linalg.norm(p, axis=1); k = (d > 16) & (d < min(126., half - 9)); g, p, d = g[k], p[k], d[k]; un = p / d[:, None]; cz = d + (vel[g] * un).sum(1) / H0; dl = np.log10(np.maximum(cz, 5) / d); mm = ms_[g] + 2 * dl; ok = (cz > 20) & (cz < min(118., half - 12)) & (mm > 8.4) & (mm < 11.6); g, un, cz, dl, mm, d = g[ok], un[ok], cz[ok], dl[ok], mm[ok], d[ok]
    i, j = np.floor((mm - 8.4) / .2).astype(int), np.floor((cz - 20) / 10).astype(int); have = np.histogram2d(mm, cz, bins=[np.arange(8.4, 11.61, .2), np.arange(20, 121, 10)])[0]; w = (ed / np.maximum(have, 1))[i, j]
    def cnt(place, tree, own): n = tree.query_ball_point(place, 8., return_length=True).astype(float); return n - own
    own = big[g].astype(float); n = cnt(un * cz[:, None], T, own); q = np.polyfit(cz, n, 2, w=w ** .5); y = np.log10(1 + np.maximum(n, 0) / np.maximum(np.polyval(q, cz), .1)); Tt = cKDTree(bp); nt = cnt(un * d[:, None], Tt, own); q = np.polyfit(d, nt, 2, w=w ** .5); yt = np.log10(1 + np.maximum(nt, 0) / np.maximum(np.polyval(q, d), .1)); noise = rng.normal(0, SC, len(g))
    lo = np.ones(len(g), bool); near = sky.query_ball_point(un, 1. / cz)
    for a_, l in enumerate(near):
        if l: l = np.array(l); lo[a_] = not ((abs(s_[l] - cz[a_]) * H0 < 1000) & (mb_[l] > mm[a_]) & (abs(r[l] - d[a_]) > 1e-3)).any()
    e = -2.3 * dl; R["fake"].append(fit(e, y, mm, cz, w)); R["lone fake"].append(fit(e[lo], y[lo], mm[lo], cz[lo], w[lo])); R["clean"].append(fit(-.1 * yt, yt, mm, cz, w)); R["true place -0.10"].append(fit(e - .1 * yt, y, mm, cz, w))
for k, v in R.items(): say(f"   {k:20s} slope {np.mean(v):+.4f}, spread from sky to sky {np.std(v):.4f}, error of the mean {np.std(v) / len(v) ** .5:.4f}")
open(HERE + f"/kmp3_after_mock_{NM}.out", "w").write("\n".join(OUT) + "\n")
