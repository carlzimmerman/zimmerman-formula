"""SND1: how small a trend can these supernovae see? Misses are dealt out again among the supernovae, so the link with crowding is gone. -> snd1_reach.out"""
from snd1_lib import *
s = table(); s["y"] = crowd(s.ra, s.dec, s.D, s.cz); s["rl"] = streams(s.ra, s.dec, s.D); r = rhub(s.m, s.zcmb, s.zhel).values; sg = s.err.values / 5; Z = terms(s.D.values); q = np.linalg.lstsq(Z / sg[:, None], r / sg, rcond=None)[0]; e = (r - Z @ q) / sg; e -= np.median(e); say("spread of the misses over their listed errors:", round(float(1.4826 * np.median(abs(e))), 2)); pos = B.unit(s.ra, s.dec) * s.D.values[:, None]; rng = np.random.default_rng(11)
def go(x, k, lab, plant):
    E, V, PL = [], [], []
    for i in range(24): f = e[k][rng.permutation(k.sum())] * sg[k]; a = slope(f, x[k], sg[k], s.D.values[k], pos[k], nb=80, rng=rng); V.append(a["b"][0]); E.append(a["err"][0]); PL.append(slope(f + plant * x[k], x[k], sg[k], s.D.values[k], pos[k], nb=8, rng=rng)["b"][0])
    say(f"{lab}: n {k.sum()}; expected error {np.mean(E):.4f}; spread of shuffles {np.std(V):.4f}, mean {np.mean(V):+.4f}; planted {plant:+.3f} comes back {np.mean(PL):+.4f}")
al = np.ones(len(s), bool); go(s.y.values, al, "t, dex per unit of y, all", -.04); go(s.y.values, s.D.values > 40, "t beyond 40 Mpc", -.04); go(s.rl.values, s.rl.notna().values, "beta, on the listed ratio", 1.); save("snd1_reach.out")
