"""Factor for the extra sky STRIP, and is sinking plausible: friction times of the orphans in lone pairs. -> strip.npz"""
from b0 import *
P = Out("b2b_strip.out"); z = np.load(BIG + "/gal.npz"); q = np.load(BIG + "/ratio.npz"); im, ix = q["im"], q["ix"]; o = z["orph"]; S = z["sat"] & ~o; s2 = (z["dv"] ** 2).sum(1) / 3 / z["vc"] ** 2; ml = z["m"] / z["mp"]; f = q["f"].copy(); F = np.full((5, 6), np.nan)
for i in range(5):
    for j in range(6):
        b = (im == i) & (ix == j); k = S & b & (ml < .133); k = k if k.sum() >= 30 else S & b & (ml < .25)
        if k.sum() >= 30: F[i, j] = math.sqrt(s2[k].mean() / s2[o & b].mean()); f[o & b] = F[i, j]
P("stripped survivors over orphans, rows host mass, columns distance (nan: too few, FAST's factor used)")
for r in F: P("  ", " ".join(f"{x:.2f}" for x in r))
t = np.load(BIG + "/true.npz"); g = M.simbase(); T = M.truepairs(); d = np.sqrt((T["r"] ** 2).sum(1)); k = t["orph"] & (d < 500); i = np.where(o[t["A"]], t["A"], t["B"])[k]; pc = lambda x, q=(5, 50, 95), n=2: " ".join(f"{y:.{n}f}" for y in np.percentile(x, q))
P("orphans in true pairs within 500 kpc: factor of STRIP 5, 50, 95 per cent", pc(f[i])); mu = z["mp"][i] / z["Mh"][i]; P("their peak halo mass over the host's mass now, 5, 50, 95 per cent:", pc(mu, n=3))
u = 1 / np.clip(mu, .02, 1); tdyn = np.sqrt(z["Rh"][i] ** 3 / (M.G * z["Mh"][i])) / M.GYR; tf = .216 * u ** 1.3 / np.log(1 + u) * math.exp(1.9 * .5) * tdyn       # Boylan-Kolchin, Ma, Quataert 2008 (from memory), circularity 0.5, starting on an orbit as large as the host's radius
P("time to sink from the host's radius by friction (Boylan-Kolchin et al. 2008, circularity 0.5), Gyr, 5 25 50 75 95 per cent:", pc(tf, (5, 25, 50, 75, 95), 1), f"; below 8 Gyr: {np.mean(tf < 8):.2f}")
# survivors in lone pairs at the same true distance: speed of orphans and survivors against each other, one direction, km/s at 10^11.3
v1 = np.sqrt((T["v"] ** 2).sum(1) / 3) / M.scale(T["l1"], T["l2"]) * 100
for a, b in ((0, 50), (50, 100), (100, 200), (200, 350), (350, 500)): k = (d >= a) & (d < b); q_ = t["orph"]; P(f"true pairs {a}-{b} kpc: rms speed, orphans {math.sqrt((v1[k & q_] ** 2).mean()):.0f}, others {math.sqrt((v1[k & ~q_] ** 2).mean()):.0f}; median {np.median(v1[k & q_]):.0f}, {np.median(v1[k & ~q_]):.0f} km/s")
np.savez(BIG + "/strip.npz", f=f); P.close()
