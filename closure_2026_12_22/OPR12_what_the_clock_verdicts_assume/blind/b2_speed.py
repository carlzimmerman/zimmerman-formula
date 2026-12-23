"""Step 2: how fast orphans move against surviving satellites at the same place. One-dimensional rms speed relative to the host over the host's circular speed at its radius. Bins: host mass, distance over host radius. Also: survivors that lost most of their peak mass. -> ratio.npz"""
from b0 import *
P = Out("b2_speed.out"); z = np.load(BIG + "/gal.npz"); g = M.simbase(); o, k0 = z["orph"], z["host"]; S = k0 & ~o; O = k0 & o; x, Mh = z["x"], z["Mh"]; s2 = (z["dv"] ** 2).sum(1) / 3 / z["vc"] ** 2; ml = z["m"] / z["mp"]
MB = np.array([11., 12.5, 13., 13.5, 14., 15.6]); XB = np.array([0, .15, .3, .5, .75, 1., 1.5]); im = np.digitize(np.log10(Mh), MB) - 1; ix = np.digitize(x, XB) - 1; lm = g["lm"]
rms = lambda k: math.sqrt(s2[k].mean()) if k.sum() > 9 else np.nan
P("star mass above 10^9.95; rows: log host mass; columns: distance over host radius", " ".join(f"{a:g}-{b:g}" for a, b in zip(XB[:-1], XB[1:])))
def tab(lab, A, B, F=None):
    R = np.full((5, 6), np.nan); E = R * 1; NA = R * 0
    for i in range(5):
        for j in range(6):
            b = (im == i) & (ix == j); R[i, j] = rms(A & b) / rms(B & b); NA[i, j] = (A & b).sum(); E[i, j] = R[i, j] * math.sqrt(1 / max((A & b).sum(), 1) / 6 + 1 / max((B & b).sum(), 1) / 6) * 1.3
    P(lab)
    for i in range(5): P(f"  {MB[i]:g}-{MB[i + 1]:g}: " + "  ".join(f"{R[i, j]:.2f}+-{E[i, j]:.2f} ({int(NA[i, j])})" for j in range(6)))
    return R, NA
R, NA = tab("orphans over surviving satellites (errors rough, number of orphans in brackets)", O, S)
P("orphan share of satellites in each bin")
for i in range(5): P(f"  {MB[i]:g}-{MB[i + 1]:g}: " + "  ".join(f"{(O & (im == i) & (ix == j)).sum() / max((k0 & (im == i) & (ix == j)).sum(), 1):.2f}" for j in range(6)))
P("speed itself, orphans | survivors")
for i in range(5): P(f"  {MB[i]:g}-{MB[i + 1]:g}: " + " ".join(f"{rms(O & (im == i) & (ix == j)):.2f}" for j in range(6)) + " | " + " ".join(f"{rms(S & (im == i) & (ix == j)):.2f}" for j in range(6)))
tab("the same, galaxies of the pair sample's mass only (10.6 to 11.4)", O & (lm >= 10.6) & (lm < 11.4), S & (lm >= 10.6) & (lm < 11.4))
for c, t in ((.5, "less than half"), (.25, "less than a quarter"), (.133, "less than 0.133 (the orphans' median)")): tab(f"survivors that kept {t} of their peak mass over all survivors", S & (ml < c), S)
tab("orphans over survivors that kept less than a quarter", O, S & (ml < .25))
hr = lambda k: (np.median(z["vr"][k] / z["vc"][k]), np.std(z["vr"][k] / z["vc"][k]))
for lab, k in (("orphans", O), ("survivors", S), ("survivors below a quarter", S & (ml < .25))):
    P(f"radial part, x 0.15 to 1, {lab}: median {hr(k & (x > .15) & (x < 1))[0]:+.2f}, spread {hr(k & (x > .15) & (x < 1))[1]:.2f} of circular speed; one tangential part {math.sqrt((((z['dv'] ** 2).sum(1) - z['vr'] ** 2) / 2 / z['vc'] ** 2)[k & (x > .15) & (x < 1)].mean()):.2f}")
F = np.where(np.isfinite(R), 1 / R, 1.); w = np.isfinite(R)
for i in range(5):                                                 # outside the host's radius there are no survivors: the last bin's factor
    F[i, 5] = F[i, 4]
f = np.ones(len(o)); ii, jj = np.clip(im, 0, 4), np.clip(ix, 0, 5); f[O] = F[ii[O], jj[O]]; P(f"factor used in FAST: median {np.median(f[O]):.2f}, 5 to 95 per cent {np.percentile(f[O], 5):.2f} to {np.percentile(f[O], 95):.2f}")
allr = math.sqrt(np.average(R[w] ** 2, weights=NA[w])); P(f"orphans over survivors, number weighted over the bins: {allr:.2f}")
np.savez(BIG + "/ratio.npz", f=f, R=R, F=F, im=im, ix=ix); P.close()
