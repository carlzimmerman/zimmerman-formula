"""WLS1, after the reading: light round empty places that pass the rule for alone, over the law's light of the lenses that lend them their redshift"""
from wls1_lib import *; F = Field(reps=(("main", range(4), True),)); m = F.tm(); T = F.T["law canonical"]; OUT_ = open(os.path.join(H, "wls1_places.out"), "w")
def P(s): print(s, flush=True); OUT_.write(s + "\n")
def place(rule):
    """[lens row of all.pkl] shear and weight sums per sky round its places, calibrated as the lenses are"""
    o = {}
    for sk in SKY:
        q = np.load(f"{SW}/places_{rule}_{sk}_0_1.npz"); I, R = q["I"], q["R"]; z = F.z[I]; r = R[0][:, :3] * np.r_[1, 1, 1][None, :, None] if sk == "kids" else W21.join(R, z, N.con(F.ra[I]), dz=.15)[:, :3]
        if sk == "kids": r = r.astype(float); r[:, :2] *= np.interp(z, KC["GR"], KC["cal"])[:, None, None]
        o[sk] = I, r
    return o
def read(o, sel, comp=0, skies=SKY):
    """light over the law's per ring from 45 kpc, and near, far; error from 40 patches per sky"""
    n, d = [], []
    for sk in skies: I, r = o[sk]; k = sel[I]; J = I[k]; g = np.clip(np.searchsorted(np.quantile(F.ra[J], np.linspace(0, 1, 41)[1:-1]), F.ra[J]), 0, 39); w = m[F.cl[J]]; a, b = w * r[k, comp], w * T[J] * r[k, 2]; n.append(np.stack([np.bincount(g, a[:, q], 40) for q in range(NR)], 1)); d.append(np.stack([np.bincount(g, b[:, q], 40) for q in range(NR)], 1))
    n, d = np.concatenate(n), np.concatenate(d); S_ = lambda x: np.r_[x[..., 2:], x[..., 2:7].sum(-1), x[..., 7:].sum(-1)]; v = S_(n.sum(0)) / S_(d.sum(0)); j = np.array([S_(n.sum(0) - n[i]) / S_(d.sum(0) - d[i]) for i in range(len(n))]); return v, np.sqrt((len(n) - 1) / len(n) * ((j - j.mean(0)) ** 2).sum(0))
if __name__ == "__main__":
    new, old = F.set == 0, F.set == 1; W = {r: place(r) for r in ("none", "sight", "near", "both")}
    for r, o in W.items():
        for nm, s in (("new", new), ("old", old), ("both", new | old)): v, e = read(o, s); P(f"{r:6s} {nm:5s} rings 45 to 1000 " + " ".join(f"{a:+.2f}({b:.2f})" for a, b in zip(v[:8], e[:8])) + f" | near {v[8]:+.3f} +- {e[8]:.3f} far {v[9]:+.3f} +- {e[9]:.3f}")
    for r in ("sight", "near", "both"):
        for nm, s in (("z below 0.2, new", new & (F.z < .2)), ("z above 0.2, new", new & (F.z >= .2)), ("below 10.4, new", new & (F.cl < 3)), ("above 10.4, new", new & (F.cl > 2))): v, e = read(W[r], s); P(f"{r:6s} {nm:17s} near {v[8]:+.3f} +- {e[8]:.3f} far {v[9]:+.3f} +- {e[9]:.3f}")
        for sk in SKY: v, e = read(W[r], new, skies=(sk,)); P(f"{r:6s} new, {sk} near {v[8]:+.3f} +- {e[8]:.3f} far {v[9]:+.3f} +- {e[9]:.3f}")
        v, e = read(W[r], new | old, 1); P(f"{r:6s} cross shear near {v[8]:+.3f} +- {e[8]:.3f} far {v[9]:+.3f} +- {e[9]:.3f}")
