"""WGH1, check (c) looked into: why fewer sources round the pairs than round random points? Counts and weights only, no shear. python3 -B wgh1_boost.py -> wgh1_boost.out"""
from wgh1_core import *; L = []
def P(s): print(s, flush=True); L.append(s)
c, su = np.load(OUTD + "/pairs.npz"), np.load(OUTD + "/sums.npz"); sky = np.load(os.path.join(REPO, "_external_data", "fsk1", "sky.npz")); U = np.unpackbits(sky["U"])[:12500 * 1400].reshape(12500, 1400).astype(bool); M = sky["FRESH"] | sky["OLD"]; big = np.repeat(np.repeat(M, 10, 0), 10, 1); P(f"share of the usable 0.1 degree cells that the fine mask leaves open: {U[big].mean():.3f}"); rng = np.random.default_rng(1)
for g, z0, z1, NR in GRP:
    O, R = su[g + "_O0.2"], su[g + "_R0.2"].sum(0) / NR; ra, de = c[g + "_ra"], c[g + "_de"]; at = U[((ra - 120) / .01).astype(int), ((de + 7) / .01).astype(int)]
    for nm, k in (("weights", 2), ("numbers", 3)):
        b = O[:, k].sum(0) / R[:, k].sum(0); bs = np.array([(O[i, k].sum(0) / R[i, k].sum(0)) for i in (rng.integers(0, len(O), len(O)) for _ in range(300))]).std(0); P(f"{g:4s} {nm}: " + " ".join(f"{x:.2f}+-{e:.2f}" for x, e in zip(b, bs)))
    P(f"{g:4s} members on a closed fine cell {1 - at.mean():.3f}; ")
    o, r = O[:, 3, 9:11].sum(1), R[:, 3, 9:11].sum(1); x = o / r; P(f"{g:4s} numbers from 250 to 630 kpc per pair over its random points: 5, 25, 50, 75, 95 per cent " + " ".join(f"{v:.2f}" for v in np.percentile(x, [5, 25, 50, 75, 95])) + "; mean weight per source pairs/random " + " ".join(f"{(O[:, 2].sum(0) / O[:, 3].sum(0) / (R[:, 2].sum(0) / R[:, 3].sum(0)))[i]:.3f}" for i in (0, 5, 9, 10)))
open(HERE + "/wgh1_boost.out", "w").write("\n".join(L) + "\n")
