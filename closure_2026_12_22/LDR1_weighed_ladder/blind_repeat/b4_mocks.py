"""Step 3b: mocks with planted N on the real hosts and pair places. No real companion speed is used: the pair list is chosen by |dv| < 2000 km/s, then dv is thrown away.
usage: b4_mocks.py footing set(flat|steep) variant(A|B|C) nmock nboot part nparts [bins, e.g. 345]"""
from b_fit import *
import time
# variant A: floor share the same for every pair of a ring; B: hosts with one pair carry 1.6 times the floor share; C: as B, and the hosts themselves are redrawn with
# their pair places (parent = the real sample), so that the noise of the number profile is in the scatter of the mocks as it is in the bootstrap
FT, SET, VAR, NM, NBT, PT, NP = sys.argv[1], sys.argv[2], sys.argv[3], *map(int, sys.argv[4:8])
TRUE = dict(flat=[2.4, 2.6, 3.0, 3.2, 3.5, 4.0], steep=[1.2, 2.0, 4.0, 6.5, 10., 18.])[SET]
FLOOR = np.array([[.116, .214, .387, .547], [.046, .184, .233, .438], [.039, .108, .151, .296], [.022, .068, .113, .158], [.044, .047, .074, .105], [.022, .034, .034, .074]])   # b2_counts.txt
d = dict(np.load(os.path.join(CACHE, "b1.npz"))); mod = Model(A0[FT]); B = sample(d); PD = d.pop("PD"); del PD
for b in ([int(x) for x in sys.argv[8]] if len(sys.argv) > 8 else range(NB)):
    t0 = time.time(); s = B[b]; hs, inv = np.unique(s["h"], return_inverse=True); n = np.bincount(inv)[inv]; rg = np.searchsorted(RINGS, s["R"], "right") - 1; fl = FLOOR[b][rg]
    if VAR in "BC": q = np.where(n == 1, 1.6, 1.); q = q / np.average(q); fl = np.clip(fl * q, 0, .98)
    w = (1 - fl) / n; rf = np.searchsorted(FINE, s["R"], "right") - 1; c = np.bincount(rf, w, len(FINE) - 1); e = np.sqrt(np.bincount(rf, w * w, len(FINE) - 1)); g = mod.slopes(c, e); T = mod.table(*g); sg = np.exp(mod.lnsig(T, mod.prepare(s["R"], s["lm"]), np.log(TRUE[b])))
    x, sd = [], []
    for m in range(PT, NM, NP):
        rng = np.random.default_rng([m, b, 77]); isf = rng.random(len(fl)) < fl; v = rng.standard_normal(len(fl)) * sg; bad = np.abs(v) >= WIN
        while bad.any(): v[bad] = rng.standard_normal(bad.sum()) * sg[bad]; bad = np.abs(v) >= WIN
        dv = np.where(isf, rng.uniform(-WIN, WIN, len(fl)), v); R, lm, hid = s["R"], s["lm"], inv
        if VAR == "C":
            if m == PT: order = np.argsort(inv, kind="stable"); cnt = np.bincount(inv); beg = np.r_[0, np.cumsum(cnt)[:-1]]
            dr = rng.integers(0, len(hs), len(hs)); hid = np.repeat(np.arange(len(dr)), cnt[dr]); p = order[np.concatenate([np.arange(beg[a], beg[a] + cnt[a]) for a in dr])]
            sp = sg[p]; isf = rng.random(len(p)) < fl[p]; v = np.clip(rng.standard_normal(len(p)), -4.5, 4.5) * sp; v = np.where(np.abs(v) >= WIN, 0.5 * v, v); dv = np.where(isf, rng.uniform(-WIN, WIN, len(p)), v); R, lm = s["R"][p], s["lm"][p]
        x.append(fit(dv, R, lm, hid, mod)["lnN"])
        if NBT: q = [o["lnN"] for o in boot(dv, R, lm, hid, mod, NBT, rng)]; sd.append(np.std(q))
    np.savez(os.path.join(CACHE, f"mock_{FT}_{SET}_{VAR}_{b}_{PT}of{NP}.npz"), x=np.array(x), sd=np.array(sd), true=TRUE[b], g=g)
    print(f"{FT} {SET} {VAR} bin {b}: planted {TRUE[b]}, slopes {g[0]:.2f} {g[1]:.2f}, {len(x)} mocks mean ln offset {np.mean(x)-np.log(TRUE[b]):+.3f} +- {np.std(x)/np.sqrt(len(x)):.3f}, scatter {np.std(x):.3f}, bootstrap error {np.mean(sd) if NBT else 0:.3f}  [{time.time()-t0:.0f} s]", flush=True)
