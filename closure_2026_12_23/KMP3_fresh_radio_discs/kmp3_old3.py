"""KMP3 step 0c, on discs ALREADY READ: is the old slope a shift of all discs or a slow tail? And does the tool tell the two apart when the truth is made up?
python3 -B -W ignore kmp3_old3.py W20|W50 -> kmp3_old3_W20.out"""
import sys; HOW = sys.argv[1]; from kmp3_lib import *; OUT.clear(); O = old(); R = [prep(O[s], s, how=HOW, cut=1e9) for s in "FA"]; r = split(R); say(f"old discs, {HOW}, all: {show(r)}"); r = split(R, [p.use & lone(p) for p in R]); say(f"old discs, {HOW}, lone: {show(r)}")
rng = np.random.default_rng(6); G_ = {k: [] for k in ("nothing", "all alike -0.10", "slow tail +0.10")}
for _ in range(25):
    D = [deal(p, rng) for p in R]; q = [d - .1 * (p.S / p.s) * (p.y - p.y[p.use].mean()) for d, p in zip(D, R)]; t = []
    for d, p in zip(D, R): d = d.copy(); hit = rng.random(len(d)) < np.maximum(.1 * (p.y - p.y.min()), 0); slow = np.flatnonzero(d < -2); d[hit] = rng.choice(d[slow], hit.sum()); t.append(d)
    for k, z in zip(G_, (D, q, t)): s = split(R, zs=z, nb=50); G_[k].append((s["q"], s["c"], s["eq"], s["ec"]))
for k, v in G_.items(): v = np.array(v); say(f"   planted: {k:18s} shift found {v[:, 0].mean():+.3f} (scatter {v[:, 0].std():.3f}, error said {v[:, 2].mean():.3f}); slow share {v[:, 1].mean():+.3f} (scatter {v[:, 1].std():.3f}, said {v[:, 3].mean():.3f})")
open(HERE + f"/kmp3_old3_{HOW}.out", "w").write("\n".join(OUT) + "\n")
