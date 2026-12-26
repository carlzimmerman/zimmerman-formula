"""AFTER THE READING, exploratory, no word rests on it. The library's heaviest cluster has 692 suns; heavier real ones were laid beside lighter made-up ones. Nine made-up clusters of 3000 and 5000 stars, followed for 293 million years: does that change what is asked of heavy clusters? python3 -B -W ignore after_heavy.py run <0..8> -> _external_data/tid1/libbig_*.npz ; after_heavy.py -> the comparison"""
import sys, os; LANE = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); sys.path.insert(0, LANE)
import numpy as np; from tid1_nbody import birth, run, BIG, MYR, C
J = [(5000, .15, 1.25), (5000, .3, 1.25), (5000, .45, 1.25), (3000, .15, 1.), (3000, .3, 1.), (3000, .45, 1.), (3000, .15, 1.25), (3000, .3, 1.25), (3000, .45, 1.25)]
if sys.argv[1:2] == ["run"]:
    C(); i = int(sys.argv[2]); n, fr, q = J[i]; g = np.random.default_rng(9000 + i); x, v, m = birth(n, fr, q, g); o = run(x, v, m, .01, 30000, 2000); np.savez(os.path.join(BIG, f"libbig_{i:03d}.npz"), o=o.astype("f4"), m=m, birth=np.array([n, fr, q, 0]), t=(np.arange(len(o)) + 1) * 20 * MYR); print("done", i, n, fr, q, flush=True); sys.exit()
from tid1_flow import *
def ratio(L, lab):
    o = []
    for i in range(len(L.t)):
        for a in (0., 60., 120.):
            S = side(a, 0., 1200.); q = seen(L.X[i], L.V[i], L.m[i], *S); k = q["k"] & (L.m[i] > .6)
            if k.sum() > 14: y = np.r_[L.V[i][k] @ S[1], L.V[i][k] @ S[2]]; o.append((L.M[i], L.x[i], np.log10(1.4826 * np.median(abs(y - np.median(y))) / spread(q["M"], q["R"])[0])))
    o = np.array(o); print(lab); [print(f"   size {x0:.2f} to {x1:.2f}: " + " | ".join(f"{a}-{b} suns {o[k, 2].mean():+.3f} ({k.sum()})" for a, b in ((120, 240), (240, 480), (480, 800), (800, 1400), (1400, 3000)) for k in [(o[:, 1] >= x0) & (o[:, 1] < x1) & (o[:, 0] >= a) & (o[:, 0] < b)] if k.sum() > 5)) for x0, x1 in ((.12, .22), (.22, .3), (.3, .4), (.4, .6))]
print("width of the made-up clusters over Newton's plain formula, log10, ages 100 to 293 million years"); s = Library("", tmin=100.); k = s.t < 300
for a in ("X", "V", "m"): setattr(s, a, [y for y, z in zip(getattr(s, a), k) if z])
for a in ("t", "M", "x"): setattr(s, a, getattr(s, a)[k])
ratio(s, "the library used (up to 692 suns)"); ratio(Library("big", tmin=100.), "the nine heavier ones")
