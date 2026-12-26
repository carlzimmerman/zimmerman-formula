"""AFTER THE READING, exploratory, no word rests on it. How much faster than Newton's plain formula do the stars of the made-up clusters move, with and without the tide? Spread from the middle star, stars above 0.6 suns, inside the tidal radius seen on the sky, ages 100 to 600 million years (without the tide: 100 to 293). python3 -B -W ignore after_ratio.py run <part> 4 -> _external_data/tid1/libfree_*.npz (twelve births without any tide) ; after_ratio.py -> the table"""
import sys, os; LANE = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); sys.path.insert(0, LANE)
import numpy as np; from tid1_nbody import birth, run, BIG, MYR, C
J = [(n, fr, q) for n in (300, 600) for fr in (.2, .3, .45) for q in (1., 1.25)]
if sys.argv[1:2] == ["run"]:
    C()
    for i in range(int(sys.argv[2]), len(J), int(sys.argv[3])):
        n, fr, q = J[i]; g = np.random.default_rng(9500 + i); x, v, m = birth(n, fr, q, g); v[:, 0] -= 27.2e-3 * x[:, 1]; v[:, 1] += 27.2e-3 * x[:, 0]; o = run(x, v, m, .01, 30000, 2000, om=0., tx=0., n2=0.); o = o.copy(); o[:, :, 3] += 27.2e-3 * o[:, :, 1]; o[:, :, 4] -= 27.2e-3 * o[:, :, 0]; np.savez(os.path.join(BIG, f"libfree_{i:03d}.npz"), o=o.astype("f4"), m=m, birth=np.array([n, fr, q, 0]), t=(np.arange(len(o)) + 1) * 20 * MYR)        # the reader of the library takes the frame's turning out again, so it is put in here
    sys.exit()
from tid1_flow import *
def table_(L, lab):
    o = []
    for i in range(len(L.t)):
        for a in (0., 60., 120.):
            S = side(a, 0., 1200.); q = seen(L.X[i], L.V[i], L.m[i], *S); k = q["k"] & (L.m[i] > .6)
            if k.sum() > 14: y = [L.V[i][k] @ S[j] for j in (1, 2)]; d = np.concatenate([abs(u - np.median(u)) for u in y]); o.append((q["M"], q["R"] / q["RJ"], np.log10(1.4826 * np.median(d) / spread(q["M"], q["R"])[0])))
    o = np.array(o); print(lab); [print(f"   size {x0:.2f} to {x1:.2f}: " + " | ".join(f"{a}-{b} suns {np.median(o[k, 2]):+.3f} ({k.sum() // 3})" for a, b in ((60, 120), (120, 240), (240, 480), (480, 1000)) for k in [(o[:, 1] >= x0) & (o[:, 1] < x1) & (o[:, 0] >= a) & (o[:, 0] < b)] if k.sum() > 8)) for x0, x1 in ((.15, .22), (.22, .3), (.3, .4), (.4, .6))]
table_(Library("", tmin=100.), "with the tide (the library used)"); table_(Library("free", tmin=100.), "twelve births without any tide")
