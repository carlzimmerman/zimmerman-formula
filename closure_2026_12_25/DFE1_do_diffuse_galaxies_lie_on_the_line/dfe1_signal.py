"""DFE1 after both programs, no votes: power of the first program with made-up listed galaxies as near the noise as the real ones, and its answer to the second program's way out (the listed ones on the others' line with twice the spread of speeds).
python3 -W ignore -B dfe1_signal.py low|wide|same FIRST LAST      (canonical; prints one line a sky)      python3 -B dfe1_signal.py sum
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, glob, inspect; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import dfe1 as D, numpy as np; LINE, E0 = -.021, .004; WORLD = dict(low=(-.17, .15, "0.17 low, spread 0.15"), wide=(LINE, .18, "on the others' line, spread 0.18"), same=(LINE, .08, "on the others' line, spread 0.08")); F = lambda w, a: os.path.join(D.W_, f"signal_{w}_{a}.json")
if sys.argv[1] == "sum":
    print("canonical; listed galaxies only, 92 a sky; the line held at -0.021 +- 0.004; signal made as near 6.5 as the real one")
    for w, (lv, sc, lab) in WORLD.items():
        R = [r for f in sorted(glob.glob(F(w, "*"))) for r in json.load(open(f))]; m, s, q = np.array([r[0] for r in R]), np.array([r[1] for r in R]), np.array([r[3] for r in R]); e = np.hypot(np.hypot(s, E0), D.OUT); z = (m - LINE) / e
        print(f"   {lab:36s} {len(R):2d} skies: level back {m.mean():+.3f} (true {lv:+.3f}), from sky to sky {m.std(ddof=1):.3f}, quoted {s.mean():.3f}; spread back {np.mean([r[2] for r in R]):.2f}; gap below -2.5 errors in {(z < -2.5).sum()}, as low as the real -3.7 in {(z < -3.7).sum()}, level at or below the real -0.180 in {(m <= -.18).sum()}; (signal / 6.5)^2 quartiles {np.round(q.mean(0), 1)} (real 1.3 1.8 2.7)")
    print(D.END); sys.exit()
w, a, b = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); lv, sc, lab = WORLD[w]; ns = dict(D.__dict__); exec(inspect.getsource(D.made).replace("abs(rg.normal(0, .08)) + .02", repr(sc)), ns); assert repr(sc) in inspect.getsource(D.made).replace("abs(rg.normal(0, .08)) + .02", repr(sc)); t = D.load("canonical"); U, O, OS = D.groups(t); R = []
for n in range(a, b):
    f = 1.
    for _ in range(4):      # bring the middle signal to the real one
        rg = np.random.default_rng(9100 + n); sig = float(np.clip(rg.normal(8, 1.5), 5, 11)); q = dict(t, snc=t["snc"] * f); W, B = ns["made"](q, U, np.full(int(U.sum()), lv), rg, sig); s2 = (q["snc"][U] / np.sqrt(W) / 6.5) ** 2; f *= float(np.sqrt(1.8 / np.median(s2)))
    W5, BA = t["W50"].copy(), t["ba"].copy(); W5[U], BA[U] = W, B; r = D.fit(D.Group(dict(q, W50=W5, ba=BA, W=W5), U, []), n, dict(fix={}), nw=28, nstep=450, burn=220); R.append([r["mid"][0], r["sd"][0], r["nuis"]["scatter"][1], list(np.percentile(s2, [25, 50, 75]))]); json.dump(R, open(F(w, a), "w")); print(w, n, np.round(R[-1][:3], 3), np.round(R[-1][3], 1), flush=True)
