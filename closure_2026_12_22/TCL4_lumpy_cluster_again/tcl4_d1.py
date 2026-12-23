"""TCL4 D1 (DEPARTURES.md): the fifth fine part for X-COP like start 14, laid where the body's lump ends, and the runs still missing.
  python3 -W ignore -B tcl4_d1.py fine | 2 | 0 [canonical] | 0w4     (the fine part; the 2 Gyr run on alt with it; the run without loss on alt, or on canonical; the run without loss on alt with the fifth fine part at once)
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import sys; sys.dont_write_bytecode = True
import numpy as np, tcl4_lib as Q, tcl4_grid as R
K, S = "xcop", 14; NEW = "%s/fine_%s_s%d_w4.npz" % (Q.BIG, K, S)
if sys.argv[1] == "fine":
    q = np.zeros(64 ** 3, bool)
    for w in range(4):
        z = np.load(R.nm(K, "alt", 2., S, "_w%d" % w if w else "") + "_end.npz"); x = z["x"].astype(float); m = z["m"].astype(float); c, _ = Q.densest(x, m, z["cold"], z["body"][:3].astype(float)); ib = Q.start(K, S, R.finepart(K, S, w))[1]; xc = x[z["cold"]]; assert len(ib) == len(xc)
        k = ((xc - c) ** 2).sum(1) < 9e6; q[ib[k]] = True; print("try %d: core %.1f Mpc from the middle, %d blocks end within 3 Mpc of it" % (w, np.linalg.norm(c) / 1e3, len(np.unique(ib[k]))))
    q = q.reshape((64,) * 3)
    for ax in range(3): q = q | np.roll(q, 1, ax) | np.roll(q, -1, ax)
    old = R.finepart(K, S, 3).reshape(q.shape); np.savez_compressed(NEW, q=q | old); print("fine blocks: %d of the fourth part, %d new, %d in all" % (old.sum(), (q & ~old).sum(), (q | old).sum())); sys.exit()
if sys.argv[1] in ("2", "0w4"):
    o = R.go(Q.start(K, S, R.finepart(K, S, 4))[0], K, "alt", 2. if sys.argv[1] == "2" else 0, S, "_w4"); print("heavy share %.4f, line 0.02: %s" % (o["core"]["heavy"], "counts" if o["core"]["heavy"] < .02 else "does not count"))
else: o = R.clean(K, sys.argv[2] if len(sys.argv) > 2 else "alt", 0, S); print("heavy share %.4f, line 0.02: counts" % o["core"]["heavy"])
