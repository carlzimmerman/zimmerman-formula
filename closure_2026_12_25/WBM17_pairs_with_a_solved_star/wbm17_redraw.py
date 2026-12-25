"""WBM17, after the second pass: the comparison spreads (templates) of the main reading made again from other random draws, nothing else changed.  make SET FOOT BOOST | fit"""
import os, sys; os.environ["WBM17_SHAPES"] = "own"
import wbm17_read as R
from wbm17_read import *
A = OUT / "redraw"; A.mkdir(exist_ok=True)
def use(s): R.tfile = lambda row, ft, j: A / ("s%d_%s_%s_%d.npy" % (s, row, ft, j))
if sys.argv[1] == "make":
    s = int(sys.argv[2]); use(s); m0 = R.made; R.made = lambda D, al, seed, *a, **k: m0(D, al, seed + 10 ** 9 * s // 2, *a, **k); template("main", sys.argv[3], int(sys.argv[4]))
else:
    D, o = setup("main"); v = np.load(OUT / "locked_motion.npz")["dv"][D["row"]]; w = np.ones(len(D["s"])); keep = R.tfile
    for ft in ("can", "alt"):
        S = [made(D, shape(D, o, 300 + i), 3 * 10 ** 8 + i, lawof(ft, i % 2), f=FH) for i in range(8)]; b = []
        for s in (0, 1, 2, 3, 4):
            R.tfile = keep if s == 0 else R.tfile
            if s: use(s)
            F = R.Fit2("main", ft); b.append([F(D, u, w)[0] for u in [v] + S])
        b = np.array(b); print(ft, "real pairs, beta with the old spreads and four new sets:", b[:, 0].round(2), "scatter %.2f" % b[:, 0].std(ddof=1)); print("    eight made-up skies (Newton, law, ...): scatter from set to set", b[:, 1:].std(0, ddof=1).round(2), "typical %.2f" % np.sqrt((b[:, 1:].var(0, ddof=1)).mean()))
