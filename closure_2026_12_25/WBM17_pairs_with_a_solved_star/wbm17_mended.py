"""WBM17 addendum B: the reading with the mended comparison spreads.  template ROW FOOT BOOST SET | cal ROW FOOT TRUTH n SEED | forecast | read.   WBM17_SHAPES=own (default) second pass, =first the first one"""
import sys
import wbm17_mend as M
import wbm17_read as R
from wbm17_read import *
P = "" if R.OWN else "first_"; N = 200; NSET = {"main": 3}; TODO = [r for r in ROWS if r != "pubshape"] if R.OWN else ["main", "pubshape"]
R.TAG = "mended_" + P; R.CAL = OUT / "mend" / (P + "cal"); R.CAL.mkdir(exist_ok=True); SET = [1]
R.tfile = lambda row, ft, j: OUT / "mend" / (P + "n%d_s%d_%s_%s_%d.npy" % (N, SET[0], row, ft, j)); One = R.Fit2


class Mean:
    """the fit with each set of spreads; the answer is their mean"""
    def __init__(self, row, ft):
        self.F = []
        for s in range(1, NSET.get(row, 1) + 1): SET[0] = s; self.F.append(One(row, ft))

    def __call__(self, D, v, w): self.each = np.array([F(D, v, w) for F in self.F]); return list(self.each.mean(0))


R.Fit2 = Mean


def wobble():
    """typical scatter of beta from set to set on made-up skies (main reading), worse footing"""
    o = []
    for ft in ("can", "alt"):
        D, q = setup("main"); w = np.ones(len(D["s"])); F = Mean("main", ft); b = []
        for i in range(12): F(D, made(D, shape(D, q, 300 + i), 3 * 10 ** 8 + i, lawof(ft, i % 2), f=R.FH), w); b.append(F.each[:, 0].var(ddof=1))
        o.append(np.sqrt(np.mean(b)))
    return o


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "template": SET[0] = int(a[4]); R.tfile(a[1], a[2], int(a[3])).exists() or M.common(a[1], a[2], int(a[3]), N, SET[0])
    if a[0] == "cal": R.cal(a[1], a[2], float(a[3]), int(a[4]), int(a[5]))
    if a[0] in ("forecast", "read"):
        o = wobble(); R.SYS = float(np.hypot(.1, max(o))); print("scatter from set to set, canonical and alt: %.3f %.3f; added to every error: %.3f" % (*o, R.SYS)); keep = R.ROWS; R.ROWS = {k: keep[k] for k in TODO}
        if a[0] == "forecast": R.forecast()
        else:
            for ft in ("can", "alt"): D, q = setup("main"); F = Mean("main", ft); F(D, np.load(OUT / "locked_motion.npz")["dv"][D["row"]], np.ones(len(D["s"]))); print(ft, "real pairs, each set by itself: beta", F.each[:, 0].round(2), "h", F.each[:, 2].round(2))
            R.read()
