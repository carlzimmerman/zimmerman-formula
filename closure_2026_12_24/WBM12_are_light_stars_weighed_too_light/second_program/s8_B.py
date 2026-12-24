"""step 8: part B on the real speeds"""
from s1_lib import *
import partB as BB
np.seterr(all="ignore"); P = load_pairs(); C = Colours(P); st = {l: P[l]["strong"] for l in LISTS}; g = np.random.default_rng(12); draws = BB.MU + BB.SMU * g.normal(size=(32, 7)); B0 = float(sys.argv[1]) if len(sys.argv) > 1 else 0.
S = np.load(os.path.join(EXT, "wbm5/sky_nohidden.npz")); W = np.concatenate([np.load(os.path.join(EXT, "wbm11/wide_sky7_%02d.npy" % i)) for i in (0, 3, 6, 9)]).astype(float); cN = np.load(os.path.join(EXT, "wbm7/close_sky7.npy"), mmap_mode="r")
def chi(b, e, V=0): Cv = np.diag(e ** 2) + V; return b @ np.linalg.solve(Cv, b), (b ** 2 / np.diag(Cv)).sum()
def word(a, b): return "THE TREND GOES" if a < 11.1 and a < b / 2 else "THE MASSES DO NOT FIT THE PAIRS" if a > b and a > 11.1 else "IN PART"
print("lists:", list(FIVE)); f = lambda x: " ".join("%+.3f" % v for v in x)
for est in ("middle", "shape"):
    b0, e0 = BB.five(P, est, st), BB.errors(P, est, st); print("[%s] before             " % est, f(b0), "+-", f(e0)); x0 = chi(b0, e0)
    sk = []
    for k in range(8): Q = {l: dict(P[l], v=(S[l + "|N"][k].astype(float) if l[-1] != "N" else W[k] if l == "N" else np.array(cN[k])) * P[l]["vc"]) for l in LISTS}; sk.append(BB.five(Q, est, st))
    sk = np.mean(sk, 0); print("   made-up Newton pairs, no hidden stars, mean of 8 skies", f(sk))
    for name, bb, sel in (("steps", 0., st), ("steps + %.2f x excess" % .42, .42, st), ("steps, strong chosen anew", 0., None)):
        R = {l: BB.corrected(P[l], C, b=bb) for l in LISTS}; b1, e1 = BB.five(R, est, sel), BB.errors(R, est, sel); V = np.cov(np.array([BB.five({l: BB.corrected(P[l], C, mu=m, b=bb) for l in LISTS}, est, sel) for m in draws]).T) if est == "middle" or name == "steps" else V
        x1, x1d = chi(b1, e1, V); print("[%s] after %-26s" % (est, name), f(b1), "+-", f(e1), "steps' spread", f(np.sqrt(np.diag(V)))); print("   chi2 before %.1f; after %.1f (steps' spread with its links), %.1f (without links); word: %s / %s;  against made-up pairs: before %.1f after %.1f" % (x0[0], x1, x1d, word(x1, x0[0]), word(x1d, x0[0]), chi(b0 - sk, e0)[0], chi(b1 - sk, e1, V)[0]))
