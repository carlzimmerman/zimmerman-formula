"""Step 18: the law's own line is not flat once star masses are noisy (step 11). Joint words if the law's slope is moved by that tilt: DESI samples 0.12 dex, SDSS sample 0.08 dex.
An upper limit: part of the noise is already in the weighed stars."""
import sys
sys.argv = ["s18"]
import s10_words as W
from lib import *
from scipy.stats import chi2
P = W.P = Log("s18_noiselaw")
M = W.load("main")
W.MAIN = M
Y = np.load(os.path.join(CACHE, "yard.npz"))
SH = dict(B=(np.log(.69/.75), -.27), D=(np.log(.69/.75), -.27), C=(np.log(.73/.75), -.10))
for names in ("BC", "BCD"):
    for ft in FEET:
        l = {(n, ft, v): Y["0_own_%s_%s_%s" % (n, ft, v)] for n in names for v in ("n0", "n1")}
        a = W.judge(M, ft, "flat law", names, lines=l, show=False)
        q = dict(M)
        for n in names:
            q["%s_%s_p" % (n, ft)] = M["%s_%s_p" % (n, ft)] - np.array(SH[n])
        b = W.judge(q, ft, "tilted", names, lines=l, show=False)
        best = min(a[4].values())
        P("%-3s %-9s: law chi2 with a flat line %.1f (p %.3f), with the tilt of noisy star masses %.1f (p %.4f); halos %.1f; D %+.1f becomes %+.1f" % (names, ft, a[2], a[3], b[2], b[3], best, a[1], best - b[2]))
