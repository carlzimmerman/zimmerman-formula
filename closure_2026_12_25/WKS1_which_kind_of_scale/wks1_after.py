"""WKS1 after the word, no votes: where the best ramps sit in plain units; which witness asks for what; can a second place or a wrong star mass do it instead; what the law plus nothing asks. python3 -W ignore -B wks1_after.py
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; sys.path.insert(0, os.environ.get("WKS1_LANE", os.path.dirname(os.path.abspath(__file__)))); from wks1 import *
UN = dict(length=("kpc", 1.), time=("million years, r / V", 977.8), density=("suns per cubic parsec, mean ordinary density inside", 3 / (4 * math.pi) / G / 1e9), speed=("km/s", 1.), pull=("a0", 1.), mass=("suns", 1.))
for ft in A0:
    z = np.load(os.path.join(EXT, f"pre_{ft}.npz")); q = json.load(open(os.path.join(OUT, "wks1_word.json")))[ft]; y, e = np.array(q["y"]), np.array(q["e"]); T = errs(z, e); g = Grade(ft, ch=T); c, _, h = g.chi(y[g.i]); say("[%s]" % ft); C = ((g.w(y[g.i] - g.off)[None] - g.R) ** 2).sum(1)
    for k in KINDS:
        lo, hi = np.load(os.path.join(EXT, f"lib_{ft}_extra_{k}.npz"))["span"]; m = np.flatnonzero(g.k == k); m = m[C[m] < C[m].min() + 4]; at = lambda Q, w: 10 ** (lo + (hi - lo) * (w - Q[0]) / (Q[1] - Q[0])) * UN[k][1]; b = g.Q[m[C[m].argmin()]]; H = [at(g.Q[j], .5) for j in m]; up = [g.Q[j][1] > g.Q[j][0] for j in m]; say("   %-8s chi2 %.1f: w = 1 at %.3g, one half at %.3g, 0 at %.3g %s; half-way point over all ramps within 4: %.3g to %.3g; grows with it in %d of %d" % (k, C[m].min(), at(b, 1.), at(b, .5), at(b, 0.), UN[k][0], min(H), max(H), sum(up), len(up)))
    for n in ("F", "A", "C", "K"): i = np.flatnonzero(np.isin(g.i, idx((n,)))); g1 = Grade(ft, ch=T, names=(n,)); c1, _, h1 = g1.chi(y[g1.i]); say("   %s alone (%d cells): constant %.1f, " % (n, len(i), c1[0][0]) + ", ".join("%s %.1f" % v for v in zip(KINDS, c1[0][1:])) + " | halos " + " ".join("%.1f" % v for v in h1[0]))
    # star masses wrong in step with gas share, free, on top of the law, a constant, each kind
    v = g.w(y[g.i] - g.off); a = g.w((z["lean"] / LEAN)[g.i]); s0 = g.w(z["S"][0][g.i] * 10); 
    for lab, B in (("star masses leaning on gas share, free", a[None]), ("all stars heavier or lighter, free", s0[None]), ("both", np.array([a, s0]))):
        f = np.linalg.lstsq(B.T, v, rcond=None)[0]; say("   law with gas counted fully + %s: %s, chi2 %.1f" % (lab, np.round(f, 2), ((v - f @ B) ** 2).sum()))
    say("   law with gas counted fully alone: chi2 %.1f (%.1f errors); w = 0 everywhere %.1f" % ((v ** 2).sum(), sig((v ** 2).sum(), g.n), C[np.flatnonzero((g.k == "constant") & (g.Q[:, 0] == 0))[0]]))
PUT("wks1_after")
