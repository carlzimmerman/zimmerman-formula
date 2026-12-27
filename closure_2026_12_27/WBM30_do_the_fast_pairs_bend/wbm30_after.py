"""WBM30, written after both readings; no vote. (1) How much of psi rests on the strongest pairs, and on the speed? The same questions put to made-up skies with every, half or no fast pair hiding a star. (2) Does psi care where phi sits (phi of the main row stands at the end of its scale)? -> after.out
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; sys.argv[1:] = []
from wbm30_read import *
K = table(); D, _ = real(K); A, B = sides(K); p = np.load(O30 / "noise_main.npz")["p"]; x = K["x"][B.i]; f = x >= FAST; NS = 400
CUT = (("1.7 to 1.9", f & (x < 1.9)), ("1.9 and over", x >= 1.9))


def ask(p):
    a, b = B.dens(p); r = np.log(b / a); o = np.where(f)[0]; o = o[np.argsort(-r[o])]; L = lambda u: np.array([np.log1p(s * (np.exp(r[u]) - 1)).sum() for s in PS]); w = lambda u: (lambda l: [PS[l.argmax()], l.max() - l[0], l.max() - l[-1]])(L(u)); return np.array([w(o), w(o[2:]), w(o[5:])] + [w(np.where(c)[0]) for _, c in CUT])


B.set(D[B.i]); R = ask(p); T = Side("truth", "fast", K, keep=True); g = np.random.default_rng([30, 12]); S = {}
for psi in (0, .5, 1): S[psi] = []; [(B.set(T.draw(g.random(len(T.i)) < psi, g, p)), S[psi].append(ask(p))) for _ in range(NS)]; S[psi] = np.array(S[psi])
print("fast pairs: %d; 1.7 to 1.9: %d; 1.9 and over: %d. Best psi (ln L over 0, over 1); then the middle of %d made-up skies and how many of them lie as low as the real one" % (f.sum(), CUT[0][1].sum(), CUT[1][1].sum(), NS))
for j, nm in enumerate(("all", "without the two strongest", "without the five strongest", "1.7 to 1.9", "1.9 and over")): print("%-28s %.2f (%.1f, %.1f)" % (nm, *R[j]), *[" | planted %.1f: %.2f, as low %.3f, as high %.3f" % (psi, np.median(S[psi][:, j, 0]), (S[psi][:, j, 0] <= R[j, 0]).mean(), (S[psi][:, j, 0] >= R[j, 0]).mean()) for psi in S])
d = S[1][:, 4, 0] - S[1][:, 3, 0]; print("psi of 1.9 and over less psi of 1.7 to 1.9: %.2f; made-up skies with all hidden as far apart: %.3f; with half: %.3f" % (R[4, 0] - R[3, 0], (d >= R[4, 0] - R[3, 0]).mean(), ((S[.5][:, 4, 0] - S[.5][:, 3, 0]) >= R[4, 0] - R[3, 0]).mean()))
A.set(D[A.i]); B.set(D[B.i])
for phi in (0, .35, 1, 2, 3.5): q = fit_slow(A, phi, p)[1]; r = ask(q)[0]; m = answer(share_fast(B, q, ~f), PS); print("errors fitted with phi held at %.2f: psi fast %.2f (%.1f, %.1f) | psi middle %.2f +- %.2f (%.1f, %.1f)" % (phi, *r, *m), flush=True)
