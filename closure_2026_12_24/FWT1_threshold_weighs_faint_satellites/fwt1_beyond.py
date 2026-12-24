"""FWT1, after the fact, no vote: where the law lets go, does cold charge pile up at the threshold? Read from JLY1's stored runs of GWP14's program (galaxies of 7.5e10 Msun, supply 20 and 60). The outskirts of a big galaxy are the hardest place: touches are rarest there.
  python3 -B fwt1_beyond.py -> fwt1_beyond.out.   Information only; adopts nothing; footings never pooled."""
import os, math, numpy as np; HERE = os.path.dirname(os.path.abspath(__file__)); D_ = os.path.join(HERE, "..", "..", "_external_data", "jly1", "clock"); L = []
G, M, D0 = 4.30091e-6, 7.5e10, .0741; A0 = dict(canonical=9.3603e-11 * 3.0856776e13, alt=1.1312e-10 * 3.0856776e13); RATE = 500 * 200e5 * 3.156e16 * 1.989e33 / 3.0857e21 ** 3
def P(s): print(s); L.append(s)
P("cold pull over a0 (the threshold is %.4f), at radii over the place where the law lets go; what the law alone would give there; touches per billion years" % D0)
for f, a0 in A0.items():
    re = math.sqrt(12.5 * G * M / (D0 * a0))
    for k, (X, gr) in enumerate(((20, .5), (20, 1.), (60, .5), (60, 1.))):
        d = np.load(os.path.join(D_, "%s_%d.npz" % (f, k))); R, m = d["R"][-1].astype(float), d["m"].astype(float); i = np.argsort(R); c = np.cumsum(m[i]); x = np.array([.7, 1., 1.3, 1.6, 2., 2.4]); r = re * x; Mc = np.interp(r, R[i], c); D = G * Mc / r ** 2 / a0; end = math.sqrt(G * X * M / (D0 * a0)) / re
        b = G * M / r ** 2 / a0; g = .5 * (b + np.sqrt(b * b + 4 * b)); law = g / (1 + g); rho = (np.interp(1.1 * r, R[i], c) - np.interp(.9 * r, R[i], c)) / (4 * math.pi / 3 * (1.1 ** 3 - .9 ** 3) * r ** 3)
        P("  %-9s supply %2d, growth %.1f, lets go at %.0f kpc, supply would end at %.2f times that: %s" % (f, X, gr, re, end, "; ".join("%.1f: %.3f (law %.3f, %.1f)" % z for z in zip(x, D, law, RATE * rho))))
P("FWT1; information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled"); open(HERE + "/fwt1_beyond.out", "w").write("\n".join(L) + "\n")
