"""SCM1, reading only: the halo that each setting fits best with, and how much mass it lacks against the measured masses at face value (criteria, section 7). No vote.
  python3 -W ignore -B scm1_missing.py      (after scm1.py run)
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, os, math
import numpy as np
import scm1 as S
H = os.path.dirname(os.path.abspath(__file__)); B = json.load(open(S.BIG + "/best_real.json")); D = np.exp(S.MAIN[0]); L = []; P = lambda s="": (print(s), L.append(s)); R = list(S.RAD)
P("the kindest halo of each setting, 1e11 Msun: X = cold over ordinary mass; end of the core and mass inside 80 kpc; lack = measured less the clock's, at face value, inside 50 and 80 kpc")
for f in S.A0:
    P("\n" + f); G = []
    for t in S.TH:
        for m in S.MU:
            q = B["%s|%g|%g" % (f, m, t)]["main"]; M = np.exp(q["lnM"][:13]); h = q["halo"]; k = [D[R.index(r)] - M[R.index(r)] for r in (50, 80)]; w = m in S.VOTE; G += [(h[0], h[2], h[1], M[-1], k[0], k[1], t)] if w else []
            P("  theta %-4g %4g per Mpc%s: X %5.1f, core to %3.0f kpc, all to %3.0f, mass inside 80 kpc %.2f; lack %+.2f at 50, %+.2f at 80" % (t, m, " *" if w else "  ", h[0], h[2], h[1], M[-1], k[0], k[1]))
    for nm, g in (("every theta", G), ("theta 0.5", [x for x in G if x[-1] == .5]), ("theta 0.8 and 0.95", [x for x in G if x[-1] > .6])): a = np.array(g); P("  6.3 to 10 per Mpc, %s: X %.0f to %.0f, core to %.0f to %.0f kpc, mass inside 80 kpc %.1f to %.1f, lack at 50 kpc %.1f to %.1f, at 80 kpc %.1f to %.1f" % (nm, *[v for c in (0, 1, 3, 4, 5) for v in (a[:, c].min(), a[:, c].max())]))
P("SCM1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(H + "/scm1_missing.out", "w").write("\n".join(L) + "\n")
