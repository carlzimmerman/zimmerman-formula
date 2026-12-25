"""FDS1, after the fact, no vote: how much of the flat shape does the Milky Way allow if the 43 downward pulls share an error? MWF1's own fit, its table, its shares.
  python3 -B fds1_limit.py -> fds1_limit.out        needs MWF1's folder beside this one
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import contextlib, io, os, sys
import numpy as np
ME = os.path.abspath(__file__); H = os.path.dirname(ME); F = os.path.join(H, "..", "MWF1_milky_way_with_free_ordinary_matter", "mwf1.py"); __file__ = F
with contextlib.redirect_stdout(io.StringIO()): exec(open(F).read().split('if __name__ == "__main__":')[0])
__file__ = ME
W = np.linspace(0, 1, 21); A = np.linspace(-3, 3, 25)
def least(j):
    f, w, sc = j; return min(fit(float(w), f, dV=(V3, E3), dK=(K * (1 + sc * a), EK * (1 + sc * a)))["chi2"] + a * a for a in (A if sc else (0.,)))
if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    J = [(f, w, s) for s in (0., .05, .1) for f in ("canonical", "alt") for w in W]; L = []
    with ProcessPoolExecutor(6) as q: X = np.array(list(q.map(least, J))).reshape(3, 2, 21)
    for i, s in enumerate((0, 5, 10)):
        for k, f in enumerate(("canonical", "alt")):
            u = np.linspace(0, 1, 1001); y = np.interp(u, W, X[i, k]); L.append("shared error %2d per cent, %-9s: within 4 of the best up to a share of %.2f; chi-square round %.1f, flat %.1f" % (s, f, u[y <= y.min() + 4].max(), X[i, k, 0], X[i, k, -1]))
    print("\n".join(L)); open(os.path.join(H, "fds1_limit.out"), "w").write("After the fact, no vote.\n" + "\n".join(L) + "\n")
