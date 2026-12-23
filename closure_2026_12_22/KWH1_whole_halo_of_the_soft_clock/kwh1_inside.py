"""KWH1, information without a vote, after the frozen page: is the pull inside the core still the law's? CLF6's session asked: charge further out deepens the clock at the centre and moves the stiff zone inwards. python3 -B kwh1_inside.py -> kwh1_inside.out"""
from kwh1_table import *; LG = []; NM_ = int((MT < 1).sum())
def P(s=""): print(s, flush=True); LG.append(s)
P("pull over the law's at parts of the core; radius (r_M) from which it differs from the law by more than 5, 10, 20 per cent; core, shell start, end (r_M)")
for th in (.8, .5):
    for m0 in (.03, .08, .2):
        i = int(np.argmin(abs(np.log(MT[:NM_] / m0)))); z = np.load(f"{STORE}/w_{th:g}_{i:03d}.npz")["o"]; fst = np.nanargmin(np.where(z[:, 3] < 0, abs(np.log(z[:, 6] / 5)), np.nan)) if (z[:, 3] < 0).any() else 0
        for x in (5., 10., 20., 60.):
            j = int(np.nanargmin(abs(np.log(z[:, 6] / x)))); X, R, core, sh, W0 = z[j, 6], z[j, 1], z[j, 2], z[j, 3], z[j, 4]; o, f = halo(W0, MT[i], th); r, q = o[:, 0], o[:, 1] / lawM(o[:, 0]); at_ = [float(np.interp(c * core, r, q)) for c in (.25, .5, .75, 1.)]; dv = []
            for t in (.05, .1, .2): k = np.flatnonzero((abs(q - 1) > t) & (r < R)); dv.append(r[k[0]] if len(k) else np.nan)
            P(f"theta {th:g} mu r_M {MT[i]:.3f} X {X:5.1f}: at 0.25, 0.5, 0.75, 1 of the core " + " ".join(f"{v:.2f}" for v in at_) + "; differs from " + " ".join(f"{v:.2f}" for v in dv) + f"; core {core:.2f}, shell {sh:.2f}, end {R:.2f}")
P("Termination line: KWH1; " + END); open(HERE + "/kwh1_inside.out", "w").write("\n".join(LG) + "\n")
