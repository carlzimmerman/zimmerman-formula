"""OPR6 after the fact, no vote. python3 -B -W ignore opr6_posthoc.py -> opr6_posthoc.out. Where the profile fails, what the curves alone say, and a check of the matrix products (this numpy prints false warnings)."""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); s = open(HERE + "/opr6_grade.py").read(); sys.argv = ["x", "posthoc"]; exec(compile(s[:s.index('if MODE == "mocks"')], "g", "exec"))
from opr6_halo import pull_edge, A0
SR = json.load(open(HERE + "/opr6_sparc.json")); yR = np.concatenate([a[:, 1] / a[:, 4] for a in F3])
pr = pred(0, PUB, "main"); c, d = lens(yR, pr, I7); Ci = np.linalg.inv(CC[np.ix_(I7, I7)]); b = np.array([min(float(np.einsum("i,ij,j", yR[I7] - pr[j, k, I7], Ci, yR[I7] - pr[j, k, I7])) + (DG[k] / .2) ** 2 for k in range(len(DG))) for j in (0, 8, 12)]); P(f"chi2 again by plain sums at mu_K 0, 3, 6.3: largest difference {np.max(np.abs(b - c[[0, 8, 12]])):.3f} ({'PASS' if np.max(np.abs(b - c[[0, 8, 12]])) < 0.05 else 'FAIL'})")
def cross(z, lv, fl):
    g = np.linspace(fl, 10, 5000); y = np.interp(g, GR, z); return g[np.argmax(y >= lv)]
for i, f in enumerate(FT):
    z = zz(sp(f, SR)); P(f"{f}: curves alone: strained from {cross(z, 3, FLOOR[f]):.2f}, ruled out from {cross(z, 5, FLOOR[f]):.2f} per Mpc; errors at floor, 3, 3.5, 4.2, 5: " + " ".join(f"{np.interp(v, GR, z):.1f}" for v in (FLOOR[f], 3, 3.5, 4.2, 5)))
    w = {g[0]: (cross(zz(sp(f, SR, g[0])), 3, FLOOR[f]), cross(zz(sp(f, SR, g[0])), 5, FLOOR[f])) for g in SR[f]["6.3"]["each"]}; a = min(w, key=lambda k: w[k][0]); e = max(w, key=lambda k: w[k][0]); P(f"   one galaxy out: strained from {w[a][0]:.2f} (without {a}) to {w[e][0]:.2f} (without {e}); ruled out from {min(v[1] for v in w.values()):.2f} to {max(v[1] for v in w.values()):.2f}")
    P(f"   extra pull at R_3 of a 1e11 Msun galaxy at the floor, at the strained and at the ruled-out value: " + ", ".join(f"{100*pull_edge(1e11, A0[f], v):.0f} per cent at {v:.2f}" for v in (FLOOR[f], cross(z, 3, FLOOR[f]), cross(z, 5, FLOOR[f]))))
    for nm, n, arm in (("rings 1 to 4, inside R_3 (0.03 to 0.10 Mpc)", 4, "main"), ("rings 1 to 5", 5, "main"), ("rings 1 to 6", 6, "main"), ("7 rings, arms N and E together", 7, "NE")):
        ix = np.concatenate([np.arange(n), 15 + np.arange(n)]); pr = pred(i, PUB, "N") + np.concatenate(ARM["E"][f])[None, None, :] if arm == "NE" else pred(i, PUB, arm); c, d = lens(yR, pr, ix); cf = lens(pr[0, 60], pr, ix)[0]; T = c + sp(f, SR); w = word(f, T, cf + FS[f], float(CHI2.sf(c[np.argmin(T)], len(ix)))); zl = zz(c)
        P(f"   {nm}: chi2 at 0 {c[0]:.1f}, best {c[np.argmin(T)]:.1f} at {GR[np.argmin(T)]:g}, p {CHI2.sf(c[np.argmin(T)], len(ix)):.2g} for {len(ix)} points; with the curves {w[0]} {w[1]}; lensing alone, errors at 0, floor, 3.5, 6.3: " + " ".join(f"{np.interp(v, GR, zl):.1f}" for v in (0, FLOOR[f], 3.5, 6.3)))
open(HERE + "/opr6_posthoc.out", "w").write("\n".join(L) + "\n")
