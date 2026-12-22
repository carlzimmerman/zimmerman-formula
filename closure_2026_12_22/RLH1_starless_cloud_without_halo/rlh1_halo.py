"""RLH1, like for like: cold halos on the same data with a mass grid fine enough, all three backgrounds; Newton with the gas alone; Cloud-9. Usage: python3 -I rlh1_halo.py <factor on the halo depth>"""
import sys, os, math, json
L = os.path.dirname(os.path.abspath(__file__)); FAC = float(sys.argv[1]); src = open(os.path.join(L, "rlh1.py")).read().split("# ---- K1, K2")[0].replace("os.path.dirname(os.path.abspath(__file__))", "L"); sys.argv = ["x"]; exec(src)
etas = {u: share(u, "A")[0] for u in UVB}; CS_ = CS2 / FAC; lc = np.log(np.geomspace(1.5, 24, 13)); R = {"factor": FAC}
def gas(lm, c):
    global CS2; keep = CS2; CS2 = CS_; q = nfw(10 ** lm, c); CS2 = keep; return q
def mass(lm, c, u): r, y, _ = gas(lm, c); return Cloud(r, y, etas[u]).M
def edge(c, u, want, lo=8.8, hi=11.2):
    for _ in range(18): m = (lo + hi) / 2; lo, hi = (m, hi) if mass(m, c, u) < want else (lo, m)
    return (lo + hi) / 2
W9F = ring(.05, 2.9); c9 = lambda c: ((c.seen(W9, 4.66) - 1.63e19) / .18e19) ** 2 + ((c.seen(W9F, 4.66) - 3.35e18) / .22e18) ** 2 + ((c.M / (2.36e5 * 4.66 ** 2) - .24) / .04) ** 2
for u in UVB:
    out, nine = [], []
    for x in lc:
        c = math.exp(x); lm = np.linspace(edge(c, u, 4e4), edge(c, u, 6e6), 26); cl = [Cloud(*gas(a, c)[:2], etas[u]) for a in lm]; out.append(best(table(cl), lm))
        if u == "HM01": q = [c9(z) for z in cl]; k = int(np.argmin(q)); nine.append((q[k], 10 ** lm[k], c))
    c2 = np.array([z[0] for z in out]); f = np.linspace(lc[0], lc[-1], 400); s = np.interp(f, lc, c2); k = int(np.argmin(c2)); pull_ = ((f - math.log(13)) / math.log(10) / .16) ** 2; j = int(np.argmin(s + pull_)); m13 = float(np.interp(math.log(13), lc, c2))
    R[u] = dict(free=[float(c2[k]), 10 ** out[k][1], math.exp(lc[k]), out[k][2], out[k][3]], cosmic=[float((s + pull_)[j]), math.exp(f[j])], at13=m13, by_c=[(math.exp(a), float(b)) for a, b in zip(lc, c2)])
    print(f"{u}: free halo {10 ** out[k][1]:.3g} Msun, c {math.exp(lc[k]):.1f}, D {out[k][2]:.2f}: chi2 {c2[k]:.2f}, p(2) {chi2.sf(c2[k], 2):.3g}; drawn to the cosmic concentration: c {math.exp(f[j]):.1f}, chi2 {(s + pull_)[j]:.2f}, p(3) {chi2.sf((s + pull_)[j], 3):.3g}; at c 13: {m13:.1f}\n    chi2 by c: " + ", ".join(f"{math.exp(a):.1f}: {b:.1f}" for a, b in zip(lc, c2)))
    if nine: q = min(nine); z = min(nine, key=lambda t: abs(t[2] - 13)); print(f"    Cloud-9 (look): best halo {q[1]:.3g} Msun, c {q[2]:.1f}: chi2 {q[0]:.1f}; at c {z[2]:.0f}: {z[0]:.1f}"); R["cloud9"] = [q, z]
if FAC == 1:
    n0 = np.geomspace(1e-4, .3, 40); r, Y, M = solve(n0, 0., nedge=NBAR, r1=4000.); cl = [Cloud(r, Y[:, k], etas["HM01"]) for k in range(len(n0))]; z = best(table(cl), np.log(n0)); print(f"Newton with all the gas and no halo: chi2 {z[0]:.1f} at n0 {math.exp(z[1]):.3g}, D {z[2]:.2f}: VLA {z[3][0]:.3g}, FAST {z[3][1]:.3g}, flux {z[3][2]:.3f}, width {z[3][3]:.1f}"); R["newton"] = z[0]
json.dump(R, open(os.path.join(L, f"rlh1_halo_{FAC:g}.json"), "w"), indent=1, default=float)
