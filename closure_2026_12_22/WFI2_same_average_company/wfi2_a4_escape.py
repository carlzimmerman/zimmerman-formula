"""WFI2, after A4, information only: how many more companions per halo would blue galaxies need for light halos to fit speeds and places? Company of simulated blue hosts is multiplied by B; the halo-mass link then has to be stronger to keep the sky's ratio, so lines are read at ln ratio - ln B. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled."""
import os, multiprocessing as mp
import numpy as np, wfi2_lib as L, wfi2_a4 as A
from scipy.stats import chi2 as CH
if __name__ == "__main__":
    os.chdir(L.HERE); out = []; say = lambda t: (print(t, flush=True), out.append(t)); SC = np.load(os.path.join(L.CACHE, "wfi2_a4_sc.npy")); FA = (0., .15, .3)
    with mp.get_context("spawn").Pool(4, A.init, (["main"],)) as p:
        F = dict(zip([(s, a) for s in L.SM for a in FA], p.map(A.j_fam, [(("main", s), a, 0., -1) for s in L.SM for a in FA], 1))); J = [(s, list(range(i, i + 30))) for s in L.SM for i in range(0, 300, 30)]; B = p.map(A.j_sky, [(("main", s), i) for s, i in J], 1); O = p.map(A.j_sky, [(("main", s), [-1]) for s in L.SM], 1)
    bs = [sum(B[10 * j:10 * j + 10], []) for j in range(3)]; bt = [([bs[j][i][0] for j in range(3)], [bs[j][i][1] for j in range(3)]) for i in range(300)]; v, q = [o[0][0] for o in O], [o[0][1] for o in O]; Y = A.order(v); sl = {}
    A.init(["main"])
    for j, s in enumerate(L.SM):          # local slope of the red curve at the blue classes' company
        P = A.SKY[("main", s)]; K = np.array([P["Ka"][~P["blue"] & (P["ir"] == i)].mean() for i in range(L.NR)]); S = np.array([L.fith(np.bincount(P["b"][(~P["blue"] & (P["ir"] == i))[P["I"]]], P["w"][(~P["blue"] & (P["ir"] == i))[P["I"]]], A.nb), A.W0)[0] if K[i] > .02 else np.nan for i in range(L.NR)]); g = K > .02; n = np.array([(~P["blue"] & (P["ir"] == i))[P["I"]].sum() for i in range(L.NR)]); c = np.polyfit(np.log(K[g]), np.log(S[g]), 2, w=np.sqrt(n[g])); kb = np.log([P["Ka"][P["blue"] & (P["ib"] == i)].mean() for i in range(3)]); sl[j] = (c, kb)
    for a in FA:
        l = [F[(s, a)] for s in L.SM]; Cv = A.cov(bt, l) + SC[0 if a < .2 else 1]; r = []
        for b in np.arange(1., 3.01, .1):
            pr = []
            for j in range(3): e = A.ev(l[j], q[j] - np.log(b)); c, kb = sl[j]; e[:3] += np.polyval(c, np.maximum(kb - np.log(b), np.log(.02))) - np.polyval(c, kb); pr.append(e)
            d = Y - A.order(pr); r.append((b, float(d @ np.linalg.solve(Cv, d))))
        r = np.array(r); i = r[:, 1].argmin(); ok = r[CH.sf(r[:, 1], 17) > .05, 0]; o1 = r[r[:, 1] < r[i, 1] + 1, 0]; say(f"late-halo link {a}: best factor B {r[i, 0]:.1f} [{o1[0]:.1f}, {o1[-1]:.1f}], chi-square {r[i, 1]:.1f} for 17 (B 1: {r[0, 1]:.1f} for 18); chance above 5 per cent for B " + (f"{ok[0]:.1f} to {ok[-1]:.1f}" if len(ok) else "none"))
    open("wfi2_a4_escape.out", "w").write("\n".join(out) + "\n")
