"""WFI6 steps 3 and 4: ordinary mass the law needs, with and without an outside field, against the cosmic share and the gas measured. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing."""
import json, numpy as np, wfi6_lib as L, wfi6_mock as K
np.seterr(all="ignore"); CK = json.load(open("wfi6_check.json"))["cal"]; out = []; say = lambda t: (print(t, flush=True), out.append(t)); FB = .157; NG = np.exp(np.linspace(np.log(.5), np.log(30), 60)); CU, WU = np.polynomial.legendre.leggauss(64)
def pull(M, foot, e):
    """mean inward pull on a sphere of a point mass inside an even outside field of e a0 (true field), for the sister equation whose sphere mean is exact (gN times nu of the total Newton field)"""
    if e == 0: return L.law(M, L.RR, foot)
    a = L.A0[foot] / L.KU; gn = L.G * M / L.RR ** 2; en = e * e / (1 + e) * a; t = np.sqrt(gn[:, None] ** 2 + en ** 2 + 2 * gn[:, None] * en * CU); nu = .5 + np.sqrt(.25 + a / t); return (nu * (gn[:, None] + en * CU) * WU).sum(1) / 2
def cal(foot, n, i):
    k = np.array([CK[f"law {foot} {x:g} classes"] for x in (2., 3.5, 7.)])[:, i]; x = np.log([2., 3.5, 7.]); return np.array([np.interp(np.log(n), x, np.log(k[:, j])) for j in range(4)])
def needs(m, c, foot, e=0.):
    """N by class and for all three classes together, with errors; e: outside field"""
    B = len(m["s2"]); a, b = L.profile(m["N"][0, c]); Y = np.log(m["s2"][:, c, :, :4]); w = m["N"][0, c, :, :4]; lm = (m["lm"][c, :, :4] * w).sum(-1) / w.sum(-1); X = np.zeros((3, len(NG)))
    for i in range(3):
        C = L.shrink(Y[1:, i]) + .06 ** 2 * np.eye(4); W = np.linalg.inv(C)
        for j, n in enumerate(NG): d = Y[0, i] - cal(foot, n, i) - np.log(L.s2ring(pull(n * 10 ** lm[i], foot, e), a[i], b[i])[:4]); X[i, j] = np.array([(d - s) @ W @ (d - s) + (s / .10) ** 2 for s in np.linspace(-.35, .35, 71)]).min()
    def rd(x): f = np.exp(np.linspace(np.log(NG[0]), np.log(NG[-1]), 3000)); v = np.interp(np.log(f), np.log(NG), x); j = v.argmin(); o = f[v < v[j] + 1]; return f[j], np.log(o[-1] / o[0]) / 2, v[j]
    return [rd(x) for x in X] + [rd(X.sum(0))], lm
if __name__ == "__main__":
    P = L.sky(); M = L.draws(P, 200); zero = [np.zeros(len(p["ok"]), bool) for p in P]; mc = L.measure(P, L.CL, M, match=False); ma = L.measure(P, L.CL, M, match=False, blue=zero); R = {}; f3 = lambda v: "; ".join(f"{a:.1f} x/ {np.exp(b):.2f} ({c:.1f})" for a, b, c in v)
    for ft in L.A0:
        for nm, m, c in (("all", ma, 0), ("red", mc, 0), ("blue", mc, 1)):
            v, lm = needs(m, c, ft); R[f"{ft} {nm}"] = v; say(f"{ft}, {nm}: star masses of ordinary matter the law needs, by class 10.6-10.9-11.2-11.7 and all three with one number (chi-square; 3 free of, 11 all): {f3(v)}")
        s = [f"{e:g} a0: " + " ".join(f"{x[0]:.1f}" for x in needs(ma, 0, ft, e)[0]) for e in (0., .01, .02, .03)]; say(f"    step 3, {ft}, need of all galaxies with an outside field, by class and together: " + "; ".join(s)); q = [L.law(7e11, L.RR, ft)[np.searchsorted(L.RR, r)] for r in (50, 100, 160, 250)]; say("    pull left by the outside field, 7 star masses round 1e11, at 50 100 160 250 kpc: " + "; ".join(f"{e:g} a0 " + " ".join(f"{pull(7e11, ft, e)[np.searchsorted(L.RR, r)] / y:.2f}" for r, y in zip((50, 100, 160, 250), q)) for e in (.01, .02, .03)))
    import wfi1_lib as A; Z = K.load(); H = np.zeros((3, 4))
    for p in Z:
        T = p["T"]; n = np.bincount(p["I"][p["R"] < 300], minlength=len(p["lm"])); b = np.searchsorted(L.CL, p["lm"], "right") - 1
        for i in range(3): u = np.flatnonzero(p["ok"] & p["cen"] & (b == i)); Mi = A.nfw(np.full(len(u), 300.), T["Mv"][u], T["Rv"][u], T["Vm"][u]); ms = 10. ** p["lm"][u]; H[i] += [(T["Mv"][u]).mean() / ms.mean() / 9, Mi.mean() / ms.mean() / 9, np.average(T["Mv"][u], weights=n[u] + 1e-9) / np.average(ms, weights=n[u] + 1e-9) / 9, np.log10(T["Mv"][u]).mean() / 9]
    cs = ma["cs"][0, :, :4].sum(1) / .804; say("simulated halos of the same star mass: cosmic share of ordinary matter, star masses, whole halo " + " ".join(f"{x:.1f}" for x in FB * H[:, 0]) + "; inside 300 kpc " + " ".join(f"{x:.1f}" for x in FB * H[:, 1]) + "; hosts weighted by companions, whole halo " + " ".join(f"{x:.1f}" for x in FB * H[:, 2]) + "; mean log halo mass " + " ".join(f"{x:.2f}" for x in H[:, 3]) + "; companions' stars on the sky " + " ".join(f"{x:.2f}" for x in cs)); R["share"] = (FB * H[:, :3]).tolist(); R["cs"] = cs.tolist(); R["logMh"] = H[:, 3].tolist()
    json.dump(R, open("wfi6_need.json", "w"), indent=0, default=float); open("wfi6_need.out", "w").write("\n".join(out) + "\n")
