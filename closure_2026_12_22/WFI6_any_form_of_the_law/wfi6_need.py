"""WFI6 steps 3 and 4: ordinary mass the law needs, with and without an outside field, against the cosmic share and the gas measured. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing."""
import json, numpy as np, wfi6_lib as L, wfi6_mock as K
from scipy.interpolate import CubicSpline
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
    def rd(x): f = np.exp(np.linspace(np.log(NG[0]), np.log(NG[-1]), 3000)); v = CubicSpline(np.log(NG), x)(np.log(f)); j = v.argmin(); o = f[v < v[j] + 1]; return f[j], np.log(o[-1] / o[0]) / 2, v[j]
    return [rd(x) for x in X] + [rd(X.sum(0))], lm
GAS = {"groups of 10^12.7 to 10^14.1 (kSZ, Roper et al. 2510.12553, page text)": (.38, .11), "the same (abstract page)": (.21, .06), "bright DESI galaxies near the halo edge (kSZ, 2604.19745, read as 0.3 +- 0.06)": (.30, .06), "radio bursts, halos of 10^10 to 10^13 (FLIMFLAM)": (.55, .29)}
if __name__ == "__main__":
    P = L.sky(); M = L.draws(P, 200); zero = [np.zeros(len(p["ok"]), bool) for p in P]; o1 = {**L.BASE, "vote": True}; mc, ma = L.measure(P, L.CL, M, match=False), L.measure(P, L.CL, M, match=False, blue=zero); mc1, ma1 = L.measure(P, L.CL, M, o1, match=False), L.measure(P, L.CL, M, o1, match=False, blue=zero); R = {}; f3 = lambda v: "; ".join(f"{a:.1f} x/ {np.exp(b):.2f} ({c:.1f})" for a, b, c in v); say("star masses of ordinary matter the law needs, by class 10.6-10.9-11.2-11.7, then all three with one number; in brackets chi-square, 3 free (11 for all)")
    for ft in L.A0:
        for nm, m, c in (("all", ma, 0), ("red", mc, 0), ("blue", mc, 1), ("all, every host once", ma1, 0), ("red, every host once", mc1, 0), ("blue, every host once", mc1, 1)): v, lm = needs(m, c, ft); R[f"{ft} {nm}"] = v; say(f"{ft}, {nm}: {f3(v)}")
        for nm, m, c in (("all", ma, 0), ("blue", mc, 1)): say(f"    step 3, {ft}, {nm}: need with an outside field, by class and together: " + "; ".join(f"{e:g} a0: " + " ".join(f"{x[0]:.2f}" for x in needs(m, c, ft, e)[0]) for e in (0., .01, .02, .03)))
        rr = (50, 100, 160, 250); ix = [np.searchsorted(L.RR, r) for r in rr]
        for N in (1.15, 7.): g0 = L.law(N * 1e11, L.RR, ft)[ix]; a = L.A0[ft] / L.KU; one = lambda e: L.law((L.G * N * 1e11 / L.RR[ix] ** 2 + e * e / (1 + e) * a) * L.RR[ix] ** 2 / L.G, L.RR[ix], ft) - e * a; say(f"    pull left, {ft}, {N:g} star masses round 1e11, at 50 100 160 250 kpc, mean over the sphere (the usual one-line formula, which overstates): " + "; ".join(f"{e:g} a0 " + " ".join(f"{x:.3f} ({y:.2f})" for x, y in zip(pull(N * 1e11, ft, e)[ix] / g0, one(e) / g0)) for e in (.01, .02, .03)))
    import wfi1_lib as A; Z = K.load(); H = np.zeros((3, 5))
    for p in Z:
        T = p["T"]; n = np.bincount(p["I"][p["R"] < 300], minlength=len(p["lm"])); b = np.searchsorted(L.CL, p["lm"], "right") - 1
        for i in range(3): u = np.flatnonzero(p["ok"] & p["cen"] & (b == i)); Mi = A.nfw(np.full(len(u), 300.), T["Mv"][u], T["Rv"][u], T["Vm"][u]); ms = 10. ** p["lm"][u]; w = n[u]; H[i] += [T["Mv"][u].mean() / ms.mean() / 9, Mi.mean() / ms.mean() / 9, np.average(T["Mv"][u], weights=w) / np.average(ms, weights=w) / 9, np.average(Mi, weights=w) / np.average(ms, weights=w) / 9, np.log10(T["Mv"][u]).mean() / 9]
    cs = ma["cs"][0, :, :4].sum(1) / .804; f1 = lambda v: " ".join(f"{x:.1f}" for x in v); S = FB * H[:, :4]; say(f"full cosmic share of ordinary matter in simulated halos of the same star mass, star masses by class: hosts counted once, whole halo {f1(S[:, 0])}, inside 300 kpc {f1(S[:, 1])}; hosts weighted by their companions, whole halo {f1(S[:, 2])}, inside 300 kpc {f1(S[:, 3])}; mean log halo mass " + " ".join(f"{x:.2f}" for x in H[:, 4]) + "; companions' stars on the sky " + " ".join(f"{x:.2f}" for x in cs)); R["share"] = S.tolist(); R["cs"] = cs.tolist()
    for ft in L.A0:
        for nm, whole, ins in (("all", 2, 3), ("all, every host once", 0, 1)):
            v = R[f"{ft} {nm}"]; n, e = v[3][0], v[3][0] * v[3][1]; gw, gi = np.exp(np.log(S[:, whole]).mean()), np.exp(np.log(S[:, ins]).mean()); c = cs.mean(); g = n - 1 - c; say(f"BUDGET {ft}, {nm}: need {n:.1f} +- {e:.1f}; less two errors {n - 2 * e:.1f}; full share, mean of classes: whole halo {gw:.1f}, inside 300 kpc {gi:.1f}: {'NOT IN THE BUDGET' if n - 2 * e > gw else 'in the budget'}; gas needed {g:.1f} +- {e:.1f}; the needed ordinary matter is {n / gi:.2f} of the full share inside 300 kpc"); q = {}
            for k, (f, s) in GAS.items(): q[k] = [(g - f * gi) / np.hypot(e, s * gi), (g - f * gw) / np.hypot(e, s * gw)]; say(f"    {k}: gas inside 300 kpc at most {f * gi:.1f} +- {s * gi:.1f} star masses, short by {q[k][0]:+.1f} errors; whole halo's gas {f * gw:.1f} +- {s * gw:.1f}, {q[k][1]:+.1f}")
            for k, (f, s) in {"hot gas seen in X-rays inside 250 kpc 0.91 +- 0.30 (0.3 solar, HGR1) with cool gas 0.6 +- 0.4": (1.5, .5), "the most hot gas the light allows, 1.48 (0.3 solar), with cool gas": (2.1, .4), "the most at a tenth solar, 2.37, with cool gas": (3., .4)}.items(): q[k] = [(g - f) / np.hypot(e, s)]; say(f"    {k}: {f:.1f}, short by {q[k][0]:+.1f} errors")
            R[f"{ft} {nm} budget"] = dict(need=n, err=e, whole=gw, inside=gi, gas=g, z=q)
    json.dump(R, open("wfi6_need.json", "w"), indent=0, default=float); open("wfi6_need.out", "w").write("\n".join(out) + "\n")
