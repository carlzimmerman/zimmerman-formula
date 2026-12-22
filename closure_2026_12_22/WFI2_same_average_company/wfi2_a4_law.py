"""WFI2, after A4, information only: the same 18 numbers, errors and lines for worlds in which companions of blue hosts feel the law (fed by N star masses) and red hosts keep the simulated halo. Places are the simulation's: the law does not predict them. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled."""
import os, multiprocessing as mp
import numpy as np, wfi2_lib as L, wfi2_a4 as A
from scipy.stats import chi2 as CH
NS = (1.15, 1.6, 2., 2.5, 3., 4., 5.5)
def init(foot, N):
    A.init(["main"]); MK, sc = L.cached("mock", L.mock); FN = (foot, N)
def job(z):
    s, foot, N, a = z; MK, sc = L.cached("mock", L.mock) if "MK_" not in globals() else globals()["MK_"]; globals()["MK_"] = (MK, sc); PS = A.SIM[("main", s)]; old = [P["b"] for P in PS]
    for P, T in zip(PS, MK):
        I = T["I"]; lm, lmj = L.remap(T["lms"], sc[s]), L.remap(T["lmjs"], sc[s]); new = np.full(len(lm), -1); new[P["host"]] = np.arange(P["N"]); k = np.flatnonzero((lmj > L.LC[s]) & (new[I] >= 0) & (T["R"] > 30) & (T["R"] < 300)); h = I[k]; ms = 10. ** lm; sm = T["same"]; cs = np.bincount(I[sm], 10. ** lmj[sm], minlength=len(lm)); r = np.maximum(T["r3"][k], 30.); Mh = L.A.nfw(r, T["Mv"][h], T["Rv"][h], T["Vm"][h]) + ms[h]; f = np.sqrt(L.A.lawmass(r, N * ms[h] + cs[h] * np.minimum(r / T["Rv"][h], 1.), L.A.A0K[foot]) / Mh); dv = np.where(sm[k], T["dzh"][k] + T["vr"][k] * f, T["dv"][k]); assert np.array_equal(new[h], P["I"]); P["bl"] = np.clip(np.searchsorted(A.E, np.abs(dv), "right") - 1, 0, A.nb - 1); P["b0"] = P["b"]; P["bad"] = np.abs(dv) >= 1500
    q, v = [], []
    for m in A.ms_(a, 0.):
        for d in range(3):
            bl = [A.colours(P, m, a, 0., 1000 * d + i, A.SH[("main", s)]) for i, P in enumerate(PS)]
            for P, b in zip(PS, bl): x = b[P["I"]]; P["b"] = np.where(x, P["bl"], P["b0"]); P["w"] = np.where(x & P["bad"], 0., 1.)
            r = A.meas(PS, bl, [np.ones(P["N"]) for P in PS], A.KS[("main", s)]); v.append(r[0]); q.append(r[1])
    for P, b in zip(PS, old): P["b"] = b; P["w"] = np.ones(len(b))
    q, v = np.array(q), np.array(v); return np.array([np.polyfit(q[:, i % 3], v[:, i], 2) for i in range(6)])
if __name__ == "__main__":
    os.chdir(L.HERE); out = []; say = lambda t: (print(t, flush=True), out.append(t)); SC = np.load(os.path.join(L.CACHE, "wfi2_a4_sc.npy"))
    with mp.get_context("spawn").Pool(5, A.init, (["main"],)) as p:
        J = [(s, f, N, a) for a in (0., .3) for f in L.FT for N in NS for s in L.SM]; F = dict(zip(J, p.map(job, J, 1))); Z = p.map(A.j_sky, [(("main", s), list(range(i, i + 30))) for s in L.SM for i in range(0, 300, 30)], 1); O = p.map(A.j_sky, [(("main", s), [-1]) for s in L.SM], 1)
    bs = [sum(Z[10 * j:10 * j + 10], []) for j in range(3)]; bt = [([bs[j][i][0] for j in range(3)], [bs[j][i][1] for j in range(3)]) for i in range(300)]; v, q = [o[0][0] for o in O], [o[0][1] for o in O]
    for a in (0., .3):
        for f in L.FT:
            c = []
            for N in NS: l = [F[(s, f, N, a)] for s in L.SM]; Cv = A.cov(bt, l) + SC[0 if a < .2 else 1]; c.append((A.chi(v, q, l, Cv), A.chi(v, q, l, Cv, slice(0, 9)), A.chi(v, q, l, Cv, slice(9, 18))))
            c = np.array(c); i = c[:, 0].argmin(); say(f"late-halo link {a}, law on {f}, N " + " ".join(map(str, NS)) + ": both " + " ".join(f"{x:.1f}" for x in c[:, 0]) + " | speeds " + " ".join(f"{x:.1f}" for x in c[:, 1]) + f" | places {c[i, 2]:.1f}; best N {NS[i]}: {c[i, 0]:.1f} for 17, chance {CH.sf(c[i, 0], 17):.3f}")
    open("wfi2_a4_law.out", "w").write("\n".join(out) + "\n")
