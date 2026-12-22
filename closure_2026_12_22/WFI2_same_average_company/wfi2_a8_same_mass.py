"""WFI2 addendum A8 (post hoc, information only): speeds of companions at equal star mass, sky against what fell in and against the law. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing."""
import json, os, multiprocessing as mp
import numpy as np, wfi2_lib as L, wfi2_a4 as A
from scipy.stats import chi2 as CH
NB, nb, SM = L.NB, A.nb, L.SM; NS = (1.15, 1.6, 2., 2.5, 3., 4., 5.5, 7., 9.); ANN = np.array([30, 60, 100, 150, 250, 500.]); MS = np.linspace(0, .97, 6)
def sig(PS, sets, mu, key="b", drop=None):
    """ln speed (classes x sets) and ln net company; sets: list of boolean lists, one per part"""
    o, k_ = [], []
    for S in sets:
        H = np.zeros((NB, nb)); K = np.zeros((2, NB))
        for i, (P, c, m) in enumerate(zip(PS, S, mu)):
            u = c & (P["ib"] >= 0); K += [np.bincount(P["ib"][u], (m * P["Ka"])[u], NB), np.bincount(P["ib"][u], m[u], NB)]; k = u[P["I"]]
            if drop is not None: k &= drop[i]
            H += np.bincount(P["ib"][P["I"][k]] * nb + P[key][k], (P["w"] * m[P["I"]])[k], NB * nb).reshape(NB, nb)
        o.append(np.log([L.fith(h, A.W0)[0] for h in H])); k_.append(np.log(K[0] / K[1]))
    return np.array(o), np.array(k_)
def pois(PS, seed): g = np.random.default_rng(seed); return [g.poisson(1., P["N"]).astype(float) for P in PS]
def sky(z):
    s, ii = z; P = A.SKY[("main", s)]; al = np.ones(P["N"], bool); return [sig([P], [[al], [~P["blue"]], [P["blue"]]], [np.ones(P["N"])] if i < 0 else pois([P], [92, i])) for i in ii]
def lawbins(s, foot, N):
    MK, sc = L.cached("mock", L.mock); PS = A.SIM[("main", s)]
    for P, T in zip(PS, MK):
        I = T["I"]; lm, lmj = L.remap(T["lms"], sc[s]), L.remap(T["lmjs"], sc[s]); new = np.full(len(lm), -1); new[P["host"]] = np.arange(P["N"]); k = np.flatnonzero((lmj > L.LC[s]) & (new[I] >= 0) & (T["R"] > 30) & (T["R"] < 300)); h = I[k]; assert np.array_equal(new[h], P["I"]); P["Rk"] = T["R"][k]
        if foot is None: continue
        ms = 10. ** lm; sm = T["same"]; cs = np.bincount(I[sm], 10. ** lmj[sm], minlength=len(lm)); r = np.maximum(T["r3"][k], 30.); Mh = L.A.nfw(r, T["Mv"][h], T["Rv"][h], T["Vm"][h]) + ms[h]; f = np.sqrt(L.A.lawmass(r, N * ms[h] + cs[h] * np.minimum(r / T["Rv"][h], 1.), L.A.A0K[foot]) / Mh); dv = np.where(sm[k], T["dzh"][k] + T["vr"][k] * f, T["dv"][k]); P["bl"] = np.clip(np.searchsorted(A.E, np.abs(dv), "right") - 1, 0, nb - 1); P["w"] = np.where(np.abs(dv) >= 1500, 0., 1.)
def sim(z):
    s, kind = z[:2]; PS = A.SIM[("main", s)]; one = [np.ones(P["N"]) for P in PS]; col = lambda m, d: [A.colours(P, m, 0., 0., 1000 * d + i, A.SH[("main", s)]) for i, P in enumerate(PS)]; al = [np.ones(P["N"], bool) for P in PS]; cut = lambda B: [[~b for b in B], B]
    if kind == "what fell in": return [sig(PS, [al] + sum([cut(col(m, d)) for m in MS], []), one) for d in range(3)]
    if kind == "redraw": return [sig(PS, [al] + sum([cut(col(m, 0)) for m in (0., MS[2], MS[3])], []), pois(PS, [93, i])) for i in z[2]]
    if kind == "mass":     # log mean halo mass blue less red, centrals, by class
        o = []; T = L.cached("mock", L.mock)[0]
        for m in MS: B = col(m, 0); f = lambda C: np.log10([np.concatenate([t["Mv"][P["host"]][c & P["cen"] & (P["ib"] == j)] for P, c, t in zip(PS, C, T)]).mean() for j in range(NB)]); o.append(f(B) - f([~b for b in B]))
        return np.array(o)
    if kind == "eaten":    # check: companions of red hosts removed by the sky's shares
        lawbins(s, None, 0); B = col(MS[2], 0); P0 = A.SKY[("main", s)]; g = np.random.default_rng(94); T = L.cached("data", L.data); sh = json.load(open("wfi2_a8_shares.json"))[s]; dr = []
        for P, b in zip(PS, B): a = np.clip(np.searchsorted(ANN, P["Rk"], "right") - 1, 0, 4); j = np.maximum(P["ib"][P["I"]], 0); p = np.minimum(np.exp(np.array(sh))[j, a], 1.); dr.append(~(~b)[P["I"]] | (g.random(len(a)) < p))
        return sig(PS, [al, [~b for b in B], B], one)[0], sig(PS, [al, [~b for b in B], B], one, drop=dr)[0]
    lawbins(s, kind, z[2]); r = [sig(PS, [al] + sum([cut(col(m, d)) for m in MS], []), one, key="bl")[0] for d in range(2)]
    for P in PS: P["w"] = np.ones(len(P["w"]))
    return np.mean(r, 0)
if __name__ == "__main__":
    os.chdir(L.HERE); out = []; say = lambda t: (print(t, flush=True), out.append(t)); import re
    t = open("wfi2_red_share.out").read(); json.dump({s: [[float(x) for x in re.search(rf"red class {j}, by annulus: ln sky / UniverseMachine ((?:[+-]\d+\.\d+ ?){{5}})", t.split(f"== {s}")[1]).group(1).split()] for j in (1, 2, 3)] for s in SM}, open("wfi2_a8_shares.json", "w"))
    with mp.get_context("spawn").Pool(5, A.init, (["main"],)) as p:
        D = p.map(sky, [(s, list(range(i, i + 25))) for s in SM for i in range(0, 200, 25)] + [(s, [-1]) for s in SM], 1); V = p.map(sim, [(s, "what fell in") for s in SM], 1); R = p.map(sim, [(s, "redraw", list(range(i, i + 10))) for s in SM for i in range(0, 40, 10)], 1); MQ = np.concatenate(p.map(sim, [(s, "mass") for s in SM], 1), 1); C = p.map(sim, [(s, "eaten") for s in SM], 1); JL = [(s, f, N) for f in L.FT for N in NS for s in SM]; LW = dict(zip(JL, p.map(sim, JL, 1)))
    cat = lambda x: np.concatenate(x, -1); d = [sum(D[8 * i:8 * i + 8], []) for i in range(3)]; Y, K = (cat([D[24 + i][0][w] for i in range(3)]) for w in (0, 1)); YD = np.array([cat([d[i][n][0] for i in range(3)]) for n in range(200)]); S, SK = (np.mean([cat([V[i][k][w] for i in range(3)]) for k in range(3)], 0) for w in (0, 1)); r = [sum(R[4 * i:4 * i + 4], []) for i in range(3)]; SD = np.array([cat([r[i][n][0] for i in range(3)]) for n in range(40)]); blk = np.repeat(range(3), 3)
    c0, c1 = (cat([C[i][w] for i in range(3)]) for w in (0, 1)); ck = 2 * (c0 - c1); say("check, companions of simulated red hosts removed by the sky's shares: pull at equal star mass moves by the factor, all " + " ".join(f"{np.exp(-x):.3f}" for x in ck[0]) + f", mean {np.exp(-ck[0].mean()):.3f}; red alone mean {np.exp(-ck[1].mean()):.3f}: " + ("PASS" if abs(np.exp(-ck[0].mean()) - 1) < .05 else "FAIL"))
    def cv(a, b, g=0): c = np.cov(a.T) + np.cov(b.T); n = len(c) // 9; B = np.tile(blk, n); return np.where(B[:, None] == B, c, 0.)      # the three samples are different sky; the simulation's shared hosts are neglected between samples
    def mean(y, c): w = np.linalg.solve(c, np.ones(len(y))); return w @ y / w.sum(), w.sum() ** -.5
    F = lambda m, e: f"{np.exp(2 * m):.2f} +- {2 * np.exp(2 * m) * e:.2f}"; Ca = cv(YD[:, 0], SD[:, 0]); y = Y[0] - S[0]; m, e = mean(y, Ca); f = np.exp(2 * m); z = 2 * m / (2 * e); wd = "THE PULL IS ORDINARY" if .9 <= f <= 1.1 and abs(z) < 3 else "GALAXIES PULL HARDER THAN WHAT FELL IN" if f > 1.1 and z >= 3 else "GALAXIES PULL LESS" if f < .9 and z <= -3 else "CANNOT TELL"
    say("equal star mass, all galaxies: ln speed sky less simulation " + " ".join(f"{x:+.3f}" for x in y) + " | errors " + " ".join(f"{x:.3f}" for x in np.sqrt(np.diag(Ca))) + f" | ln company sky less simulation " + " ".join(f"{x:+.2f}" for x in K[0] - SK[0])); say(f"f_all {F(m, e)}, {z:+.1f} errors from 1; by sample " + ", ".join(f"{s} {F(*mean(y[3 * i:3 * i + 3], Ca[3 * i:3 * i + 3, 3 * i:3 * i + 3]))}" for i, s in enumerate(SM)) + f"; scatter chi-square {(y - m) @ np.linalg.solve(Ca, y - m):.1f} for 8; WORD: {wd}")
    Yc = np.r_[Y[1], Y[2]]; Cc = cv(YD[:, 1:].reshape(200, 18), SD[:, 3:5].reshape(40, 18)); c = []
    for i, m_ in enumerate(MS):
        x = Yc - np.r_[S[1 + 2 * i], S[2 + 2 * i]]; a, b = mean(x[:9], Cc[:9, :9]), mean(x[9:], Cc[9:, 9:]); c.append(x @ np.linalg.solve(Cc, x)); say(f"link m {m_:.2f}: f red {F(*a)}, f blue {F(*b)}, chi-square {c[-1]:.1f} for 18 (chance {CH.sf(c[-1], 18):.3f}); halo mass blue / red {MQ[i].mean():+.2f} dex; ln company blue / red {(SK[2 + 2 * i] - SK[1 + 2 * i]).mean():+.2f}; sky {(K[2] - K[1]).mean():+.2f}")
    q = np.polyfit(MS, c, 3); u = np.linspace(0, .97, 500); cu = np.polyval(q, u); b = cu.argmin(); ok = u[cu < cu[b] + 1]; g = lambda v: np.interp(v, MS, MQ.mean(1)); h = lambda v: np.interp(v, MS, [(SK[2 + 2 * i] - SK[1 + 2 * i]).mean() for i in range(6)]); say(f"from speeds alone: m {u[b]:.2f} [{ok[0]:.2f}, {ok[-1]:.2f}], chi-square {cu[b]:.1f} for 17, halo mass blue / red {g(u[b]):+.2f} [{g(ok[-1]):+.2f}, {g(ok[0]):+.2f}] dex, light bending -0.351 +- 0.067; ln company ratio predicted {h(u[b]):+.2f} [{h(ok[-1]):+.2f}, {h(ok[0]):+.2f}], sky {(K[2] - K[1]).mean():+.2f}")
    for ft in L.FT:
        X = {N: cat([LW[(s, ft, N)] for s in SM]) for N in NS}
        def need(y, c, k): v = [((y - X[N][k]) @ np.linalg.solve(c, y - X[N][k])) for N in NS]; n = np.linspace(np.log(NS[0]), np.log(NS[-1]), 500); w = np.interp(n, np.log(NS), v); j = w.argmin(); o = np.exp(n[w < w[j] + 1]); return f"N {np.exp(n[j]):.1f} [{o[0]:.1f}, {o[-1]:.1f}], chi-square {w[j]:.1f} for 8"
        say(f"law on {ft}, equal star mass: all {need(Y[0], Ca, 0)}; red " + "; ".join(f"(m {MS[i]:.2f}) {need(Y[1], Cc[:9, :9], 1 + 2 * i)}" for i in (0, 2)) + "; blue " + "; ".join(f"(m {MS[i]:.2f}) {need(Y[2], Cc[9:, 9:], 2 + 2 * i)}" for i in (0, 2)))
    open("wfi2_a8_same_mass.out", "w").write("\n".join(out) + "\n")
