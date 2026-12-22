"""WFI1 addendum A1: can any link between colour and gathered mass let the extra mass follow what fell in? See ADDENDUM_A1.md.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, time, tempfile, warnings
import numpy as np
warnings.filterwarnings("ignore")
import wfi1_lib as L, wfi1 as M
from concurrent.futures import ProcessPoolExecutor
from scipy.stats import chi2
REC = [None] + [round(.1 * i, 1) for i in range(10)]; NS = (1.15, 1.5, 2., 2.5); WL = [("IN", "canonical", 0.)] + [("KIND", f, N) for f in M.FT for N in NS]
def redcomp(T, S, smp, o):
    s = L.SAMPLES[smp]; k = (np.abs(T["dv"]) < 1500) & (T["R"] > 30) & (T["R"] < o["rk"]) & T["redj"] & (T["lmj"] - T["lm"][T["I"]] > -.7) & (T["lmj"] > (s["lc"] if T["kind"] == "data" else s["lcm"])); return np.bincount(T["I"][k], minlength=len(T["lm"])) > 0
def prep(T, smp, info, rec, worlds):
    """everything one sample needs, so that redrawn hosts cost only a histogram"""
    o = dict(L.BASE); col = None if rec is None or T["kind"] == "data" else L.label(T, rec); P = dict(n=len(T["lm"]), b=[]); s = L.SAMPLES[smp]
    A = L.select(T, smp, dict(o, kmin=0), share=info[0]["share"], colour=col); k = (np.abs(T["dv"]) < 1500) & (T["lmj"] > (s["lc"] if T["kind"] == "data" else s["lcm"])) & (T["R"] > 700); f = np.bincount(T["I"][k], minlength=P["n"]) * (500 ** 2 - 900) / (1000 ** 2 - 700 ** 2)
    rc = redcomp(T, A, smp, o); P["all"] = [(np.flatnonzero(A["ok"] & (A["blue"] == c)), (A["K"] - f)[A["ok"] & (A["blue"] == c)]) for c in (True, False)]; h = np.flatnonzero(A["ok"] & A["blue"] & (A["K"] >= 1)); P["rc"] = (h, rc[h].astype(float))
    for j, (cl, kb) in enumerate((cl, kb) for cl in (False, True) for kb in M.KB):
        S = L.select(T, smp, dict(o, clean=cl, kmin=kb[0], kmax=kb[1]), share=info[0]["share"], colour=col); q = S["q"]; I = T["I"][q]; ce = L.cells(S); D = [np.abs((T["dv"] if w is None else L.world(T, S, *w))[q]) for w in worlds]; P["b"].append(dict(I=I, D=D, ce=ce, m=[S["big"] & (S["blue"] == c) for c in (True, False)], bl=S["blue"][I], t=info[j]["t"]))
    return P
def numbers(PS, mult, iw):
    """2 numbers of company + 6 ln ratios for one sample; PS = list of lines of sight, one mult for all of them"""
    c = [sum((mult[h] * v).sum() for h, v in (P["all"][j] for P in PS)) / sum(mult[P["all"][j][0]].sum() for P in PS) for j in (0, 1)]; out = [np.log(max(c[0], 1e-3) / c[1]), sum((mult[P["rc"][0]] * P["rc"][1]).sum() for P in PS) / sum(mult[P["rc"][0]].sum() for P in PS)]
    for j in range(6):
        r = []
        for c in (0, 1):
            n = sum(np.bincount(P["b"][j]["ce"][P["b"][j]["m"][c]], mult[P["b"][j]["m"][c]], minlength=L.NK * L.NM) for P in PS); w = np.divide(PS[0]["b"][j]["t"], n, out=np.zeros(len(n)), where=n > 0); d, ww = [], []
            for P in PS: b = P["b"][j]; k = b["bl"] == (c == 0); d.append(b["D"][iw][k]); ww.append((w[b["ce"]] * mult)[b["I"][k]])
            r.append(L.fit(np.concatenate(d), np.concatenate(ww), 1500.)[0])
        out.append(np.log(r[0] / r[1]))
    return np.array(out)
def simjob(a):
    smp, rec, info, nb, seed, tw = a; MK = M.load(M.CACHE); PS = [prep(T, smp, info, rec, WL) for T in MK]; one = np.ones(PS[0]["n"]); V = np.array([numbers(PS, one, i) for i in range(len(WL))]); rng = np.random.default_rng(seed); n = PS[0]["n"]; B = {}
    for i in (0, 2): B[i] = np.zeros((nb, 8))
    for b in range(nb):
        m = np.bincount(rng.integers(0, n, n), minlength=n).astype(float)
        for i in B: B[i][b] = numbers(PS, m, i)
    T = {}
    if tw:
        for i in (0, 2):
            T[i] = []
            for it in range(20):
                P = PS[it % 3]; m = np.zeros(n)
                for c in (0, 1): h = P["all"][c][0]; m += np.bincount(rng.choice(h, tw[c]), minlength=n)
                T[i].append(numbers([P], m, i))
    return V, {i: np.cov(B[i].T) for i in B}, T
def datjob(a):
    smp, info, nb, seed = a; D = M.load(M.CD); P = prep(D, smp, info, None, [None]); rng = np.random.default_rng(seed); n = P["n"]; h = np.r_[P["all"][0][0], P["all"][1][0]]; B = []
    for _ in range(nb): B.append(numbers([P], np.bincount(h[rng.integers(0, len(h), len(h))], minlength=n).astype(float), 0))
    return numbers([P], np.ones(n), 0), np.cov(np.array(B).T), (len(P["all"][0][0]), len(P["all"][1][0]))
def chis(v, Cd, sim):
    """chi-square of every world: v = 16 numbers, near then far"""
    out = {}
    for rec in REC:
        for i, w in enumerate(WL):
            x = 0.
            for j, s in enumerate(M.SM): V, C, _ = sim[(s, rec)]; d = v[j] - V[i]; x += d @ np.linalg.solve(Cd[j] + C[0 if i == 0 else 2], d)
            out[(rec, i)] = x
    return out
def best(ch, ft):
    a = min((ch[(r, 0)], r) for r in REC if (r, 0) in ch); ix = [i for i, w in enumerate(WL) if w[0] == "KIND" and w[1] == ft]; b = min(((ch[(r, i)], r, WL[i][2]) for r in REC for i in ix), key=lambda q: q[0]); return a, b, chi2.sf(a[0], 15), chi2.sf(b[0], 14)
if __name__ == "__main__":
    t0 = time.time(); say = lambda *a: print(*a, flush=True); D = M.load(M.CD); info = {}
    for s in M.SM:
        base = M.info_of(D, s, (1, 1), dict(L.BASE))["share"]; info[s] = []
        for cl in (False, True):
            for k in M.KB: q = M.info_of(D, s, k, dict(L.BASE, clean=cl)); q["share"] = base; info[s].append(q)
    del D
    with ProcessPoolExecutor(M.W8) as ex:
        fd = [ex.submit(datjob, (s, info[s], 300, 7 + i)) for i, s in enumerate(M.SM)]; dat = [f.result() for f in fd]
        fs = {(s, r): ex.submit(simjob, (s, r, info[s], 40, 100 + i, dat[j][2] if r == .6 else None)) for j, s in enumerate(M.SM) for i, r in enumerate(REC)}; sim = {k: f.result() for k, f in fs.items()}
    Cd = [d[1] for d in dat]; good = {0: 0, 2: 0}; dl = {0: [], 2: []}
    for i in (0, 2):
        for it in range(20): a, b, _, _ = best(chis([sim[(s, .6)][2][i][it] for s in M.SM], Cd, sim), "canonical"); d = a[0] - b[0]; dl[i].append(d); good[i] += (d < 0) == (i == 0)
    say(f"check, 20 made-up skies each (canonical): truth what fell in, right {good[0]} of 20, chi-square difference {np.mean(dl[0]):+.1f} +- {np.std(dl[0]):.1f}; truth law N 1.5, right {good[2]} of 20, {np.mean(dl[2]):+.1f} +- {np.std(dl[2]):.1f}"); weak = min(good.values()) < 16; say("TOO WEAK" if weak else "strong enough")
    v = [d[0] for d in dat]; nm = ["ln company ratio", "share with red comp."] + [f"{'clean ' if c else ''}K {k[0]}-{k[1]}" for c in (0, 1) for k in M.KB]; say("\nthe 16 numbers (last twelve as width ratios): sky +- error | IN own colours, .5, .6 | KIND canonical N 1.15 own colours, .5, .6")
    for j, s in enumerate(M.SM):
        for q in range(8): f = np.exp if q != 1 else (lambda x: x); say(f"  {s:4s} {nm[q]:22s} {f(v[j][q]):.3f} +- {(f(v[j][q]) if q != 1 else 1) * Cd[j][q, q] ** .5:.3f} | " + " ".join(f"{f(sim[(s, r)][0][0][q]):.3f}" for r in (None, .5, .6)) + " | " + " ".join(f"{f(sim[(s, r)][0][1][q]):.3f}" for r in (None, .5, .6)))
    ch = chis(v, Cd, sim); say("\nchi-square for 16 numbers by colour recipe: IN | KIND canonical N 1.15 1.5 2.0 2.5 | KIND alt")
    for r in REC: say(f"  {'own' if r is None else r}: {ch[(r, 0)]:.1f} | " + " ".join(f"{ch[(r, i)]:.1f}" for i in range(1, 5)) + " | " + " ".join(f"{ch[(r, i)]:.1f}" for i in range(5, 9)))
    res = {}
    for ft in M.FT:
        a, b, pa, pb = best(ch, ft); wi, wk = pa, pb; w = "ONLY THE KIND FITS" if wk > .05 and wi < .01 else "ONLY WHAT FELL IN FITS" if wi > .05 and wk < .01 else "BOTH FIT" if min(wi, wk) > .05 else "NEITHER FITS" if max(wi, wk) < .01 else "NOT SETTLED"
        say(f"{ft}: best IN {a[0]:.1f} at {a[1]} (chance {pa:.3f}); best KIND {b[0]:.1f} at {b[1]}, N {b[2]} (chance {pb:.3f}); difference {a[0] - b[0]:+.1f} -> {w}" + (" (TOO WEAK)" if weak else "") + (" clear preference" if abs(a[0] - b[0]) > 9 else "")); res[ft] = dict(word=w, best_in=a, best_kind=b, p_in=pa, p_kind=pb)
    json.dump(dict(res=res, weak=bool(weak), good=good, sky=[x.tolist() for x in v], err=[np.sqrt(np.diag(c)).tolist() for c in Cd], chi={f"{r}|{i}": x for (r, i), x in ch.items()}), open("wfi1_a1.json", "w"), indent=1, default=float); say(f"({time.time() - t0:.0f} s)")
