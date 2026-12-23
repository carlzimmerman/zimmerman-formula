#!/usr/bin/env python3
"""Section 5: is the made sky good enough? Shares passing, satellites, ALL galaxies against ordinary halos with no rule. -> b3_sec5.out / .json (ENV3B_MUTATE=1: satellites without a host, exit 1 when it fails, as it must)"""
import json
from b3_made import *
RNG = {"0.05 to 0.4": np.arange(2, 8), "0.4 to 1.1": np.arange(8, 12), "1.1 to 2.6": np.arange(12, 15)}
class Sky:
    """own stack; d(set) (4,15) for ALL and the list, shape noise, leave-one-patch-out copies"""
    def __init__(s, tag=""):
        z = [np.load(os.path.join(W, f"sky{tag}_{i}.npz")) for i in (0, 1)]; o = sum(q["out"] for q in z); s.n = sum(q["n"] for q in z); s.o = np.stack([o.sum(1), o[:, 1]]); f = lambda a: a[..., 0, :] / a[..., 2, :] / (1 + a[..., 4, :] / a[..., 2, :])
        t = s.o.sum(2); s.d = f(t); s.x = t[:, :, 1] / t[:, :, 2]; s.e = np.sqrt(t[:, :, 3]) / t[:, :, 2]; s.jk = np.array([f(t - s.o[:, :, p]) for p in range(52)])
def published(stem="Fig-3_Lensing-rotation-curves"):
    a = np.array([np.loadtxt(os.path.join(LRD, "brouwer2021_rar", f"{stem}_Massbin-{i}.txt")) for i in (1, 2, 3, 4)]); return a[:, :, 1] / a[:, :, 4], a[:, :, 3] / a[:, :, 4]
def model(T, w, A=1., own=(0, 1, 2), env=(3, 4, 5)): return (T[:, :, list(own)].sum(2) + A * T[:, :, list(env)].sum(2)) / w[..., None]      # T (set, bin, comp, ring)
def reps(T, w): t, v = T.sum(0), w.sum(0); return [(t - T[c], v - w[c]) for c in range(len(T))]
def amp(d, m, e, r): return (d[:, r] * m[:, r] / e[:, r] ** 2).sum() / (m[:, r] ** 2 / e[:, r] ** 2).sum()
def fitA(d, T, w, e, r=np.arange(8, 15)): o = model(T, w, 0.)[0]; v = model(T, w, 1.)[0] - o; return amp(d - o, v, e, r)
jse = lambda x: np.sqrt((len(x) - 1) / len(x) * ((np.asarray(x) - np.mean(x, 0)) ** 2).sum(0))
if __name__ == "__main__":
    P = Out("b3_sec5" + ("_MUTATED" if MUT else "")); S = Sky(); M = Made(); T, w, sa = M.sums(); J = {}
    if not MUT: np.savez(os.path.join(W, "sums.npz"), T=T, w=w, sa=sa)
    p, pe = published(); g = slice(3, 15); lv = [(p[b, g] * S.d[1, b, g] / pe[b, g] ** 2).sum() / (S.d[1, b, g] ** 2 / pe[b, g] ** 2).sum() for b in range(4)]; P(f"own stack, lenses {S.n.sum((1,2)).tolist()}, in the list {S.n[:,1].sum(1).tolist()}; published over own for the list, by bin: {fm(lv,3)}; cross shape chi2 {((S.x/S.e)**2)[:, :, 2:].sum((1,2)).round(1).tolist()} on 52")
    sh = np.array([np.average(M.iso[M.b == b], weights=M.wA[M.b == b]) for b in range(4)]); raw = np.array([M.iso[M.b == b].mean() for b in range(4)]); real = M.C["share"]; c1 = bool((abs(sh - real) < .05).all()); P(f"\n1. share passing the rule, made {fm(sh,3)} (not weighted to the real redshifts {fm(raw,3)}), real {fm(real,3)} -> {'HOLDS' if c1 else 'FAILS'}")
    f = [sa[:, k, :, 0].sum() / w[:, k].sum() for k in (1, 0)]; fn = [np.average(M.sat, weights=x) for x in (M.wL, M.wA)]; fb = [sa[:, k, :, 0].sum(0) / w[:, k].sum(0) for k in (1, 0)]; c2 = abs(f[0] - .223) < .05 and abs(f[1] - .313) < .05; P(f"2. satellites: list {f[0]:.3f} (0.223), all {f[1]:.3f} (0.313) -> {'HOLDS' if c2 else 'FAILS'}   by number {fm(fn,3)}; by bin, list {fm(fb[0],3)}, all {fm(fb[1],3)}")
    Tt, wt = T.sum(0), w.sum(0); m = model(Tt, wt); d, e = S.d[0], S.e[0]; rp = reps(T, w)
    def ratios(A=None):
        """A None: 1; otherwise a function (d, T, w) -> A, fitted again in every copy"""
        o = {}
        for n, r in RNG.items():
            h = lambda dd, t, v: amp(dd, model(t, v, 1. if A is None else A(dd, t, v))[0], e, r); o[n] = (h(d, Tt, wt), np.hypot(jse([h(x[0], Tt, wt) for x in S.jk]), jse([h(d, *q) for q in rp])), jse([h(d, *q) for q in rp]))
        return o
    R = ratios(); two = ("0.4 to 1.1", "1.1 to 2.6"); P("3. ALL galaxies, sky over made sky:", "; ".join(f"{n} Mpc {a:.3f} +- {s:.3f} (made sky's part {c:.3f})" for n, (a, s, c) in R.items())); good = lambda q: all(.85 <= q[n][0] <= 1.15 for n in two); c3 = good(R)
    F = lambda dd, t, v: fitA(dd, t, v, e); A = F(d, Tt, wt); eA = np.hypot(jse([F(x[0], Tt, wt) for x in S.jk]), jse([F(d, *q) for q in rp])); RA = ratios(F); P(f"   one factor on the surroundings, from ALL at 0.4 to 2.6 Mpc: A = {A:.3f} +- {eA:.3f}; then " + "; ".join(f"{n} Mpc {a:.3f} +- {s:.3f}" for n, (a, s, c) in RA.items()))
    word = "NOT GOOD ENOUGH" if not (c1 and c2) else "GOOD" if c3 else "GOOD AFTER ONE NUMBER" if good(RA) and .6 <= A <= 1.4 else "NOT GOOD ENOUGH"; P(f"\nSECTION 5: {word}\n")
    for b in range(4): P(f"bin {b+1} ALL, rings {fm(RR[2:])}\n  sky      {fm(d[b,2:])}\n  error    {fm(e[b,2:])}\n  made     {fm(m[0,b,2:])}\n   own     {fm(model(Tt,wt,0.)[0,b,2:])}\n   other   {fm(Tt[0,b,3,2:]/wt[0,b])}\n   host    {fm(Tt[0,b,4,2:]/wt[0,b])}\n   outside {fm(Tt[0,b,5,2:]/wt[0,b])}")
    for n, env, own in (("matter outside halos left out", (3, 4), (0, 1, 2)), ("concentration x 0.8", (5, 8), (0, 6, 7)), ("concentration x 1.2", (5, 11), (0, 9, 10))):
        q = model(Tt, wt, 1., own, env)[0]; o = model(Tt, wt, 0., own, env)[0]; a = amp(d - o, q - o, e, np.arange(8, 15)); P(f"row, {n}: " + "; ".join(f"{k} {amp(d, q, e, r):.3f}" for k, r in RNG.items()) + f"; its own A would be {a:.3f}, then " + " ".join(f"{amp(d, o + a * (q - o), e, r):.3f}" for r in RNG.values()))
    if os.path.exists(os.path.join(W, "sky_rand_1.npz")) and not MUT: Z = Sky("_rand"); zd = d - Z.d[0]; P(f"row, random points taken off the sky (information): random signal " + "; ".join(f"{k} {np.average(Z.d[0][:, r], weights=1/Z.e[0][:, r]**2):+.3f}" for k, r in RNG.items()) + "; ratios " + " ".join(f"{amp(zd, m[0], e, r):.3f}" for r in RNG.values()) + f"; A {F(zd, Tt, wt):.3f}")
    json.dump(dict(word=word, c1=c1, c2=bool(c2), share=sh.tolist(), sat=[float(x) for x in f], ratios={k: [float(x) for x in v] for k, v in R.items()}, A=float(A), eA=float(eA), ratiosA={k: [float(x) for x in v] for k, v in RA.items()}), open(os.path.join(HERE, P.n + ".json"), "w"), indent=1); P.save(); sys.exit(0 if word != "NOT GOOD ENOUGH" else 1)
