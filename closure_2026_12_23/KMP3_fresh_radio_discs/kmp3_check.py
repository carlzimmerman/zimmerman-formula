"""KMP3 step 2: reach and controls on the fresh discs, with their misses dealt again among discs of like distance. No real miss is set beside its own crowding.
python3 -B -W ignore kmp3_check.py reach|extra|motion|oldrows -> kmp3_check_<mode>.out"""
import sys; MODE = sys.argv[1]; from kmp3_lib import *; OUT.clear(); F = fresh(); rng = np.random.default_rng(dict(reach=21, extra=22, motion=23, oldrows=24)[MODE])
def line(k, v): v = np.array(v); say(f"   {k:34s} shift {v[:, 0].mean():+.3f} (scatter {v[:, 0].std():.4f}, error said {v[:, 2].mean():.4f}); slow share {v[:, 1].mean():+.3f} (scatter {v[:, 1].std():.4f}, said {v[:, 3].mean():.4f})" + (f"; slope as KMP1B {v[:, 4].mean():+.3f} (scatter {v[:, 4].std():.4f})" if v.shape[1] > 4 else ""))
if MODE == "reach":
    R = [prep(F[s], s, cut=1e9) for s in SETS]; C3 = [L.Slope(np.zeros(p.use.sum()), p.y[p.use], p.S[p.use], p.s[p.use], p.X[p.use], p.g[p.use], p.pos[p.use], boot=False) for p in R]; W = np.array([1 / (np.linalg.norm(c.v) ** 2) for c in C3]); W /= W.sum(); lo = [p.use & lone(p) for p in R]
    say("discs used " + str([int(p.use.sum()) for p in R]) + ", lone " + str([int(l.sum()) for l in lo]) + ", spread of log V " + str([round(float(np.median(p.s)), 4) for p in R]) + ", spread of y " + str([round(float(p.y[p.use].std()), 3) for p in R]))
    sl = lambda D: sum(w * c.q(np.clip(d, -3, 3)[p.use]) for w, c, d, p in zip(W, C3, D, R)); A = {k: [] for k in ("nothing", "all alike -0.075", "slow tail +0.10", "nothing, lone", "all alike -0.075, lone")}
    for _ in range(40):
        D = [deal(p, rng) for p in R]; q = [d - .075 * (p.S / p.s) * (p.y - p.y[p.use].mean()) for d, p in zip(D, R)]; t = []
        for d, p in zip(D, R): d = d.copy(); hit = rng.random(len(d)) < np.maximum(.1 * (p.y - p.y.min()), 0); d[hit] = rng.choice(d[d < -2], hit.sum()); t.append(d)
        for k, z, u in (("nothing", D, None), ("all alike -0.075", q, None), ("slow tail +0.10", t, None), ("nothing, lone", D, lo), ("all alike -0.075, lone", q, lo)): s = split(R, u, zs=z); A[k].append((s["q"], s["c"], s["eq"], s["ec"], sl(z)) if u is None else (s["q"], s["c"], s["eq"], s["ec"]))
    [line(k, v) for k, v in A.items()]
    for i, s_ in enumerate(SETS): line("nothing, set " + s_, [(lambda s: (s["q"], s["c"], s["eq"], s["ec"]))(split([R[i]], zs=[deal(R[i], rng)])) for _ in range(20)])
if MODE == "extra":
    for how, ex in (("W20", ("size",)), ("W20", ("shape", "size")), ("W50", ()), ("W50", ("shape", "size"))): R = [prep(F[s], s, how=how, cut=1e9, extra=ex) for s in SETS]; line(f"nothing, {how}, out: {' '.join(ex) or '-'}", [(lambda s: (s["q"], s["c"], s["eq"], s["ec"]))(split(R, zs=[deal(p, rng) for p in R])) for _ in range(12)])
if MODE == "oldrows":
    O = old()
    for how, ex in (("W20", ()), ("W20", ("size",)), ("W20", ("shape",)), ("W20", ("shape", "size")), ("W50", ("shape", "size"))): R = [prep(O[s], s, how=how, cut=1e9, extra=ex) for s in "FA"]; say(f"old discs, {how}, out: {' '.join(ex) or '-':12s} {show(split(R))}")
    R = [prep(O[s], s) for s in "FA"]; r = many(R); say("old discs, slope as KMP1B with W20: " + L.fmt(r[-1]))
if MODE == "motion":
    R = [prep(F[s], s, cut=1e9) for s in SETS]; A = {1.: [], 0.: []}
    for _ in range(14):
        D = [deal(p, rng) for p in R]; dv = [rng.normal(size=len(d)) for d in D]
        for amp in A:
            Q = []
            for p, d, g in zip(R, D, dv): x = p.d.copy(); v = amp * g * np.minimum(250 * np.sqrt(1 + p.n), 800); dl = 2 * np.log10(np.maximum(x.D + v / 70, 5) / x.D); true = p.ll + d * p.s; x["D"] = np.maximum(x.D + v / 70, 5); x["cz"] = x.cz + v; x["lms"] += dl; x["lmhi"] += dl; x["mb"], x["x"] = L.mbx(x.lms, x.lmhi); keep = ((x.mb >= 9) & (x.mb <= 11.5) & (x.D >= 20) & (x.D <= 120)).values; x = x[keep].reset_index(drop=True); lv = true[keep]; old_logv = L.logv; L.logv = lambda d_, t_, x_: lv; q = L.Prep(x, "F", FT["canonical"], BIG, cut=1e9); L.logv = old_logv; Q.append(q)
            s = split(Q, nb=50); A[amp].append((s["q"], s["c"], s["eq"], s["ec"]))
    line("law exact, places moved", A[1.]); line("law exact, nothing moved", A[0.])
open(HERE + f"/kmp3_check_{MODE}.out", "w").write("\n".join(OUT) + "\n")
