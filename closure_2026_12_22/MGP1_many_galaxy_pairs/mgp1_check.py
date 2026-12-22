"""MGP1 section 7 (a) to (d). No real speed is read. python3 -B mgp1_check.py"""
from mgp1_lib import *
if __name__ == "__main__":
    L, bad = [], 0
    def ck(ok, s):
        global bad; bad += not ok; L.append(("PASS " if ok else "FAIL ") + s); print(L[-1], flush=True)
    T = truepairs(); M = np.array([3e12]); P = lambda r, v: dict(r=np.array([r]), v=np.array([v]), l1=np.array([10.8]), l2=np.array([10.8]), M1=M, M2=M * 1e-9 + 1, Rv1=np.array([1e-3]), Rv2=np.array([1e-3])); mt = pull(np.array([400.]), P([400., 0, 0], [0, 0, 0]), False, 0, "canonical", None, (np.zeros(1), np.full(1, 1.3 * 10 ** 10.8), np.zeros(1), np.zeros(1)))[0]
    for e in (0., .8):
        a = 500.; rp = a * (1 + e); vp = math.sqrt(G * mt * (1 - e) / (1 + e) / a); per = 2 * math.pi * math.sqrt(a ** 3 / G / mt) / GYR; T0 = P([rp, 0, 0], [0, vp, 0]); q = run(T0, per, lam=0., dt=.0005, eps=0.); ck(np.abs(q["r"][0] - T0["r"][0]).max() / a < 1e-3, f"(a) Kepler e {e}: after one round {per:.3f} Gyr off by {np.abs(q['r'][0]-T0['r'][0]).max()/a:.1e} of the size")
    q = run(run(T, TS), TS, back=True); d = np.sqrt((T["r"] ** 2).sum(1)); x = np.sqrt(((q["r"] - T["r"]) ** 2).sum(1)) / d; ck(np.quantile(x, .99) < 1e-3, f"(a) forward and back: 99 per cent return to {np.quantile(x,.99):.1e} of their distance, median {np.median(x):.0e}")
    A = run(T, TS); B = run(T, TS, mu=1e6); ck(np.abs(A["r"] - B["r"]).max() < 1e-6, "(b) an endlessly stiff clock changes nothing")
    S = sim(); s0, f0 = widths(S); rng = np.random.default_rng(3); got = []; sg = s0[0]; r = np.digitize(S["R"], RG[1:-1])
    for k in range(60):
        i = rng.integers(0, len(S["R"]), 1593); X = {k_: S[k_][i] for k_ in ("R", "l1", "l2")}; V = scale(X["l1"], X["l2"]) / V0; rr = r[i]; dv = np.where(rng.random(1593) < f0[0][rr], rng.uniform(-1e3, 1e3, 1593), 0); g = rng.normal(0, 1, 1593) * sg[rr] * V
        g = np.where(np.abs(g) < 1000, g, 0); X.update(dv=np.where(dv == 0, g, dv), W=1000.); a, _ = widths(X, nb=40, seed=k); got.append((a[0] / sg, np.abs(a[0] - sg) < a[1:].std(0)))
    m, c = np.mean([x[0] for x in got], 0), np.mean([x[1] for x in got]); ck(np.abs(m - 1).max() < .03 and .60 <= c <= .76, f"(c) planted widths back at {m.round(3).tolist()}, errors cover {c:.2f}")
    snap, _ = widths(project(T)); fw, _ = widths(project(A)); bk, _ = widths(project(run(T, TS, back=True))); x = fw[0] / snap[0]; ck(np.abs(x - 1).max() < .15, f"(d) run without push, forward: s after / before {x.round(3).tolist()} (backward {(bk[0]/snap[0]).round(3).tolist()}); s before {snap[0].round(0).tolist()}, whole simulated selection {s0[0].round(0).tolist()}")
    L.append("ALL PASS" if not bad else f"{bad} FAIL"); print(L[-1]); open(f"{HERE}/mgp1_check.out", "w").write("\n".join(L) + "\n"); sys.exit(bad > 0)
