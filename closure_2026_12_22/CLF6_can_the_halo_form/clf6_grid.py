"""CLF6 stage 2: the graded grid (sections 5 and 6, ADDENDUM_A1 and A2). One file per run outside git, so nothing is lost if a job stops; finished runs are skipped.
nice -n 10 python3 -B clf6_grid.py list | growth k n | run k n      (part k of n; at most 4 parts side by side)"""
from clf6_lib import *
OUT = os.path.join(EXT, "grid"); os.makedirs(OUT, exist_ok=True); MS = (3e9, 2e10, 1e11); MU0 = (6.3, 10.0); TAUS = (0.1, 0.3, 1.0, 3.0, 10.0)
ROWS = {"main": {}, "j0.02": dict(jset=(0.02,)), "j0.3": dict(jset=(0.3,)), "Mb_at_z2": dict(mbz=2.0), "charge30": dict(qtot=30.0), "charge120": dict(qtot=120.0), "grow0.5": dict(grow=0.5), "grow1.1": dict(grow=1.1), "theta0.5": dict(theta=0.5)}
JR = {f"j{j:g}": dict(jset=(j,)) for j in (0.05, 0.1, 0.2)}
def jobs():
    """key -> (M, footing, mu_0, model, keywords). Order: what the words need first"""
    J = {}; key = lambda r, M, f, m: f"{r}_{M:.0e}_{f}_{m:g}"; cells = [(M, f, m) for M in MS for f in A0 for m in MU0]
    for c in cells: J[key("main", *c)] = (*c, "term", {})
    for M in MS: J[f"none_{M:.0e}"] = (M, "canonical", 6.3, "none", {})
    for M in MS:
        for f in A0: J[f"one_{M:.0e}_{f}"] = (M, f, 6.3, "one", {})
    for c in cells: J[key("power2", *c)] = (*c, "term", dict(power=2.0))
    for r in list(ROWS)[1:]:
        for c in cells: J[key(r, *c)] = (*c, "term", ROWS[r])
    for r in JR:
        for c in cells:
            if c[0] > 1e10: J[key(r, *c)] = (*c, "term", JR[r])
    for t in TAUS:
        for c in cells: J[key(f"tau{t:g}", *c)] = (*c, "term", dict(tau=t))
    return J
def stiff(s, mu, e):
    """per bin of e: stiffness part of the source and the charge's own part, both in kpc^2"""
    r = s.rf[:-1]; u = np.abs(s.uf[:-1]); S = mu / 1e3 * 0.5 * (s.X[:-1] + s.X[1:]); u1 = T3.u1of(S, s.theta) if s.mode == 2 else np.full(len(r), np.inf); ux = u1 * u1 / (1 + u1) if s.mode == 2 else u; W = np.clip((u1 - np.maximum(u, ux)) / (u1 - ux), 0, 1) if s.mode == 2 else np.ones(len(r))
    c = np.concatenate([[0], np.cumsum(r ** 3 * s.p.dx * mu / 1e3 * S * W)]); x = np.log(np.concatenate([r * math.exp(-s.p.dx / 2), [r[-1] * math.exp(s.p.dx / 2)]])); return np.diff(np.interp(np.log(e), x, c)), G / s.p.a0 * np.histogram(s.r, e, weights=s.m)[0]
def job(k, c):
    M, foot, mu0, model, kw = c; kw = dict(kw); w = time.time(); cp = time.process_time(); th = kw.get("theta", 0.8); ed, qe = edges(foot, th, mu0, [M])[0]; kw["jset"] = np.array(kw.get("jset", JS)); s = setup(M, foot, mu0, model, Re=ed, **kw); s.theta = th
    e = np.geomspace(hdisc(M), 1.5 * (R3(M) if model == "one" else ed), 41); K = np.zeros((4, 40)); F = np.zeros((4, 40)); Z = np.zeros((2, 40)); mu = lambda t: float(np.interp(math.log(t), s.p.lt0 + s.p.dlt * np.arange(s.p.ntab), s.Tmu)) * 1e3
    ts = T0 - 1.0 / TU; s.go(s.ti, ts); g = np.linspace(ts, T0, 101); LP = [np.log10(s.pull[:-1])]
    def take(t):
        for i, q in enumerate((np.ones(s.N), s.v, s.v ** 2, 0.5 * (s.j / s.r) ** 2)): K[i] += np.histogram(s.r, e, weights=q)[0]
        x = np.log(s.r); lf = np.log(s.rf[:-1]); lt = (math.log(t) - s.p.lt0) / s.p.dlt; Mb, h = (float(np.interp(lt, np.arange(s.p.ntab), q)) for q in (s.Tmb, s.Tsz)); u = np.interp(x, lf, s.uf[:-1]) if model != "none" else np.zeros(s.N); gb = G * Mb * body(s.p.body, s.r / h) / s.r ** 2 / s.p.a0; X = np.interp(x, lf, s.pull[:-1] * s.rf[:-1] ** 2 / s.p.a0 - G * Mb * body(s.p.body, s.rf[:-1] / h) / s.p.a0) / s.r ** 2
        for i, q in enumerate((u, X, u / (1 + np.abs(u)) - X, gb)): F[i] += np.histogram(s.r, e, weights=q)[0]     # what the shells feel, by mass, in a0 (D28)
        if model != "none": a, b = stiff(s, mu(t), e); Z[0] += a; Z[1] += b
    take(ts)
    for a, b in zip(g[:-1], g[1:]): s.go(a, b); LP.append(np.log10(s.pull[:-1])); take(b)
    z2, _ = growth(s); np.savez(os.path.join(OUT, k + ".tmp.npz"), M=M, foot=foot, mu0=mu0, model=model, edge=ed, theta=th, rf=s.rf[:-1], lp=np.array(LP, np.float32), e=e, K=K, F=F, Z=Z, m=s.m[0], out=s.out, z2=z2, steps=s.steps, newton=s.nit / s.steps, cpu=time.process_time() - cp, wall=time.time() - w, r=s.r.astype(np.float32), v=s.v.astype(np.float32), j=s.j.astype(np.float32), umax=np.max(s.uf)); os.replace(os.path.join(OUT, k + ".tmp.npz"), os.path.join(OUT, k + ".npz"))
if __name__ == "__main__":
    J = jobs(); a = sys.argv
    if a[1] == "list": print(len(J), "runs;", sum(os.path.exists(os.path.join(OUT, k + ".npz")) for k in J), "done"); sys.exit()
    k, n = int(a[2]), int(a[3])
    if a[1] == "growth":                                                                     # runs WITHOUT a clock only: the start profile of every row
        U = {}
        for M, f, m, model, kw in J.values(): U[(M, tuple(kw.get("jset", tuple(JS))), kw.get("qtot", 59.5), kw.get("grow", 0.75), kw.get("mbz"), 30.0)] = 1
        for q in list(U)[k::n]: c = second_turn(*q); print(q, np.round(c, 3).tolist(), flush=True)
    if a[1] == "run":
        for key in list(J)[k::n]:
            if os.path.exists(os.path.join(OUT, key + ".npz")): continue
            try: job(key, J[key]); print(key, "done", time.strftime("%H:%M:%S"), flush=True)
            except Exception as x: print(key, "STOPPED:", x, flush=True)
