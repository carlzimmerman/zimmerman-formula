"""CLF6 D32, no vote: why taking out radial energy does not bring the halo to the law. python3 -B clf6_why.py run k n | show"""
from clf6_grid import *; from clf6_grade import score, settles
WD = os.path.join(EXT, "why"); os.makedirs(WD, exist_ok=True); CC = [(M, f, m) for M in (2e10, 1e11) for f in A0 for m in MU0]
V = {"a friction, j 0.02": (0.3, True, False), "b friction, the law's charge": (0.3, False, True), "c friction, both": (0.3, True, True), "d no friction, both": (0.0, True, True)}
W = [(v, c) for v in ("c friction, both", "a friction, j 0.02", "b friction, the law's charge", "d no friction, both") for c in CC]; name = lambda v, c: os.path.join(WD, f"{v[0]}_{c[0]:.0e}_{c[1]}_{c[2]:g}.npz")
if sys.argv[1] == "run":
    for v, (M, f, m) in W[int(sys.argv[2])::int(sys.argv[3])]:
        if os.path.exists(name(v, (M, f, m))): continue
        tau, rad, own = V[v]; ed, qe = (float(x) for x in edges(f, 0.8, m, [M])[0])
        try:
            s = setup(M, f, m, "term", Re=ed, jset=np.array((0.02,) if rad else JS), qtot=round(qe, 2) if own else 59.5, tau=tau); s.go(s.ti, T0 - 1.0 / TU); lp = [np.log10(s.pull[:-1])]; g = np.linspace(T0 - 1.0 / TU, T0, 101)
            for a, b in zip(g[:-1], g[1:]): s.go(a, b); lp.append(np.log10(s.pull[:-1]))
            np.savez(name(v, (M, f, m)), rf=s.rf[:-1], lp=np.array(lp, np.float32), edge=ed, inside=np.sum(s.m[s.r < ed]) / M, law=qe, turn=np.sqrt(np.average((s.j / s.r)[s.r < ed] ** 2)) / (G * M * A0[f]) ** 0.25, rad=np.sqrt(np.average(s.v[s.r < ed] ** 2)) / (G * M * A0[f]) ** 0.25); print(v, M, f, m, time.strftime("%H:%M:%S"), flush=True)
        except Exception as x: print(v, M, f, m, "STOPPED", x, flush=True)
else:
    L = []; P = lambda t: (L.append(t), print(t)); fm = lambda q: " ".join(f"{x:+.2f}" for x in q); n = {}
    for v in V:
        P(f"--- {v}"); n[v] = [0, 0, 0]
        for c in CC:
            if not os.path.exists(name(v, c)): P(f"{c[1]} {c[2]:g} {c[0]:.0e}: MISSING"); continue
            z = np.load(name(v, c)); R, D_, sw = score(z, c[0], c[1], float(z["edge"])); near = np.abs(D_).max() <= 0.1; n[v][0] += 1; n[v][1] += near; n[v][2] += settles(D_, sw)
            P(f"{c[1]} {c[2]:g} {c[0]:.0e} D {fm(D_)} swing {sw.max():.2f} {'settles' if settles(D_, sw) else 'near the law, swings' if near else 'misses'}; charge inside {float(z['inside']):.1f} of {float(z['law']):.1f} M_b; speeds over the flat speed: turning {float(z['turn']):.2f}, radial {float(z['rad']):.2f}")
        P(f"    within 0.10 at all radii: {n[v][1]} of {n[v][0]}; settle: {n[v][2]}")
    a, b, c = (n[v][1] >= 6 for v in list(V)[:3]); P("READING (D32): " + ("turning motion alone" if a and not b else "charge alone" if b and not a else "either one is enough" if a and b else "both are needed" if c else "the reason is not found"))
    open(os.path.join(HERE, "clf6_why.out"), "w").write("\n".join(L) + "\n")
