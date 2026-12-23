"""CLF6, a check of the frozen word (D30): cells that miss BY THE SWING ALONE. Is the swing the halo's, or that of too few shells? Same cell with 2 and 4 times the shells, and with half the step.
python3 -B clf6_swing.py run k n | show"""
from clf6_grid import *; from clf6_grade import score, settles
SW = os.path.join(EXT, "swing"); os.makedirs(SW, exist_ok=True); C = [(1e11, "canonical", 10.0), (2e10, "canonical", 10.0), (1e11, "alt", 10.0)]; V = {"20k shells": dict(shells=20000), "half step": dict(dt0=0.2, etat=0.0015), "40k shells": dict(shells=40000)}
W = [(v, c) for v in V for c in C]; name = lambda v, c: os.path.join(SW, f"{v.replace(' ', '_')}_{c[0]:.0e}_{c[1]}_{c[2]:g}.npz")
if sys.argv[1] == "run":
    for v, c in W[int(sys.argv[2])::int(sys.argv[3])]:
        if os.path.exists(name(v, c)): continue
        M, f, m = c; ed = float(edges(f, 0.8, m, [M])[0][0]); s = setup(M, f, m, "term", Re=ed, jset=np.array((0.02,)), **V[v]); s.go(s.ti, T0 - 1.0 / TU); lp = [np.log10(s.pull[:-1])]; g = np.linspace(T0 - 1.0 / TU, T0, 101)
        for a, b in zip(g[:-1], g[1:]): s.go(a, b); lp.append(np.log10(s.pull[:-1]))
        np.savez(name(v, c), rf=s.rf[:-1], lp=np.array(lp, np.float32), edge=ed); print(v, c, time.strftime("%H:%M:%S"), flush=True)
else:
    L = []; P = lambda t: (L.append(t), print(t)); fm = lambda q: " ".join(f"{x:+.2f}" for x in q)
    for c in C:
        for v in ["grid run"] + list(V):
            p = name(v, c) if v != "grid run" else os.path.join(OUT, f"j0.02_{c[0]:.0e}_{c[1]}_{c[2]:g}.npz")
            if not os.path.exists(p): P(f"{c[1]} {c[2]:g} {c[0]:.0e} {v}: MISSING"); continue
            z = np.load(p); R, D_, sw = score(z, c[0], c[1], float(z["edge"])); P(f"{c[1]} {c[2]:g} {c[0]:.0e} {v:10s} D {fm(D_)}  swing at each radius {' '.join(f'{x:.2f}' for x in sw)}  {'settles' if settles(D_, sw) else 'misses' + (' (by the swing alone)' if np.abs(D_).max() <= .1 else '')}")
    open(os.path.join(HERE, "clf6_swing.out"), "w").write("\n".join(L) + "\n")
