#!/usr/bin/env python3
"""TOR1, part A: F before and after RULES.md lets its bits go, by energy.py.   python3 -B energy_made.py NAME [NAME ...] [s=3,5,8,12] [rounds=6] [cell=0]
NAME: a file of _external_data/tor1/rounds without .npz. For every chosen round: F with the calm bits as they are, F with the bits of that round taken out (broken bits have no push and no wall), all together and one by one.
Everything for one unit of released mass, (km/s)^2. Plus: F rises, energy is made from nothing."""
import os, sys, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import energy as N
BOX = os.path.join(HERE, "..", "..", "_external_data", "tor1", "rounds"); opt = dict(a.split("=") for a in sys.argv[1:] if "=" in a); names = [a for a in sys.argv[1:] if "=" not in a]
SM = [float(q) for q in opt.get("s", "3,5,8,12").split(",")]; NR = int(opt.get("rounds", 6)); rng = np.random.default_rng(11); sets = opt.get("set", "P")
at = lambda pts, x, m, s: N._run("f", pts, np.c_[np.asarray(x, np.float32), np.full(len(x), m*N.G/N.A0, np.float32)], 4, 3*s, 3)
if __name__ == "__main__":
    print("rounds | released bits | s, cell | F rises by: all bits of a round together | bit by bit (up to 4 a round): mean, smallest | minus the height, all released bits: mean, 10 %, 90 % | D at the bits over D0: 10, 50, 90 % | lbl1.py's l = 6 height, same bits | held calm bits inside 20 kpc: minus the height", flush=True)
    for name in names:
        z = np.load(f"{BOX}/{name}.npz"); m = float(z["m"]); gone = z["gone"]; n = gone.sum(1); pick = np.argsort(-n)[:NR] if opt.get("most") else np.unique(np.linspace(0, len(n)-1, min(NR, len(n))).round().astype(int)); out = []
        for s in SM:
            h = float(opt.get("cell", 0)) or max(3. if "3e10" in name else 4., s*.8); A = h*round((160 if "3e10" in name else 224)/h/2)*2; T = dict(dF=[], n=[], one=[], H=[], D=[], H6=[], own=[])
            for j in pick:
                g = z["st"][j] == 1; go = gone[j]; x = z["x"][j]; grid = N.Grid(A, h, 4*A, z["cen"][j].astype(float), sets, off=(.37, -.21, .13)); D = grid.D(x[g], m, s); f0 = np.add(*grid.f(D)); d = lambda q: float((np.add(*grid.f(D-grid.D(x[q], m, s)))-f0).sum())/(m*len(np.atleast_1d(np.arange(len(x))[q])))
                T["dF"].append(d(np.flatnonzero(go))); T["n"].append(int(go.sum())); k = np.flatnonzero(go); k = rng.choice(k, min(int(opt.get("one", 4)), len(k)), False); T["one"] += [d(np.array([i])) for i in k]; near = g & (z["held"][j] > 0) & (np.linalg.norm(x, axis=1) < 20); ix = np.flatnonzero(near)[:200]
                H, _ = grid.slope(D, np.concatenate([x[go], x[ix]]), s); T["H"] += list(-H[:go.sum()]); T["own"] += list(-H[go.sum():]); T["H6"] += list(-z["H6"][j][go]); T["D"] += list(np.linalg.norm(at(x[go], x[g], m, s), axis=1)/N.D0)
            w = np.array(T["n"]); q = {k: np.array(v) for k, v in T.items()}; mean = float((q["dF"]*w).sum()/w.sum()); p = lambda a, *b: " ".join(f"{u:.3g}" if abs(u) < 10 else f"{u:.0f}" for u in np.percentile(a, b)); out.append(dict(s=s, cell=h, dF=mean, n=int(w.sum()), rounds=len(w), low=float(q["dF"].min()), H=float(q["H"].mean()), own=float(q["own"].mean()) if len(q["own"]) else None))
            print(f"{name} | {len(w)} rounds, {w.sum()} bits | s {s:g}, cell {h:g} | {mean:8.0f} (rounds {q['dF'].min():.0f} to {q['dF'].max():.0f}) | {q['one'].mean():.0f}, {q['one'].min():.0f} | {q['H'].mean():.0f}, {p(q['H'], 10, 90)} | {p(q['D'], 10, 50, 90)} | {q['H6'].mean():.0f} | {q['own'].mean() if len(q['own']) else 0:.0f}", flush=True)
        json.dump(out, open(f"{BOX}/{name}_made{opt.get('tag', '')}.json", "w"))
