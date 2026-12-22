#!/usr/bin/env python3
"""LDR3 attack on the word (post hoc, after it was read). number: companions per lonely host, floor off, real against simulated halos, by star mass. zerr <sample> <km/s>: the line with larger redshift errors. light <sample>: companions split in a brighter and a fainter half, simulated halos. python3 -W ignore -B ldr3_attack.py ... kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing"""
import ldr3_line as ln; from ldr3_line import *
if __name__ == "__main__":
    a = sys.argv[1]
    if a == "number":
        nm = sys.argv[2]; S = real(nm, True); Q = [np.load(os.path.join(T3, f"sim_{nm}_{x}_{sys.argv[3]}_2650_-11.npz")) for x in range(3)]; o = []
        for t in USE[nm]:
            k = (S["lm"] >= EB[t]) & (S["lm"] < EB[t + 1]); q = k[S["i"]] & (S["R"] < 300) & (np.abs(S["dv"]) < 2000); dv = np.abs(S["dv"][q]); n = (dv < 800).sum() - (dv >= 1200).sum(); e = np.sqrt((dv < 800).sum() + (dv >= 1200).sum()); m = []
            for d in Q: K = (d["lm"] >= EB[t]) & (d["lm"] < EB[t + 1]); u = K[d["i"]] & (d["R"] < 300); w = np.abs(d["dv"][u]); m.append(((w < 800).sum() - (w >= 1200).sum()) / (10 * d["lone"][K].sum()))
            o.append((n / k.sum(), e / k.sum(), np.mean(m), int(k.sum())))
        print(f"{nm} noise {sys.argv[3]}: companions per host inside 300 kpc, real (error) / simulated / ratio: " + "  ".join(f"{x:.3f} ({e:.3f}) / {m:.3f} / {x / m:.2f}+-{e / m:.2f}" for x, e, m, _ in o) + f"   hosts {[z[3] for z in o]}", flush=True)
    if a == "zerr":
        nm, z = sys.argv[2], float(sys.argv[3]); ln.ZERR[nm] = z; S = real(nm, True); q = {f: line3(S, heldln(S, f, nb=0)[0], f, nm, nb=30) for f in FT}; print(nm, "redshift errors", z, " ".join(f"[{f}] level {np.exp(v[0, 0]):.2f} +- {v[1:, 0].std():.2f} slope {v[0, 1]:+.2f} +- {v[1:, 1].std():.2f}" for f, v in q.items()), flush=True)
    if a == "light":
        nm = sys.argv[2]; R = real(nm); S = simlone(nm, 0.); L = simheld(R, S, "canonical"); m = np.median(S["dl"])
        for lab, k in (("brighter half", S["dl"] >= m), ("fainter half", S["dl"] < m)): X = dict(S); [X.__setitem__(x, S[x][k]) for x in ("i", "R", "dv", "dl", "c")]; X = ready(X); q = line3(X, L, "canonical", nm, nb=8, key=lab); print(f"{nm} simulated halos, {lab} of the companions (split at {m:.2f} dex): level {np.exp(q[0, 0]):.2f} slope {q[0, 1]:+.2f} +- {q[1:, 1].std():.2f}", flush=True)
