"""OPR7B gate G5: SPARC's rotation curves against this term's halos. python3 -B b7_sparc.py <theta> <foot> [mu,mu,...]
(a) last measured point beyond the largest halo of a round body of the galaxy's mass; (b) a measured point where the measured pull is below the switch, halo ended at the last point, or no halo that can end there; (c) the curve solved OUTWARD from the first point with the stiffness mass, pull more than 0.1 dex below the law's at 3 points or more. Lines: 5 per cent of the galaxies. Baryons 0.5 disc, 0.7 bulge, gas as tabulated; M_b = 0.5 L + 1.33 M_HI."""
import sys, json; from b7_core import *
D = REPO + "/real_research/data/"
def sparc():
    T, out = {}, []
    for l in open(D + "SPARC_Lelli2016c.mrt"):
        w = l.split()
        if len(w) == 19 and w[1].isdigit():
            try: T[w[0]] = dict(D=float(w[2]), fD=int(w[4]), inc=float(w[5]), L=float(w[7]), HI=float(w[13]), Q=int(w[17]))
            except ValueError: pass
    for n, t in T.items():
        f = f"{D}sparc_data/{n}_rotmod.dat"
        if t["Q"] > 2 or t["inc"] < 30 or not os.path.exists(f): continue
        r = np.array([[float(q) for q in l.split()[:6]] for l in open(f) if l.strip() and l[0] != "#"]); r = r[r[:, 1] > 0]; vb2 = r[:, 3] * abs(r[:, 3]) + 0.5 * r[:, 4] ** 2 + 0.7 * r[:, 5] ** 2; out.append(dict(name=n, M=(0.5 * t["L"] + 1.33 * t["HI"]) * 1e9, r=r[:, 0], V=r[:, 1], vb2=np.maximum(vb2, 1e-2), fD=t["fD"]))
    return out
def counts(G_, a0, mu, th, dep=0.0, only=("a", "b", "c")):
    k = mu / 1e3; A = []; B = []; C_ = []; pts = [0, 0]; Rh = []
    for g in G_:
        X = g["r"] * k; XR = X[-1]; m = mof(g["M"], a0, mu); uo = (g["V"] * 1e3) ** 2 / (g["r"] * KPC) / a0
        if "a" in only: R = edge(g["M"], a0, mu, th)[0]; Rh.append(R); A.append(g["r"][-1] > R)
        if "b" in only:
            SR = L.SRt(XR, m / law(m / XR ** 2), th); de = np.concatenate([np.cumsum((0.5 * (uo[1:] + uo[:-1]) * np.diff(X))[::-1])[::-1], [0]]); bad = np.array([uo[i] < L.u1of(SR + de[i], th) for i in range(len(X))]) if SR > 0 else np.ones(len(X), bool); B.append(bad.any() or not SR > 0 or law(m / XR ** 2) < L.u1of(SR, th)); pts[0] += bad.sum(); pts[1] += len(bad)
        if "c" in only:
            rf = np.geomspace(g["r"][0], g["r"][-1], 400); n = np.interp(rf, g["r"], g["vb2"]) * 1e6 / (rf * KPC) / a0; ok, U, inf = curve(rf * k, n, th)
            lo = np.interp(g["r"], rf, np.log10(law(n) / U)) > 0.1 if ok else np.ones(len(X), bool); C_.append(lo.sum() >= 3)
    f = lambda v: (int(np.sum(v)), float(np.mean(v))) if len(v) else None
    return dict(a=f(A), b=f(B), c=f(C_), bpts=[int(v) for v in pts], names=dict(a=[g["name"] for g, q in zip(G_, A) if q], c=[g["name"] for g, q in zip(G_, C_) if q]))
if __name__ == "__main__":
    th, foot = float(sys.argv[1]), sys.argv[2]; a0 = A0[foot]; MU = [float(v) for v in sys.argv[3].split(",")] if len(sys.argv) > 3 else [1, 2, 3, 4, 5, 6.3, 8, 10]
    S = sparc(); lines = [f"theta {th:g} {foot}: {len(S)} galaxies, {sum(len(g['r']) for g in S)} points"]; print(lines[0], flush=True); out = {}
    for mu in MU:
        c = counts(S, a0, mu, th); out[f"{mu:g}"] = c; ok = c["a"][1] <= 0.05 and c["c"][1] <= 0.05; lines.append(f"  mu {mu:4g}: (a) {c['a'][0]:3d} ({100*c['a'][1]:4.1f}) (b) {c['b'][0]:3d} ({100*c['b'][1]:4.1f}) (c) {c['c'][0]:3d} ({100*c['c'][1]:4.1f})  G5 {'PASS' if ok else 'FAIL'}{'' if c['b'][1] <= 0.05 or not ok else ' [FAILS THE STRICT COUNT]'}"); print(lines[-1], flush=True)
    open(f"{HERE}/b7_sparc_{th:g}_{foot}.out", "w").write("\n".join(lines) + "\n"); json.dump(out, open(f"{HERE}/b7_sparc_{th:g}_{foot}.json", "w"), indent=0)
