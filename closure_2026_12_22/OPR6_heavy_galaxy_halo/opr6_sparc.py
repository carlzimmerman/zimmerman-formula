"""OPR6 step 3: heavy SPARC galaxies. python3 -B opr6_sparc.py s | real. Rules FROZEN_CRITERIA.md sections 3 and 5.
s: the sample, how far the curves reach, the planted check (control 5) and the error of A, WITHOUT any A. real: A per mu_K. -> opr6_sparc_s.out / .json, opr6_sparc.out / .json"""
import os, sys, json, math, time
from opr6_halo import *
from scipy.optimize import least_squares
REPO = os.path.abspath(os.path.join(HERE, "..", "..")); D = os.path.join(REPO, "real_research", "data"); L = []; BAD = 0; MODE = sys.argv[1]; UN = 1e6 / KPC
def P(s): print(s, flush=True); L.append(s)
def ck(ok, s):
    global BAD; P(("PASS " if ok else "FAIL ") + s); BAD += not ok
G_ = []
for line in open(D + "/SPARC_Lelli2016c.mrt"):
    t = line.split()
    if len(t) != 19: continue
    try: v = [float(q) for q in t[1:18]]
    except ValueError: continue
    M = (0.5 * v[6] + 1.33 * v[12]) * 1e9; fn = f"{D}/sparc_data/{t[0]}_rotmod.dat"
    if v[16] > 2 or v[4] < 30 or M < 5e10 or not os.path.exists(fn): continue
    a = np.loadtxt(fn, comments="#", ndmin=2); a = a[a[:, 1] > 0]; G_.append(dict(n=t[0], D=v[1], eD=v[2], i=math.radians(v[4]), ei=math.radians(v[5]), M=M, a=a, x=a[:, 0] / R3(M)))
G_.sort(key=lambda g: -g["x"][-1]); Z = np.load(HERE + "/opr6_halo.npz"); TB, LM = Z["TB"], Z["LM"]
def bar(g, yd, yb): a = g["a"]; return (a[:, 3] * np.abs(a[:, 3]) + yd * a[:, 4] ** 2 + yb * a[:, 5] ** 2) / a[:, 0]
def dV2(g, i, j):
    """(km/s)^2: extra V^2 of mu_K number j on footing i at Yd 0.5, Yb 0.7"""
    a0 = list(A0.values())[i]; r = g["a"][:, 0]; F = np.array([np.exp(np.interp(math.log10(g["M"]), LM, np.log(TB[i, j, :, n]))) for n in range(len(XG))]); N = (np.interp(g["x"], XG, F) - 1) * GM_of(g["M"], a0) / r ** 2
    b = np.maximum(bar(g, .5, .7), 1e-6) * UN / a0; return r * (law(b + N) - law(b)) * a0 / UN
def fit(g, i, dv, keep, Vobs=None):
    a0 = list(A0.values())[i]; a = g["a"]; V = a[:, 1] if Vobs is None else Vobs; C = np.diag(a[:, 2] ** 2) + np.outer(V, V) * (g["ei"] / math.tan(g["i"])) ** 2 if g["i"] < math.pi / 2 - 1e-6 else np.diag(a[:, 2] ** 2); W = np.linalg.inv(np.linalg.cholesky(C[np.ix_(keep, keep)]))
    def res(p):
        b = np.maximum(bar(g, .5 * 10 ** (.1 * p[0]), .7 * 10 ** (.1 * p[1])), 1e-6) * UN / a0; q = 1 + p[2] * g["eD"] / g["D"]; v2 = q * a[:, 0] * law(b) * a0 / UN + p[3] * dv
        return np.concatenate([W @ (V - np.sqrt(np.maximum(v2, 1)))[keep], p[:3]])
    s = least_squares(res, [0, 0, 0, 0.0], x_scale="jac", method="trf", max_nfev=400); c = np.linalg.inv(s.jac.T @ s.jac); n = int(keep.sum()); c2 = float(np.sum(s.fun ** 2)); return float(s.x[3]), float(math.sqrt(c[3, 3])), c2, n
def together(A, s):
    A, s = np.array(A), np.array(s); w = 1 / s ** 2; m = (w * A).sum() / w.sum(); Q = (w * (A - m) ** 2).sum(); c = w.sum() - (w ** 2).sum() / w.sum(); t2 = max(0, (Q - len(A) + 1) / c) if len(A) > 1 else 0; w = 1 / (s ** 2 + t2); return float((w * A).sum() / w.sum()), float(w.sum() ** -.5), math.sqrt(t2)
if __name__ == "__main__":
    P(f"{len(G_)} heavy SPARC galaxies; last point over R_3: median {np.median([g['x'][-1] for g in G_]):.2f}, largest " + ", ".join(f"{g['n']} {g['x'][-1]:.2f}" for g in G_[:6])); O = {}
    P("points beyond R_3, dropped: " + (", ".join(f"{g['n']} {int((g['x'] > 1).sum())}" for g in G_ if g["x"][-1] > 1) or "none")); J63 = GRID.index(6.3)
    for i, f in enumerate(A0):
        use = []; 
        for g in G_:
            b = np.maximum(bar(g, .5, .7), 1e-6) * UN / A0[f]; v0 = g["a"][:, 0] * law(b) * A0[f] / UN; e = np.sqrt(1 + dV2(g, i, J63) / v0) - 1; k = (e > 0.01) & (g["x"] <= 1); g["v0"] = v0; g["e"] = e
            if k.sum() >= 3: use.append((g, k))
        P(f"{f}: {len(use)} galaxies with 3 or more points where V differs by over 1 per cent at mu_K 6.3, {sum(int(k.sum()) for _, k in use)} points: " + ", ".join(f"{g['n']} ({int(k.sum())}, to {g['x'][k][-1]:.2f} R_3, dV/V {100*g['e'][k][-1]:.0f}%)" for g, k in use)); w = 0; O[f] = {}
        for g, k in use: A, s, c, n = fit(g, i, dV2(g, i, J63), k, np.sqrt(g["v0"] + dV2(g, i, J63))); w = max(w, abs(A - 1))
        ck(w < 0.05, f"{f}: planted A = 1 on noiseless curves comes back, largest miss {w:.3f}")
        for j, mu in enumerate(GRID):
            if mu == 0: continue
            R = {}
            for tag in ("vote", "all radii"):
                q = [(g["n"],) + fit(g, i, dV2(g, i, j), k if tag == "vote" else g["x"] <= 1) for g, k in use]; q = [(n, A, s * math.sqrt(max(1, c / max(m - 1, 1))), c, m) for n, A, s, c, m in q]; R[tag] = q
            q = R["vote"]; A, s, t = together([x[1] for x in q], [x[2] for x in q]); out = {x[0]: together([y[1] for y in q if y is not x], [y[2] for y in q if y is not x])[:2] for x in q}; B = together([x[1] for x in R["all radii"]], [x[2] for x in R["all radii"]])
            if MODE == "s": O[f][f"{mu:g}"] = dict(s=s); P(f"  {f} mu_K {mu:4g}: error of A {s:.2f}" + ("" if s <= 1 / 3 else "  (over 1/3: no power alone)"))
            else: O[f][f"{mu:g}"] = dict(A=A, s=s, tau=t, out=out, all=B[:2], each=q); P(f"  {f} mu_K {mu:4g}: A = {A:+.2f} +- {s:.2f} (scatter between galaxies {t:.2f}); from 0 {A/s:+.1f}, from 1 {(A-1)/s:+.1f} errors; all radii {B[0]:+.2f} +- {B[1]:.2f}")
        if MODE == "real": P(f"  {f} each at mu_K 6.3: " + "; ".join(f"{x[0]} {x[1]:+.2f}+-{x[2]:.2f} (chi2 {x[3]:.0f}/{x[4]})" for x in O[f]["6.3"]["each"]))
    nm = "opr6_sparc_s" if MODE == "s" else "opr6_sparc"; json.dump(O, open(f"{HERE}/{nm}.json", "w"), indent=0); P("ALL PASS" if not BAD else f"{BAD} FAIL"); open(f"{HERE}/{nm}.out", "w").write("\n".join(L) + "\n"); sys.exit(BAD > 0)
