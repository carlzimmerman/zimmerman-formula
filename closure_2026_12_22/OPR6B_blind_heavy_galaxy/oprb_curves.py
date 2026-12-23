#!/usr/bin/env python3
"""OPR6B, rotation curves (criteria section 5; PLAN.md steps 1 and 2).
  python3 -B oprb_curves.py power   -> galaxies, points, s(mu_K), curve mocks. Prints NO A.   (oprb_curves_power.out)
  python3 -B oprb_curves.py fit     -> A per mu_K, D_S, the curves-alone word                 (oprb_curves_fit.out, .json)
  python3 -B oprb_curves.py info    -> the same with all radii inside R_3 (information only)   (oprb_curves_info.out)
  python3 -B oprb_curves.py wrong0  -> sabotage 1b (DEPARTURES.md, 3): Vobs = the law, errors a tenth (oprb_curves_planted_wrong0.out)
  python3 -B oprb_curves.py wrong   -> sabotage 1: Vobs = model at A = 1, mu_K = 3.5, errors a tenth (oprb_curves_planted_wrong.out)
Information only; adopts nothing; changes no gate word; kappa = 1/2 FITTED; footings never pooled."""
import json, os, sys, time
import oprb_halo as H
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares
from oprb_words import word, GA
HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, "..", "..", "real_research", "data"); GRID, FOOTS = H.GRID, H.FOOTS
YD, YB = 0.5, 0.7; I63 = GRID.index(6.3); T0 = time.time()
def table():
    out = []
    for ln in open(os.path.join(DATA, "SPARC_Lelli2016c.mrt")):
        c = ln.split()
        if len(c) != 19: continue
        try: v = [float(c[i]) for i in (2, 3, 5, 6, 7, 13, 15, 17)]
        except ValueError: continue
        out.append(dict(name=c[0], D=v[0], eD=v[1], inc=v[2], einc=v[3], L=v[4], MHI=v[5], Vflat=v[6], Q=int(v[7]), M=(0.5 * v[4] + 1.33 * v[5]) * 1e9))
    return out
def curve(name):
    a = np.loadtxt(os.path.join(DATA, "sparc_data", f"{name}_rotmod.dat"), comments="#"); return a[a[:, 1] > 0]
def heavy(): return [g for g in table() if g["Q"] <= 2 and g["inc"] >= 30 and g["M"] >= 5e10]
def conv(r, f): return r * H.KPC * H.A0[f] / 1e6                                   # (km/s)^2 per a0 at r (kpc)
def prepare(f, allpoints=False):
    """per galaxy: selected points, bar pieces, dV2 on GRID"""
    G = heavy(); n = len(G); M = np.repeat([g["M"] for g in G], len(GRID)); mu = np.tile(GRID, n); r, m, F, _ = H.solve(M, mu, f); out = []; beyond = []
    for i, g in enumerate(G):
        a = curve(g["name"]); R3 = float(H.R3(g["M"])); far = a[:, 0] > R3
        if far.any(): beyond.append((g["name"], int(far.sum())))
        a = a[~far]; x = a[:, 0]; c = conv(x, f); vg, vd, vb = a[:, 3], a[:, 4], a[:, 5]; gb = (vg * np.abs(vg) + YD * vd ** 2 + YB * vb ** 2) / c
        l0 = H.law(np.maximum(gb, 0)); dV = np.zeros((len(GRID), len(x)))
        for j in range(1, len(GRID)):
            k = i * len(GRID) + j; N = CubicSpline(np.log(r[k]), F[k])(np.log(x)) - H.gm(g["M"], f); dV[j] = c * (H.law(np.maximum(gb + N / x ** 2, 0)) - l0)
        boost = np.sqrt(1 + dV[I63] / np.maximum(c * l0, 1e-9)) - 1; sel = (boost > 0.01) | allpoints
        if sel.sum() < 3: continue
        out.append(dict(g, R3=R3, r=x[sel], V=a[sel, 1], e=a[sel, 2], vg=vg[sel], vd=vd[sel], vb=vb[sel], c=c[sel], dV=dV[:, sel], boost=boost[sel], V02=(c * l0)[sel], last=float(x[-1] / R3)))
    return G, out, beyond
def model2(q, th, dV, f):
    A, yd, yb, d = th; gb = (q["vg"] * np.abs(q["vg"]) + YD * 10 ** yd * q["vd"] ** 2 + YB * 10 ** yb * q["vb"] ** 2) / q["c"]
    return (1 + d) * q["c"] * H.law(np.maximum(gb, 0)) + A * dV
def fitA(q, j, f, V=None, e=None, more=()):
    V = q["V"] if V is None else V; e = q["e"] if e is None else e; dV = q["dV"][j]
    ci = V / np.tan(np.radians(q["inc"])) * np.radians(q["einc"]) * (1.0 if e is q["e"] else 0.1); L = np.linalg.cholesky(np.diag(e ** 2) + np.outer(ci, ci)); Li = np.linalg.inv(L); sd = q["eD"] / q["D"]
    def res(th): return np.concatenate([Li @ (V - np.sqrt(np.maximum(model2(q, th, dV, f), 1.0))), [th[1] / 0.1, th[2] / 0.1, th[3] / sd]])
    best = None; sc = np.median(q["V02"]) / np.median(dV)                         # A in units that make the pull double
    for st in [[a0, 0, 0, 0] for a0 in (0.0, 1.0, -0.2 * sc, 0.5 * sc)] + [list(m) for m in more]:
        s = least_squares(res, st, x_scale=[max(0.1 * sc, 1e-6), 0.1, 0.1, sd], method="trf", xtol=1e-12, ftol=1e-12, gtol=1e-12, max_nfev=400)
        if best is None or s.cost < best.cost - 1e-9: best = s
    cf = lambda th: 0.5 * np.sum(res(th) ** 2); JJ = best.jac.T @ best.jac; gn = np.linalg.inv(JJ); h = 0.05 * np.sqrt(np.diag(gn)); x = best.x; Hs = np.zeros((4, 4))
    for a in range(4):
        for b in range(a, 4):
            ea = np.eye(4)[a] * h[a]; eb = np.eye(4)[b] * h[b]; Hs[a, b] = Hs[b, a] = (cf(x + ea + eb) - cf(x + ea - eb) - cf(x - ea + eb) + cf(x - ea - eb)) / (4 * h[a] * h[b])
    cov = np.linalg.inv(Hs); ok = cov[0, 0] > 0; s = np.sqrt(cov[0, 0]) if ok else np.sqrt(gn[0, 0]); c2 = 2 * best.cost; n = len(V)
    return dict(A=float(x[0]), s0=float(s), s=float(s * np.sqrt(max(1.0, c2 / (n - 1)))), sgn=float(np.sqrt(gn[0, 0])), c2=float(c2), n=n, th=x.tolist(), hess_ok=bool(ok))
def together(A, s):
    A, s = np.asarray(A), np.asarray(s); w = 1 / s ** 2; m = (w * A).sum() / w.sum(); Q = (w * (A - m) ** 2).sum(); k = len(A)
    t2 = max(0.0, (Q - (k - 1)) / (w.sum() - (w ** 2).sum() / w.sum())) if k > 1 else 0.0; w = 1 / (s ** 2 + t2); return float((w * A).sum() / w.sum()), float(1 / np.sqrt(w.sum())), float(np.sqrt(t2)), float(Q)
def DS(A, s): return np.array([0.0] + [(1 - 2 * a) / x ** 2 for a, x in zip(A, s)])
def run_all(f, qs, V=None, e=None):
    fits = [[None] + [fitA(q, j, f, None if V is None else V[i], None if e is None else e[i]) for j in range(1, len(GRID))] for i, q in enumerate(qs)]
    for i, q in enumerate(qs):                                                     # restarts from the other mu_K's minima, A scaled by the size of dV2 (DEPARTURES.md, 4)
        z = [None] + [float(np.median(q["dV"][j])) for j in range(1, len(GRID))]; old = fits[i]; mult = [None] + [np.array(x["th"]) * [z[j], 1, 1, 1] for j, x in enumerate(old) if x is not None]
        dist = [mult[1]]
        for m in mult[2:]:
            if all(np.any(np.abs(m - d) > 0.02 * np.abs(d) + 1e-3) for d in dist): dist.append(m)
        if len(dist) > 1:
            for j in range(1, len(GRID)):
                new = fitA(q, j, f, None if V is None else V[i], None if e is None else e[i], more=[m / [z[j], 1, 1, 1] for m in dist])
                if new["c2"] < old[j]["c2"] - 1e-6: fits[i][j] = new
    co = [together([x[j]["A"] for x in fits], [x[j]["s"] for x in fits]) for j in range(1, len(GRID))]; return fits, co
def ratio25(qs, fits, co):
    """mean A at each mu_K if mu_K = 2.5 is true: size of dV2(2.5) over dV2(mu_K), weighted over galaxies"""
    j25 = GRID.index(2.5); out = []
    for j in range(1, len(GRID)):
        rr = []; w = []
        for q, x in zip(qs, fits):
            u = 1 / (q["e"] ** 2 * q["V02"]); rr.append((u * q["dV"][j25] * q["dV"][j]).sum() / (u * q["dV"][j] ** 2).sum()); w.append(1 / (x[j]["s"] ** 2 + co[j - 1][2] ** 2))
        out.append(float(np.average(rr, weights=w)))
    return np.array(out)

if __name__ == "__main__":
    mode = sys.argv[1]; L = []; J = {}
    def P(s): print(s, flush=True); L.append(s)
    stem = {"power": "oprb_curves_power", "fit": "oprb_curves_fit", "wrong": "oprb_curves_planted_wrong", "info": "oprb_curves_info", "wrong0": "oprb_curves_planted_wrong0"}[mode]
    P(f"OPR6B rotation curves, step '{mode}'. Information only; adopts nothing; footings never pooled.")
    if mode == "power":
        tb = table(); dv = []
        for g in tb:
            if g["Vflat"] > 0: a = curve(g["name"]); dv.append(np.median(a[-3:, 1]) / g["Vflat"] - 1)
        P(f"known answer: {len(tb)} galaxies in the table; outer curve against the published V_flat, {len(dv)} galaxies: median {np.median(dv):+.3f}, median size {np.median(np.abs(dv)):.3f} -> {'PASS' if np.median(np.abs(dv)) < 0.05 else 'FAIL'}")
    for f in FOOTS:
        G, qs, beyond = prepare(f, allpoints=(mode == "info")); P(f"== {f}: {len(G)} heavy galaxies, {len(qs)} with 3 points or more, {sum(len(q['r']) for q in qs)} points; rows beyond R_3 dropped: {beyond if beyond else 'none'}")
        if mode == "power":
            P("   left out (fewer than 3 points above 1 per cent): " + ", ".join(g["name"] for g in G if g["name"] not in [q["name"] for q in qs]))
            pl = max(abs(fitA(q, j, f, V=np.sqrt(model2(q, (1, 0, 0, 0), q["dV"][j], f)))["A"] - 1) for q in qs for j in (GRID.index(2.5), I63)); P(f"   control 5: A = 1 planted on noiseless curves, largest miss {pl:.1e} -> {'PASS' if pl < 0.05 else 'FAIL'}")
            P("   name        log M_b  R_3   last r/R_3  points  gain in V at the last point at mu_K 2.5 / 6.3 (per cent)")
            for q in sorted(qs, key=lambda q: -q["M"]):
                b = [100 * (np.sqrt(1 + q["dV"][j][-1] / q["V02"][-1]) - 1) for j in (GRID.index(2.5), I63)]; P(f"   {q['name']:11s} {np.log10(q['M']):.3f} {q['R3']:6.1f}  {q['r'][-1] / q['R3']:.2f}       {len(q['r']):3d}    {b[0]:.1f} / {b[1]:.1f}")
        Vs = es = None
        if mode == "wrong":
            j = GRID.index(3.5); Vs = [np.sqrt(model2(q, (1, 0, 0, 0), q["dV"][j], f)) for q in qs]; es = [q["e"] / 10 for q in qs]
        if mode == "wrong0": Vs = [np.sqrt(np.maximum(q["V02"], 1.0)) for q in qs]; es = [q["e"] / 10 for q in qs]
        fits, co = run_all(f, qs, Vs, es); s = np.array([c[1] for c in co]); A = np.array([c[0] for c in co])
        P("   s(mu_K): " + " ".join(f"{g:g}:{x:.3f}" for g, x in zip(GRID[1:], s))); P(f"   curvature not positive in {sum(not x[j]['hess_ok'] for x in fits for j in range(1, len(GRID)))} of {len(qs) * (len(GRID) - 1)} fits; curves too short (s > 1/3 at every mu_K up to 6.3): {bool(np.all(s[:I63] > 1 / 3))}")
        Tf = np.array([0.0] + list(1 / s ** 2))
        if mode == "power":
            P("   Zf of the curves alone: " + " ".join(f"{g:g}:{np.sqrt(t):.2f}" for g, t in zip(GRID, Tf))); mean25 = ratio25(qs, fits, co); P("   mean A if 2.5 is true: " + " ".join(f"{g:g}:{x:.2f}" for g, x in zip(GRID[1:], mean25)))
            rng = np.random.default_rng(20261222); e = rng.standard_normal(400); j25 = GRID.index(2.5)
            for nm, mean, i0, i1 in (("0", 0 * s, 0, j25), ("2.5", mean25, j25, 0)):
                T = np.array([DS(mean + x * s, s) for x in e]); Z = np.sqrt(T - T.min(1)[:, None]); P(f"   400 curve mocks, planted {nm}: {GRID[i1]:g} put at 3: {(Z[:, i1] >= 3).mean():.3f}, at 5: {(Z[:, i1] >= 5).mean():.3f}; the planted value itself at 3: {(Z[:, i0] >= 3).mean():.4f} (line 0.02)")
            J[f] = dict(s=s.tolist(), mean25=mean25.tolist(), names=[q["name"] for q in qs], npt=[len(q["r"]) for q in qs])
        else:
            D = DS(A, s); w = word(D, Tf, f)
            P("   mu_K      A  +-  s    scatter    D_S      Z      Zf   grade")
            for i, g in enumerate(GRID): P(f"   {g:5g}  " + (f"{A[i - 1]:+7.3f} {s[i - 1]:.3f}  {co[i - 1][2]:.3f} " if i else "      -     -      -  ") + f" {D[i]:+8.2f} {w['Z'][i]:6.2f} {w['Zf'][i]:6.2f}  {w['grades'][i]}")
            P(f"   curves alone: {w['word']} {w['tag']} (best mu_K {w['best']:g}; tie {w['tie']}; allowed from the floor up {[(round(a, 2), round(b, 2)) for a, b in w['allowed']]})")
            loo = {}
            for i in range(len(qs)):
                c2 = [together([x[j]["A"] for k, x in enumerate(fits) if k != i], [x[j]["s"] for k, x in enumerate(fits) if k != i]) for j in range(1, len(GRID))]; a2 = [c[0] for c in c2]; s2 = np.array([c[1] for c in c2]); loo[qs[i]["name"]] = dict(A=a2, s=s2.tolist())
                w2 = word(DS(a2, s2), [0] + list(1 / s2 ** 2), f); loo[qs[i]["name"]]["word"] = w2["word"]
            P("   curves alone, one galaxy out, word changes for: " + (", ".join(f"{k} ({v['word']})" for k, v in loo.items() if v["word"] != w["word"]) or "none"))
            if mode in ("fit", "info"):
                for j in (GRID.index(2.5), GRID.index(3.5), I63): P(f"   per galaxy at mu_K {GRID[j]:g}: " + ", ".join(f"{q['name']} {x[j]['A']:+.2f}+-{x[j]['s']:.2f} ({x[j]['c2']:.0f}/{x[j]['n']})" for q, x in zip(qs, fits)))
            J[f] = dict(A=A.tolist(), s=s.tolist(), tau=[c[2] for c in co], DS=D.tolist(), Z=w["Z"].tolist(), Zf=w["Zf"].tolist(), word=w["word"], tag=w["tag"], tie=w["tie"], allowed=w["allowed"], loo=loo, names=[q["name"] for q in qs], per=[[None if x is None else dict(A=x["A"], s=x["s"], c2=x["c2"], n=x["n"]) for x in y] for y in fits])
    P(f"done [{time.time() - T0:.0f} s]"); open(os.path.join(HERE, stem + ".out"), "w").write("\n".join(L) + "\n"); json.dump(J, open(os.path.join(HERE, stem + ".json"), "w"), indent=1)
