"""After the fact: line tables computed on 17 x 27 true nodes in (turbulence, rise) instead of 9 x 9, no spline overshoot between far nodes.
usage: hbm2_dense.py build | run FOOTING SAMPLE SEED"""
import sys, json, pickle, numpy as np, hbm2; L = hbm2.L; P = hbm2.W + "/dense.pkl"
G0 = (L.SG.copy(), L.TG.copy()); DS, DT = np.linspace(4, 12, 17), np.linspace(.02, .8, 27)
if sys.argv[1] == "build":
    from concurrent.futures import ThreadPoolExecutor
    from scipy.interpolate import CubicSpline
    A, C = L.sample_A(), hbm2.rows_C(); d = pickle.load(open(hbm2.W + "/samples.pkl", "rb"))
    old = {n: [L.line_like(r["v"], r["f"], r["rms"], r["cz"]) for r in R] for n, R in (("A", A), ("C", C))}
    L.SG, L.TG = DS, DT; L.TA0, L.TA1 = L.templates(L.INST); b0, _ = L.templates(0.); W50A, W50B = L.width_table(L.TA0, .5), L.width_table(b0, .5); print("templates done", flush=True)
    with ThreadPoolExecutor(6) as ex: new = {n: list(ex.map(lambda r: L.line_like(r["v"], r["f"], r["rms"], r["cz"]), R)) for n, R in (("A", A), ("C", C))}
    mv = lambda T: np.ascontiguousarray(np.moveaxis(np.maximum(T, -300.), (-2, -1), (0, 1))); out = dict(F50A=mv(W50A), F50B=mv(W50B))
    for n, R in (("A", A), ("C", C)):
        S = d["SA" if n == "A" else "C"]; S.LL = mv(np.array(new[n])); out[n] = S; e = []
        for r, o, t in zip(R, old[n], new[n]):
            o = np.maximum(o, -60.); q = CubicSpline(G0[1], CubicSpline(G0[0], o, axis=-2)(DS), axis=-1)(DT); k = t > -15; e.append((float(np.abs(q - t)[k].max()), float((q - t).max()), r["name"], round(r["snc"] / r["W"] ** .5, 1)))
        e.sort(reverse=True); print(n, "worst error of the old table in log L where it matters:", e[:6], "middle", np.median([x[0] for x in e]), flush=True)
    pickle.dump(out, open(P, "wb"))
else:
    ft, s, sd = sys.argv[2], sys.argv[3], int(sys.argv[4]); d = pickle.load(open(P, "rb")); L.SF, L.TF, L.F50A, L.F50B = DS, DT, d["F50A"], d["F50B"]
    lp, fr = L.make_lp(d["A"] if "A" in s else None, d["C"] if "C" in s else None, ft, dict(dF=0.) if "C" in s else {}); c, g = L.sample(lp, fr, nw=48, nstep=4500, burn=1500, seed=sd); p = L.summ(c, fr)
    json.dump(dict(lab=f"{ft}:{s}:{sd}", post=p, diag=g, sd=float(c[:, 0].std())), open(f"{hbm2.W}/dense_{ft}_{s}_{sd}.json", "w"))
    print(ft, s, sd, "D", p["D"], "sd %.3f" % c[:, 0].std(), "rt", p["rt"], "sig", p["sig"], "f", p["f"], "drift %.2f" % g["drift"], flush=True)
