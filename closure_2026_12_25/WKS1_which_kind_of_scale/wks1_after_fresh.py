"""WKS1 after both programs, no votes: the second program's word leans on SPARC's curves. Here SPARC's 147 and the other 256 curves (Apertif, WALLABY) are asked apart, with and without the other witnesses. python3 -W ignore -B wks1_after_fresh.py FOOT
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; sys.path.insert(0, os.environ.get("WKS1_LANE", os.path.dirname(os.path.abspath(__file__)))); from wks1 import *; ft = ARGV[1]; a0 = A0[ft]
get0 = S1.get
def fresh(): D = get0(); return S1.sub(D, D["src"] > 0)
S1.get = fresh; e = Curves(); S1.get = get0; say("[%s] %d curves of Apertif and WALLABY, per mass step %s" % (ft, len(e.m), np.bincount(e.j, minlength=4).tolist())); z = dict(np.load(os.path.join(EXT, f"pre_{ft}.npz"))); C = COL["C"]; q = curves_fake(e, ft, 200); z["off"][C] = q.mean(0); z["ch"][C, C] = np.cov(q.T); sh = shared([e], ft); z["lean"][C] = sh["lean"]; z["S"][:, C] = np.array([sh[k] for k in ("s", "sm", "g", "glean")]); D = e.D; i = D["id"]
for j, h in enumerate(HAL): Y = e.at(W.D.fore(dict(r=e.r, Ms=10 ** D["ms"][i], Mg=10 ** D["mg"][i], st=np.maximum(e.b - e.gs, 1.), gs=e.gs), h, a0) - .5 * L10(v2law(e.b, e.r, a0))); z["hal"][j, C] = z["off"][C] + np.array([p @ Y[k, u] for p, (k, u, _) in zip(e.L, e.P)])
r = json.load(open(os.path.join(OUT, "wks1_word.json")))[ft]; y, er = np.array(r["y"]), np.array(r["e"]); Y = L10(np.maximum(D["V"], 1.)) - S1.law(e.b, e.r, a0); y[C] = e.slopes(Y); rg = np.random.default_rng(4); k = len(e.m); er[C] = np.std([e.slopes(Y, w=np.bincount(rg.integers(0, k, k), minlength=k) + 1e-9) for _ in range(60)], 0); say("   seen, 4 mass steps x 5 places: " + " | ".join(" ".join("%+.3f" % v for v in y[C][5 * a:5 * a + 5]) for a in range(4)))
np.savez(os.path.join(EXT, f"pre_{ft}_fresh.npz"), **z)
for kind_ in KINDS:
    l = np.load(os.path.join(EXT, f"lib_{ft}_extra_{kind_}.npz")); P = l["P"].copy(); lo, hi = l["span"]
    for n, (w0, w1) in enumerate(l["Q"]): P[n, C] = e.pred(ramp(kind_, a0, lo, hi, w0, w1, "extra"), a0, "extra")
    np.savez(os.path.join(EXT, f"lib_{ft}_fresh_{kind_}.npz"), P=P, Q=l["Q"], span=l["span"])
import shutil; l0 = np.load
def load(p, *a, **k): return l0(p.replace(f"pre_{ft}.npz", f"pre_{ft}_fresh.npz") if USE else p, *a, **k)
np.load = load
for lab, USE, form, names, yy, ee in (("Apertif and WALLABY curves + widths + companions", True, "fresh", MAIN, y, er), ("Apertif and WALLABY curves alone", True, "fresh", ("C",), y, er), ("SPARC curves + widths + companions", False, "extra", ("F", "A", "CS", "K"), np.array(r["y"]), np.array(r["e"])), ("SPARC curves alone", False, "extra", ("CS",), np.array(r["y"]), np.array(r["e"]))): judge(ft, lab, yy, ee, form=form, names=names)
PUT("wks1_after_fresh_" + ft)
