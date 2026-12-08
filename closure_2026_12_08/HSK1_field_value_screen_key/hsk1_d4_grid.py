"""HSK1 D4: KS's grid-halving point that missed (R 10000 AU, n 6, 1/m 10 kAU, canonical, alpha 1e-5) at N 4000 / 8000 / 16000."""
import sys, os, math, json; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import hsk1_core as HC
AU = HC.AU; m = 1 / (10e3 * AU); a0 = HC.A0["canonical"]; out = {}
for N in (4000, 8000, 16000):
    g = HC.Grid(m, N=N); up = None
    for k8 in range(0, 33):
        Rm = 10 ** (k8 / 8) * AU; um = HC.u_matter(g.r, 1.0, Rm, m)
        s = HC.solve_R1_ptc(g, 1.0, Rm, 6.0, 1e-5, a0, w0=None if up is None else up - um, tol=1e-9, maxit=6000); up = s["u"]
    out[N] = dict(layer_AU=HC.layer_radius(g.r, s["u"]) / AU, ok=s["ok"], resid=s["resid"]); print(N, out[N], flush=True)
out["rel_8000_16000"] = abs(out[16000]["layer_AU"] / out[8000]["layer_AU"] - 1); print("8000 vs 16000:", out["rel_8000_16000"])
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "hsk1_d4_grid.json"), "w"), indent=1)
