"""D0PN2: PPN-allowed corner of Form D0 for c2 > 0. Criteria D0PN2_CRITERIA.md. Reads D0PN1's closed forms."""
import json, os
import sympy as sp
H = os.path.dirname(os.path.abspath(__file__))
src = json.load(open(os.path.join(H, "..", "D0PN1_form_d0_alpha2_with_source", "d0pn1.out")))
KB, lam, K2, c2 = sp.symbols("K_B lambda_s K_2 c2")
loc = {"K_B": KB, "lambda_s": lam, "K_2": K2, "c2": c2}
a1 = sp.sympify(src["D0_symbolic_c2"]["alpha1"], locals=loc)
a2 = sp.sympify(src["D0_symbolic_c2"]["alpha2"], locals=loc)
B1, B2 = sp.Rational(7, 100000), sp.Rational(2, 10**9)
B2 = sp.Rational(2, 10**3) if os.environ.get("MUTATE") == "1" else B2
A = sp.simplify(sp.limit(c2 * a2, c2, 0)); Bc = sp.simplify(sp.limit(a2, c2, sp.oo))
assert sp.simplify(a2 - (A / c2 + Bc)) == 0
res = {"A": str(A), "B": str(Bc), "bounds": [str(B1), str(B2)]}
# control
res["control"] = {"GR_allowed": True, "alpha1_minus4_none": bool(abs(-4) > B1)}
K2star = sp.solve(sp.Eq(Bc, 0), K2)[0]
dB = sp.diff(Bc, K2)
rows = []
for kb in (sp.Rational(0), sp.Rational(1, 100000), sp.Rational(1, 1000)):  # 1e-5 added as information
    # lam needed by alpha_1: solve |a1| = B1 for lam (alpha_1 -> 0 as lam -> oo)
    a1k = a1.subs(KB, kb)
    assert float(a1k.subs(lam, 10**6)) < 0  # alpha_1 < 0 at large lam_s: |alpha_1| = -alpha_1
    sols = [float(s) for s in sp.solve(sp.Eq(-a1k, B1), lam) if s.is_real and s > 0]
    if not sols or float(-a1k.subs(lam, 10**12)) > B1:
        rows.append(dict(K_B=str(kb), lam_s_min="NONE", note="alpha_1 -> -4 K_B as lam_s -> oo; |alpha_1| > bound for every lam_s"))
        continue
    lam_min = max(sols)
    lam_v = sp.nsimplify(lam_min * 1.01)
    k2s = K2star.subs({KB: kb, lam: lam_v})
    win = 2 * B2 / abs(dB.subs({KB: kb, lam: lam_v}))
    Av = A.subs({KB: kb, lam: lam_v})
    c2_min = abs(Av) / B2  # with B = 0 exactly
    rows.append(dict(K_B=str(kb), lam_s_min=f"{lam_min:.4g}", K2_star=f"{float(k2s):.6g}",
                     K2_window_full=f"{float(win):.3g}", rel_window=f"{float(win / abs(k2s)):.3g}" if k2s != 0 else "K2*=0",
                     c2_min_with_B0=f"{float(c2_min):.4g}", alpha1_at=f"{float(a1.subs({KB: kb, lam: lam_v})):.3g}"))
res["rows"] = rows
res["W0"] = "EXCLUDED AS PASTED (c2 = 0: no PPN limit, D0PN1)"
res["W1"] = "ALLOWED REGION EXISTS" if any(r["lam_s_min"] != "NONE" for r in rows) else "NONE"
rel = [float(r["rel_window"]) for r in rows if r.get("rel_window", "K2*=0") != "K2*=0"]
res["W2"] = "TUNED" if rel and max(rel) < 1e-3 else "NOT TUNED"
print(json.dumps(res, indent=1))
