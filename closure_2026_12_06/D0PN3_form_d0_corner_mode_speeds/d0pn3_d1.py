"""D0PN3 D1 (post result): the slow mode across the corner. Departure: D0PN3_DEPARTURE_D1_POST_RESULT.md.
Uses d0pn3.py's definitions (its text up to the control block, executed unchanged)."""
import json, os
import sympy as sp
H = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(H, "d0pn3.py")).read()
exec(src[:src.index("R = sp.Rational")].replace('os.path.abspath(__file__)', repr(os.path.join(H, "d0pn3.py"))))
d1 = json.load(open(os.path.join(H, "..", "D0PN1_form_d0_alpha2_with_source", "d0pn1.out")))
loc = {"K_B": M.KB, "lambda_s": M.lam, "K_2": M.K2, "c2": M.c2}
a1 = sp.sympify(d1["D0_symbolic_c2"]["alpha1"], locals=loc)
a2 = sp.sympify(d1["D0_symbolic_c2"]["alpha2"], locals=loc)
Bc = sp.limit(a2, M.c2, sp.oo)
rows, agree = [], True
for kb in (sp.Rational(1, 10**6), sp.Rational(1, 10**8), sp.Rational(1, 10**10)):
    a1k = a1.subs(M.KB, kb)
    lmin = max(float(x) for x in sp.solve(sp.Eq(-a1k, sp.Rational(7, 100000)), M.lam) if x.is_real and x > 0)
    lv = sp.nsimplify(round(1.01 * lmin))
    k2 = sp.solve(sp.Eq(Bc.subs({M.KB: kb, M.lam: lv}), 0), M.K2)[0]
    roots, poly = speeds((M.KB, sp.Integer(1), -M.KB, 0), True, {M.KB: kb, M.lam: lv, M.K2: k2})
    slow = min(float(r) for r in roots)
    pred = 1 / (1 + float(kb * lv) / 4)
    ok = abs(slow / pred - 1) < 0.01
    agree &= ok
    rows.append(dict(K_B=str(kb), lam_s=str(lv), K2=f"{float(k2):.8g}", slow_s2=f"{slow:.10g}", predicted=f"{pred:.10g}",
                     deficit=f"{1 - slow:.4g}", agree_1pct=ok))
out = {"rows": rows}
out["description"] = ("SLOW MODE SUBLUMINAL ACROSS THE CORNER: 1 - s^2 ~ K_B lam_s / 4" if agree else "hypothesis not confirmed")
print(json.dumps(out, indent=1))
