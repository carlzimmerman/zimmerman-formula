#!/usr/bin/env python3
"""QW19 diagnostic, PRINTED NOT GRADED (DEPARTURES D4): the grade re-run (1) without F12, whose denominator is
sigma_obs itself (a mechanical correlation with the residual); (2) with F4 alone; (3) with F7 alone. Same
steps, seeds and rules as qw19.py; canonical footing only (both footings share the sample, D3 of QW18's D8).
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, "qw19.py")).read()
src = src[:src.index("results = {}")]
NS = {"__file__": os.path.join(HERE, "qw19.py"), "__name__": "qw19_defs"}
sys.argv = [sys.argv[0]]
exec(compile(src, "qw19.py[defs]", "exec"), NS)
Q = NS["NS"]
np = NS["np"]; R = NS["R"]; X_all = NS["X_all"]; half = NS["half"]; pix = NS["pix"]; FN = NS["FN"]
from sklearn.linear_model import Lasso
lines = []
def P(s): print(s, flush=True); lines.append(s)
a0 = Q["FOOTINGS"]["canonical"]
Mkg = R["Mb"] * Q["MSUN"]
r = np.log10(R["sig"]) - np.log10((4 / 81 * Q["G_SI"] * Mkg * a0) ** 0.25 / 1e3)
F1 = np.log10(R["Mb"]); sel = Q["finite"] & NS["mok"]
A = sel & (half == "A"); B = sel & (half == "B"); rc = r - NS["bias"]
iN = NS["iN"]
Z = lambda m: np.column_stack([F1[m], F1[m] ** 2, X_all[m][:, iN]])
bn, _ = NS["ols"](rc[A], Z(A)); yA = rc[A] - bn[0] - Z(A) @ bn[1:]; yB = rc[B] - bn[0] - Z(B) @ bn[1:]
for lab, feats in (("all 9 minus F12", [f for f in NS["PHYS"] if f != "F12_vcen_over_sigma"]),
                   ("F4 alone", ["F4_quiescent_frac"]), ("F7 alone", ["F7_mag_gap"]),
                   ("F12 alone", ["F12_vcen_over_sigma"])):
    ii = [FN.index(f) for f in feats]
    mu, sd = X_all[A][:, ii].mean(0), X_all[A][:, ii].std(0)
    XA, XB = (X_all[A][:, ii] - mu) / sd, (X_all[B][:, ii] - mu) / sd
    al = NS["lasso_1se"](XA, yA, pix[A]) if len(ii) > 1 else 0.0
    m = Lasso(alpha=al, max_iter=20000).fit(XA, yA) if al > 0 else None
    if m is None:
        b, _ = NS["ols"](yA, XA); pB = b[0] + XB @ b[1:]; coef = b[1:]
    else:
        pB = m.predict(XB); coef = m.coef_
    rho = float(np.corrcoef(pB, yB)[0, 1]); z = rho / NS["jk_rho"](pB, yB, pix[B])
    R2 = 1 - np.sum((yB - pB) ** 2) / np.sum((yB - yB.mean()) ** 2)
    P(f"{lab}: A coefficients " + ", ".join(f"{f} {c:+.4f}" for f, c in zip(feats, coef) if c != 0) +
      f"; on B rho {rho:+.4f}, z {z:+.2f}, R2_B {R2:.4f}")
P("PRINTED NOT GRADED. qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
open(os.path.join(HERE, "qw19_diag.out"), "w").write("\n".join(lines) + "\n")
