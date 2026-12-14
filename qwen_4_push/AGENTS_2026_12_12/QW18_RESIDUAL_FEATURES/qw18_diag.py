#!/usr/bin/env python3
"""QW18 diagnostic, PRINTED NOT GRADED (DEPARTURES D6): does the whole A-trained model, or the A-candidate's
marginal slope, carry any signal to half B? Re-uses qw18.py up to the per-footing loop (definitions and
measurement only), then reports, per footing:
  - candidate F9's marginal slope on A and on B;
  - R^2 on B of the A-trained Lasso (all features) and of the A-trained gradient-boosting model.
Changes no frozen word.  nice -n 17 python3 -I -B -W ignore qw18_diag.py
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, "qw18.py")).read()
src = src[:src.index("# ------------------------------------------------------------------ per footing")]
NS = {"__file__": os.path.join(HERE, "qw18.py"), "__name__": "qw18_defs"}
exec(compile(src, "qw18.py[defs]", "exec"), NS)
np = NS["np"]; R = NS["R"]; X_all = NS["X_all"]; half = NS["half"]; pix = NS["pix"]; FN = NS["FNAMES"]
from sklearn.linear_model import Lasso
from sklearn.ensemble import HistGradientBoostingRegressor
lines = []
def P(s): print(s, flush=True); lines.append(s)
for foot, a0 in NS["FOOTINGS"].items():
    Mkg = R["Mb"] * NS["MSUN"]
    r = np.log10(R["sig"]) - np.log10((4 / 81 * NS["G_SI"] * Mkg * a0) ** 0.25 / 1e3)
    F1 = np.log10(R["Mb"]); A = half == "A"; B = half == "B"
    bb, _ = NS["ols"](r[A], np.column_stack([F1[A], F1[A] ** 2]))
    base = lambda f: bb[0] + bb[1] * f + bb[2] * f * f
    yA, yB = r[A] - base(F1[A]), r[B] - base(F1[B])
    mu, sd = X_all[A].mean(0), X_all[A].std(0); XA, XB = (X_all[A] - mu) / sd, (X_all[B] - mu) / sd
    j = FN.index("F9_logRrms")
    sa, sea, r2a = NS["slope_test"](yA, XA[:, j][:, None], pix[A])
    sb, seb, r2b = NS["slope_test"](yB, XB[:, j][:, None], pix[B])
    las = Lasso(alpha=2.965e-03, max_iter=20000).fit(XA, yA)
    hgb = HistGradientBoostingRegressor(max_depth=3, max_iter=300, learning_rate=0.05, random_state=18).fit(XA, yA)
    r2 = lambda y, p: 1 - np.sum((y - p) ** 2) / np.sum((y - y.mean()) ** 2)
    P(f"{foot}: F9 marginal slope A {sa:+.4f} (z {sa/sea:+.1f}, R2 {r2a:.4f}); B {sb:+.4f} (z {sb/seb:+.1f}, R2 {r2b:.4f})")
    P(f"{foot}: A-trained Lasso R2 on A {r2(yA, las.predict(XA)):.4f}, on B {r2(yB, las.predict(XB)):.4f}; "
      f"A-trained boosting R2 on A {r2(yA, hgb.predict(XA)):.4f}, on B {r2(yB, hgb.predict(XB)):.4f}; "
      f"residual SD on B {yB.std():.4f} dex")
P("PRINTED NOT GRADED. qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
open(os.path.join(HERE, "qw18_diag.out"), "w").write("\n".join(lines) + "\n")
