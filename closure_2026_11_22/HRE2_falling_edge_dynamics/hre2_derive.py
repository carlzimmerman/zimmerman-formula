"""HRE2 KA-D (FROZEN_CRITERIA.md section 2). sympy residuals:
(1) dT/dR = -R^2 w(S/R^2) for T(R, S) = Int_R^oo r^2 w(S/r^2) dr (Leibniz; integrand -> S^2/(2 r^2), convergent);
(2) the outermost shell's force from E_W(lambda) = interior + (1 - lambda) T equals the interior push minus
    lambda r^2 w(s_a)/dq; (3) HRE1 E1(b) gate (sqrt W + N/sqrt(2m))^2 at N = 0 equals W, and r^2 w(s) = 4 pi r^2 W in
    units G = a0 = 1 (W = w/(4 pi)); (4) continuum check: interior push r^2 [w(s_a) - w(s_b)]/dq -> w'(s) = s/(1-s);
(5) peel speed of a surface force F on the outermost shell of a pressureless shell stack: v^2 = F' ... (energy per shell).
Usage: nice -n 19 python3 -I -B hre2_derive.py OUT.json
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import sys, os, json, time
import sympy as sp
T0 = time.time(); LOG = []; res = {"lane": "HRE2", "checks": {}}
HERE = os.path.dirname(os.path.abspath(__file__))
res["criteria_sha256"] = open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0]
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
def chk(name, expr, note=""):
    r = sp.simplify(expr); z = (r == 0); res["checks"][name] = {"residual": str(r), "zero": bool(z), "note": note}
    P(f"{name:34s} residual = {r}   {note}"); return z
r, R, S, dq, lam, rb, x = sp.symbols("r R S dq lambda r_b x", positive=True)
s = sp.Symbol("s", positive=True)
w = lambda u: -u - sp.log(1 - u)
# (1) Leibniz on T: d/dR Int_R^Rmax f dr = -f(R); the tail beyond Rmax -> 0 (integrand ~ S^2/(2 r^2))
f = r**2 * w(S / r**2)
chk("leading_tail_integrand", sp.limit(f * r**2, r, sp.oo) - S**2 / 2, "r^2 w(S/r^2) ~ S^2/(2 r^2): T converges")
Rmax = sp.Symbol("Rmax", positive=True)
F = sp.Function("F")
chk("leibniz_dT_dR", sp.diff(sp.Integral(F(r), (r, R, Rmax)), R).doit() + F(R), "dT/dR = -R^2 w(S/R^2)")
# (2) outermost shell: E = Int_{r_b}^{R} r^2 w(S_b/r^2) dr + (1 - lambda) T(R, S_a), S_a = S_b + dq
Sb = sp.Symbol("S_b", positive=True); Sa = Sb + dq
dE = sp.diff(sp.Integral(F(r), (r, rb, R)), R).doit().subs(F(R), R**2 * w(Sb / R**2)) + (1 - lam) * (-(R**2 * w(Sa / R**2)))
force = -dE / dq
target = R**2 * (w(Sa / R**2) - w(Sb / R**2)) / dq - lam * R**2 * w(Sa / R**2) / dq
chk("edge_force_form", force - target, "a_edge = interior push - lambda R^2 w(s_X)/dq")
# (3) gate at N = 0 and units
W, m, N = sp.symbols("W m N", positive=True)
chk("gate_N0", ((sp.sqrt(W) + N / sp.sqrt(2 * m))**2).subs(N, 0) - W, "E1(b) at N = 0: G = W(P_X)")
chk("units_4piR2W", 4 * sp.pi * R**2 * (w(s) / (4 * sp.pi)) - R**2 * w(s), "4 pi R^2 W = R^2 w(s) (G = a0 = 1, K = 4 pi)")
# (4) continuum limit of the interior push
h = sp.Symbol("h", positive=True)
push = R**2 * (w((Sb + h) / R**2) - w(Sb / R**2)) / h
chk("push_continuum", sp.diff(R**2 * w((Sb + h) / R**2), h).subs(h, 0) - (Sb / R**2) / (1 - Sb / R**2), "-> s/(1-s) (GLR1 D2); A0: derivative at h = 0 in place of sympy limit (nan)")
# (5) peel: a surface force F (per charge-column sigma = Q' dr) drives the outermost layer of thickness dr = dq/Q';
#     it falls one layer in t_p = sqrt(2 dr/a), a = F/dq  ->  edge speed dr/t_p = sqrt(F dr/(2 dq)) = sqrt(F/(2 Q'))
Qp, Fs = sp.symbols("Qprime F_s", positive=True)
drr = dq / Qp; a = Fs / dq; tp = sp.sqrt(2 * drr / a)
chk("peel_speed_indep_of_dq", sp.diff(sp.simplify(drr / tp), dq), "edge speed sqrt(F/(2 Q')) does not depend on the shell size")
Ve2 = sp.simplify((drr / tp)**2)
chk("peel_speed_form", Ve2 - Fs / (2 * Qp), "V_e^2 = R^2 w(s_X)/(2 Q')")
res["all_zero"] = all(v["zero"] for v in res["checks"].values())
res["seconds"] = round(time.time() - T0, 2); res["log"] = LOG
P(f"all residuals zero: {res['all_zero']}  [{res['seconds']} s]")
json.dump(res, open(sys.argv[1], "w"), indent=1)
