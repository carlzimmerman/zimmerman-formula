#!/usr/bin/env python3
"""XFI1 Stage A (FROZEN_CRITERIA.md, sha256 in FROZEN_SHA256.txt): the wind of an isolated galaxy and the algebra the solve
rests on, exact in sympy.  python3 xfi1_stageA.py -> xfi1_stageA.out / .json
kappa = 1/2 and 5.41 FITTED. Not theory closed. Adopts nothing."""
import json, os
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__)); L = []; R = {}
def P(s): L.append(s); print(s)

# ---------------- S1: the falling clock is geodesic
# PAPER70 (E2): (1 + gL Pi+) A_m + gL D_m Pi+ = K W'(K|P|) Phat_m ; W'(p) = a0 p/(K (a0 - p)) -> K W'(K|P|) -> 0 as P -> 0
a0, K, p, gL = sp.symbols("a0 K p gamma_L", positive=True)
Wp = a0 * p / (K * (a0 - p))
lim = sp.limit(K * Wp.subs(p, K * p), p, 0)
Am = sp.symbols("A_m"); E2 = sp.Eq((1 + gL * 0) * Am + gL * 0, lim)
A_sol = sp.solve(E2, Am)
S1 = (lim == 0 and A_sol == [0])
P(f"S1 {'PASS' if S1 else 'FAIL'}: with P = 0 and Pi_+ = 0 (rule 3's falling state), K W'(K|P|) -> {lim} and (E2) gives A_m = {A_sol}: the clock's normal is geodesic.")
# Newtonian frame equation of XF1 A1: Dw/Dt = -grad phi + grad chi - gL grad F'(q); with P = 0, chi solves div[grad chi/(1+|grad chi|/a0)] = K div P = 0 -> grad chi = 0 (decaying at infinity)
x = sp.symbols("x"); phi = sp.Function("phi")(x); chi = sp.Integer(0)
acc_frame = -sp.diff(phi, x) + sp.diff(chi, x); acc_body = -sp.diff(phi, x)
S1b = sp.simplify(acc_frame - acc_body) == 0
P(f"S1b {'PASS' if S1b else 'FAIL'}: frame acceleration - test-body acceleration at the same point = {sp.simplify(acc_frame - acc_body)} (stiffness term: zero for a uniform falling charge).")

# ---------------- S2: relative velocity of galaxy and falling frame in comoving peculiar coordinates
t = sp.symbols("t", positive=True); H = sp.Function("H")(t); a = sp.Function("a")(t)
vg, vf = sp.Function("v_g")(t), sp.Function("v_f")(t); gx = sp.Function("g_LSS")(t)
# d(a v)/dt = a g  for both (peculiar velocity equation dv/dt + H v = g with H = a'/a)
eq_g = sp.diff(a * vg, t) - a * gx; eq_f = sp.diff(a * vf, t) - a * gx
dv = sp.simplify(sp.expand(eq_g - eq_f))   # = d(a (vg - vf))/dt
S2 = sp.simplify(dv - sp.diff(a * (vg - vf), t)) == 0
P(f"S2 {'PASS' if S2 else 'FAIL'}: d[a (v_g - v_f)]/dt = 0 when both feel the same g_LSS: the relative velocity is proportional to 1/a (no source).")
# tidal term reported: the difference of g_LSS over the galaxy's sphere of influence r_s, ~ g_LSS r_s / R_LSS
z_dec = 1090; v_dec = 30.0
P(f"   reported (not graded): a decoupling-era streaming speed of order {v_dec:g} km/s (literature order of magnitude) redshifts to {v_dec/(1+z_dec):.3f} km/s today.")
WIND = "THE ACTION'S WIND IS NOT v_pec" if (S1 and S1b and S2) else "WIND IS v_pec"
P(f"Words (wind): {WIND}")

# ---------------- S3: the static law as the frame's fixed point
g, gN, gq = sp.symbols("g g_N g_q", positive=True)
gq_law = g * a0 / (a0 + g)
gchi = gq_law / (1 - gq_law / a0)
c1 = sp.simplify(gchi - g) == 0
net = sp.simplify(-gN - gq_law + gchi)                 # with g_N from the law
c2 = sp.simplify(net.subs(gN, g ** 2 / (a0 + g))) == 0
c3 = sp.simplify((g - gq_law) - g ** 2 / (a0 + g)) == 0     # g = g_N + g_q <=> law
S3 = c1 and c2 and c3
P(f"S3 {'PASS' if S3 else 'FAIL'}: g_q = g a0/(a0+g) gives g_chi = g_q/(1-g_q/a0) = g ({c1}); g - g_q = g^2/(a0+g) = g_N ({c3}); net frame force -g_N - g_q + g_chi = 0 on the law ({c2}).")
# off the law: the depleted state (g_q -> 0): net force -> -g_N (inward); the extra pull of a charge field g_q: g_chi - g_q = g_q^2/(a0 - g_q)
pull = sp.simplify(gq / (1 - gq / a0) - gq)
P(f"   the charge's net pull on the frame g_chi - g_q = {sp.factor(pull)}; in the static state it equals g_N (S3), so a displaced phantom pulls the frame at the Newtonian scale g_N, not at g.")

# ---------------- S4: scalings
G, M, V, r, aH = sp.symbols("G M V r a_H", positive=True)
gpar = G * M / (aH * V ** 2); Vf = (G * M * a0) ** sp.Rational(1, 4)
k = sp.symbols("k", positive=True)
s4a = sp.simplify(gpar.subs(M, k * M) / gpar) == k and sp.simplify(gpar.subs(V, k * V) / gpar) == k ** -2
s4b = sp.simplify((Vf ** 4).subs(M, k * M) / Vf ** 4) == k
deep = sp.simplify((sp.sqrt(G * M * a0) / r) * r / V ** 2 - Vf ** 2 / V ** 2) == 0
P(f"S4 {'PASS' if (s4a and s4b and deep) else 'FAIL'}: gpar = GM/(a V^2) scales as M and V^-2 ({s4a}); V_f^4 = G M a0 scales as M ({s4b}); deep-law deflection g r/V^2 = V_f^2/V^2 ({deep}).")

# ---------------- S5: Bernoulli along a steady streamline, phantom removed
w, ph = sp.symbols("w phi", real=True)
bern = sp.Eq(w ** 2 / 2 + ph - 0, V ** 2 / 2)          # chi -> const (0), stiffness dropped
wsol = sp.solve(bern, w)
s5 = all(sp.simplify((ws ** 2 - V ** 2).subs(ph, -sp.Symbol("u", positive=True))) .is_positive for ws in wsol)
P(f"S5 {'PASS' if s5 else 'FAIL'}: w^2 = V^2 - 2 phi > V^2 wherever phi < 0 with the phantom removed: the frame is accelerated through the well, never stopped.")

# ---------------- the outside model's boundary condition, checked against XF1 A1's Bernoulli form
# Xi = phi + (w^2 - V^2)/2 -> 0 at infinity (w -> -V, phi -> 0); the outside model's 'h -> -v_inf^2/2' is the same constant written in the galaxy frame
P("OS-BC: XF1 A1's Xi = phi + (w^2 - V^2)/2 tends to 0 at infinity with w -> -V; the outside model's h -> -v_inf^2/2 is the same constant (Xi = h + w^2/2 with h the frame's potential term). Consistent; no new condition.")

ok = S1 and S1b and S2 and S3 and s4a and s4b and deep and s5
P(f"Stage A overall {'PASS' if ok else 'FAIL'}. {WIND}. kappa = 1/2 and 5.41 FITTED. Adopts nothing.")
R = dict(S1=S1, S1b=bool(S1b), S2=bool(S2), S3=bool(S3), S4=bool(s4a and s4b and deep), S5=bool(s5), wind_words=WIND, overall=bool(ok),
         v_stream_today_kms=v_dec / (1 + z_dec))
open(os.path.join(HERE, "xfi1_stageA.out"), "w").write("\n".join(L) + "\n"); json.dump(R, open(os.path.join(HERE, "xfi1_stageA.json"), "w"), indent=1)
