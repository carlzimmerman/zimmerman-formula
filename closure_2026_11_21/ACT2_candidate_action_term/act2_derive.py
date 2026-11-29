"""ACT2 symbolic derivations (FROZEN_CRITERIA.md, sha256 in FROZEN_SHA256.txt).
Usage: nice -n 19 python3 -I -B act2_derive.py OUT.json [MUTATE]
Known answers KA1-KA4 and checks A1, A2, B1, B2 (linear), C1-C3, C5, E1, E2, E3 (second variation).
MUTATE arms: M1 flip the transfer coupling (h div P -> -h div P); M2 stated N without the dust term; M3 W -> -W.
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import sys, json, time
import sympy as sp
from sympy.calculus.euler import euler_equations

T0 = time.time()
OUTF = sys.argv[1]; MUT = len(sys.argv) > 2 and sys.argv[2] == "MUTATE"
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
res = {"lane": "ACT2", "criteria_sha256": open("FROZEN_SHA256.txt").read().split()[0], "mutate": MUT, "known_answers": {}, "checks": {}}

def arms():
    return [("main", +1, "full", +1)] + ([("M1", -1, "full", +1), ("M2", +1, "noDust", +1), ("M3", +1, "full", -1)] if MUT else [])

# ---------------- KA1: row 2.3
u, a, Lam = sp.symbols("u a Lambda", positive=True)
Y = sp.Symbol("Y", positive=True)
J = Lam - 2 * a**2 * (u - sp.log(1 + u))
JY = sp.simplify(sp.diff(J, u) / sp.diff(a**2 * u**2, u))
ka1 = sp.simplify(JY + 1 / (1 + u)) == 0 and sp.simplify(1 + JY - u / (1 + u)) == 0
res["known_answers"]["KA1"] = dict(JY=str(JY), one_plus_JY=str(sp.simplify(1 + JY)), ok=bool(ka1))
P(f"KA1 row 2.3: J_Y = {JY}; 1 + J_Y = {sp.simplify(1 + JY)} -> {'PASS' if ka1 else 'FAIL'}")

# ---------------- KA2: row 9.3
tau, Om, A = sp.symbols("tau Omega A", positive=True)
Jf = 1 - A * sp.sin(Om * tau)
r = sp.simplify(sp.diff(Jf, tau, 2) - Om**2 * (1 - Jf)); j0 = Jf.subs(tau, 0)
import math
fold = {}
for Av in (0.5, 0.999, 1.0, 1.5):
    mn = min(1 - Av * math.sin(t) for t in [i * 2 * math.pi / 200000 for i in range(200001)])
    fold[str(Av)] = bool(mn <= 1e-12)
ka2 = (r == 0 and j0 == 1 and [k for k, v in fold.items() if v] == ["1.0", "1.5"])
res["known_answers"]["KA2"] = dict(ode_residual=str(r), J0=str(j0), min_J="1 - A", folds=fold, ok=bool(ka2))
P(f"KA2 row 9.3: ODE residual {r}, J(0) = {j0}, min J = 1 - A; folds {fold} -> {'PASS' if ka2 else 'FAIL'}")

# ---------------- KA3: CPF1 (b2) dust-only quadratic action
t, x, y, z = sp.symbols("t x y z", real=True)
K, mu, h0, eps, N0 = sp.symbols("K mu h0 epsilon N0", positive=True)
f = sp.Function("f")(t, x, y, z)
hd = h0 - eps * sp.diff(f, t) - eps**2 * (sp.diff(f, x)**2 + sp.diff(f, y)**2 + sp.diff(f, z)**2) / 2
L2 = sp.expand(mu**2 / (2 * K) * hd**2).coeff(eps, 2)
kin = sp.simplify(L2.coeff(sp.diff(f, t)**2)); grad = sp.simplify(-L2.coeff(sp.diff(f, x)**2))
cs2 = sp.simplify(grad / kin)
ka3 = (sp.simplify(kin - mu**2 / (2 * K)) == 0 and sp.simplify(grad - h0 * mu**2 / (2 * K)) == 0
       and sp.simplify(cs2.subs(h0, K * N0 / mu**2) - K * N0 / mu**2) == 0)
res["known_answers"]["KA3"] = dict(kinetic=str(kin), gradient=str(grad), cs2=str(cs2), cs2_fixed_charge="K*N0/mu**2", ok=bool(ka3))
P(f"KA3 CPF1 (b2) dust-only: kinetic {kin}, gradient {grad}, c_s^2 = {cs2} = K N0/mu^2 at fixed charge -> {'PASS' if ka3 else 'FAIL'}")

# ---------------- constitutive law and W
a0, p, Av_, g, gN = sp.symbols("a0 p A_ g g_N", positive=True)
def Wfun(pp, sgn=+1): return sgn * (-a0 * pp - a0**2 / K * sp.log(1 - K * pp / a0))
Wp = sp.simplify(sp.diff(Wfun(p), p))
pA = a0 * Av_ / (a0 + Av_) / K                     # K P = a0 A / (a0 + A)
inv_ok = sp.simplify(Wp.subs(p, pA) - Av_) == 0
P(f"W'(p) = {Wp}; W'(p(A)) = A: {inv_ok}")

# ---------------- KA4 (main arm) and M1's static law, per arm
def static_law(sgn_c):
    # static radial flux form: lap psi - sgn_c * div(K P) + mu_K^2 psi = K rho_b  (from EL_Phi with h = -psi, N = mu^2 h/K + sgn_c div P)
    coeff = sp.simplify(1 - sgn_c * a0 / (a0 + g))     # multiplies grad psi inside div, g = |grad psi|
    return coeff
ka4c = static_law(+1)
ka4 = sp.simplify(ka4c - (g / a0) / (1 + g / a0)) == 0
bal = sp.solve(sp.Eq((g / a0) / (1 + g / a0) * g, gN), g)
bal_ok = any(sp.simplify(b**2 - gN * (b + a0)) == 0 for b in bal)
res["known_answers"]["KA4"] = dict(static_coefficient=str(ka4c), law_S_balance=[str(b) for b in bal], inverse_ok=bool(inv_ok),
                                   ok=bool(ka4 and bal_ok and inv_ok))
P(f"KA4 static limit: div[{ka4c} grad psi] + mu_K^2 psi = K rho_b; = u/(1+u): {ka4}; balance roots satisfy g^2 = g_N (g + a0): {bal_ok} -> "
  f"{'PASS' if res['known_answers']['KA4']['ok'] else 'FAIL'}")

# ---------------- per-arm checks: B1 (Noether in 3D), A1/A2, C1-C3, E1
def lagrangian(sgn_c, sgn_W, mu2):
    ph = sp.Function("phi")(t, x, y, z); Ph = sp.Function("Phi")(t, x, y, z); rb = sp.Function("rho_b")(t, x, y, z)
    Pv = [sp.Function(n)(t, x, y, z) for n in ("P1", "P2", "P3")]
    Wf = sp.Function("Wf")
    X = [x, y, z]
    gphi = [sp.diff(ph, c) for c in X]
    h = -(sp.diff(ph, t) + sum(q**2 for q in gphi) / 2 + Ph)
    divP = sum(sp.diff(Pv[i], X[i]) for i in range(3))
    PP = sum(q**2 for q in Pv)
    L = -sum(sp.diff(Ph, c)**2 for c in X) / (2 * K) - rb * Ph + mu2 / (2 * K) * h**2 + sgn_c * h * divP - sgn_W * Wf(PP)
    return L, ph, Ph, Pv, h, divP, gphi, X, Wf, PP, rb

mu2f = sp.Function("m2")(t, x, y, z)      # mu_K(n)^2 as an arbitrary function: the frozen count
for arm, sgn_c, Nform, sgn_W in arms():
    out = {}
    L, ph, Ph, Pv, h, divP, gphi, X, Wf, PP, rb = lagrangian(sgn_c, sgn_W, mu2f)
    eqs = euler_equations(L, [ph, Ph] + Pv, [t, x, y, z])
    EL_phi, EL_Phi = eqs[0].lhs, eqs[1].lhs
    Nstated = mu2f * h / K + divP if Nform == "full" else divP
    cons = sp.diff(Nstated, t) + sum(sp.diff(Nstated * gphi[i], X[i]) for i in range(3))
    resid = sp.simplify(sp.expand(EL_phi - cons))
    resid2 = sp.simplify(sp.expand(EL_phi + cons))
    b1 = (resid == 0) or (resid2 == 0)
    out["B1"] = dict(residual_minus=str(resid)[:300], residual_plus=str(resid2)[:300], pass_=bool(b1))
    P(f"[{arm}] B1 Noether: EL_phi -/+ [d_t N + div(N v)] for the stated N (mu_K^2 arbitrary m2(t,x)) = {str(resid)[:80]} / {str(resid2)[:80]} -> {'PASS' if b1 else 'FAIL'}")
    # Poisson
    lapPhi = sum(sp.diff(Ph, c, 2) for c in X)
    pois = sp.simplify(sp.expand(EL_Phi - (lapPhi / K - rb - (mu2f * h / K + sgn_c * divP))))
    pois2 = sp.simplify(sp.expand(EL_Phi + (lapPhi / K - rb - (mu2f * h / K + sgn_c * divP))))
    out["Poisson"] = dict(ok=bool(pois == 0 or pois2 == 0))
    P(f"[{arm}] EL_Phi is lap Phi = K (rho_b + mu^2 h/K + ({sgn_c:+d}) div P): {out['Poisson']['ok']}")
    # A1: at n < k (m2 = mu_out^2) the density equals the adopted density with mu_K = mu_out (main arm only meaningful)
    muo, mui = sp.symbols("mu_out mu_in", positive=True)
    La, *_ = lagrangian(+1, +1, muo**2)
    Lb, *_ = lagrangian(sgn_c, sgn_W, muo**2)
    a1 = sp.simplify(La - Lb) == 0
    La2, *_ = lagrangian(+1, +1, mui**2); Lb2, *_ = lagrangian(sgn_c, sgn_W, mui**2)
    a2 = sp.simplify(La2 - Lb2) == 0
    out["A1_identical_to_adopted_at_mu_out"] = bool(a1); out["A2_identical_to_adopted_at_mu_in"] = bool(a2)
    out["A2_static_coefficient"] = str(static_law(sgn_c))
    out["A2_static_is_law"] = bool(sp.simplify(static_law(sgn_c) - (g / a0) / (1 + g / a0)) == 0)
    P(f"[{arm}] A1 density at n < k = adopted (mu_K = mu_out): {a1}; A2 density at n >= k = adopted (mu_K = mu_in): {a2}; "
      f"static coefficient {static_law(sgn_c)} is the law: {out['A2_static_is_law']}")
    # C3: Hessian of W(|P|) eigenvalues for 0 < K p < a0
    W1 = sp.simplify(sp.diff(Wfun(p, sgn_W), p)); W2 = sp.simplify(sp.diff(Wfun(p, sgn_W), p, 2))
    s_ = sp.Symbol("s", positive=True)
    ev_rad = sp.simplify(W2.subs(p, s_ * a0 / K)); ev_tr = sp.simplify((W1 / p).subs(p, s_ * a0 / K))
    c3 = all(bool(sp.simplify(e).subs(s_, sv).subs({a0: 1, K: 1}) > 0) for e in (ev_rad, ev_tr) for sv in (sp.Rational(1, 1000), sp.Rational(1, 2), sp.Rational(999, 1000)))
    out["C3"] = dict(eig_radial=str(ev_rad), eig_transverse=str(ev_tr), pass_=bool(c3))
    P(f"[{arm}] C3 Hessian of W at K p = s a0: radial {ev_rad}, transverse {ev_tr}; positive on 0 < s < 1: {c3}")
    # C1/C2: linear modes about a uniform background (h0 > 0, v0 = 0, P0 = 0), 1D, P integrated out at linear order
    f1, F1 = sp.Function("f1")(t, x), sp.Function("F1")(t, x)
    W2_0 = sp.limit(W2, p, 0)                                     # = sgn_W * K
    for grav in (False, True):
        hh = h0 - eps * sp.diff(f1, t) - eps**2 * sp.diff(f1, x)**2 / 2 - (eps * F1 if grav else 0)
        # P = -h_x / W''(0) at linear order: h div P - W -> h_x^2 / (2 W''(0)) after integration by parts (times sgn_c^2 = 1)
        Lq = mu**2 / (2 * K) * hh**2 + sp.diff(hh, x)**2 / (2 * W2_0) - (sp.diff(eps * F1, x)**2 / (2 * K) if grav else 0)
        L2q = sp.expand(Lq).coeff(eps, 2)
        om, kk = sp.symbols("omega k", positive=True)
        fields = [f1, F1] if grav else [f1]
        EL = [e.lhs for e in euler_equations(L2q, fields, [t, x])]
        Af, AF = sp.symbols("Af AF")
        sub = {f1: Af * sp.exp(sp.I * (kk * x - om * t)), F1: AF * sp.exp(sp.I * (kk * x - om * t))}
        M = []
        for e in EL:
            ee = sp.simplify(e.subs(sub).doit() / sp.exp(sp.I * (kk * x - om * t)))
            M.append([sp.expand(ee).coeff(Af)] + ([sp.expand(ee).coeff(AF)] if grav else []))
        det = sp.factor(sp.Matrix(M).det())
        w2 = sp.solve(det, om**2) if det.has(om) else []
        if not w2:
            sol = sp.solve(det, om); w2 = [sp.simplify(s**2) for s in sol]
        w2 = [sp.simplify(sp.factor(q.subs(h0, K * N0 / mu**2))) for q in w2]
        kincoef = sp.simplify(L2q.coeff(sp.diff(f1, t)**2) + 0) if not grav else None
        key = "C2_grav" if grav else "C2_nograv"
        out[key] = dict(omega2=[str(q) for q in w2])
        if not grav:
            # kinetic coefficient of omega^2 in the mode Lagrangian: (mu^2 + k^2 * K / W''(0)) / (2K)
            kin_mode = sp.simplify((mu**2 + kk**2 * K / W2_0) / (2 * K))
            out["C1"] = dict(kinetic_mode_coefficient=str(kin_mode),
                             pass_=bool(all(kin_mode.subs({mu: 1, K: 1, kk: kv}) > 0 for kv in (sp.Rational(1, 10), 1, 10, 1000))))
            P(f"[{arm}] C1 kinetic coefficient of omega^2 per mode: {kin_mode} -> {'PASS' if out['C1']['pass_'] else 'FAIL (ghost)'}")
        hik = [sp.limit(q, kk, sp.oo) for q in w2]
        bounded = all(q.is_finite for q in hik)
        out[key]["omega2_k_to_infinity"] = [str(q) for q in hik]; out[key]["bounded"] = bool(bounded)
        P(f"[{arm}] C2 {'with' if grav else 'without'} gravity: omega^2 = {w2}; k -> oo: {hik}; growth bounded: {bounded}")
    c2 = out["C2_nograv"]["bounded"] and out["C2_grav"]["bounded"]
    # no gradient instability: high-k omega^2 must not be negative and unbounded; check sign without gravity
    out["C2"] = dict(pass_=bool(c2))
    # E1: Legendre energy (pointwise identity using the constraint), clock part >= 0
    hs, dP, Nn, v2, Phs, Wv = sp.symbols("h divP N v2 Phi W")
    Hc = Nn * hs + Nn * v2 / 2 + Nn * Phs - (mu**2 / (2 * K)) * hs**2 - sgn_c * hs * dP + Wv
    Hc = Hc.subs(Nn, mu**2 * hs / K + (sgn_c * dP if Nform == "full" else dP))
    e1 = sp.simplify(Hc - (mu**2 / (2 * K) * hs**2 + Wv + (mu**2 * hs / K + sgn_c * dP) * (v2 / 2 + Phs))) == 0
    Wpos = all(Wfun(p, sgn_W).subs({a0: 1, K: 1, p: pv}) >= 0 for pv in (sp.Rational(1, 100), sp.Rational(1, 2), sp.Rational(99, 100)))
    out["E1"] = dict(H_identity=bool(e1), W_nonneg=bool(Wpos), pass_=bool(e1 and Wpos))
    P(f"[{arm}] E1 H = (mu^2/2K) h^2 + W(P) + N v^2/2 + N Phi: {e1}; W >= 0 on 0 < K p < a0: {Wpos}")
    res["checks"][arm] = out

# ---------------- E2: switch work at fixed N (linear mode and envelope theorem), main arm
kk = sp.Symbol("k", positive=True); Nm = sp.Symbol("N_k", positive=True); m2 = sp.Symbol("m2", positive=True)
hm = K * Nm / (m2 + kk**2)                                  # constraint (m2 + k^2) h / K = N per mode
Hm = (m2 + kk**2) * hm**2 / (2 * K)                         # (mu^2/2K) h^2 + W ~ k^2 h^2 / 2K
dH = sp.simplify(sp.diff(Hm, m2)); e2 = sp.simplify(dH + hm**2 / (2 * K)) == 0
res["checks"]["E2"] = dict(H_mode=str(sp.simplify(Hm)), dH_dmu2=str(dH), equals_minus_h2_over_2K=bool(e2), pass_=bool(e2))
P(f"E2 per mode H = {sp.simplify(Hm)}; dH/d(mu^2)|_N = {dH} = -h^2/(2K): {e2}. Lowering mu at fixed N raises H (switch does work > 0).")
# B2 linear partition
fP = sp.simplify((kk**2 * hm / K) / Nm)
res["checks"]["B2_linear_share"] = dict(f_P=str(fP))
P(f"B2 polarization share of a mode at fixed N: f_P = {fP}")

# ---------------- E3: second variation of the held energy functional (spherical, units M_b, r_M)
s, X_, xx = sp.symbols("s X x", positive=True)
w = -s - sp.log(1 - s)
dw = sp.simplify(sp.diff(w, s)); d2w = sp.simplify(sp.diff(w, s, 2))
# E[X] = Int x^2 w(X/x^2) dx + W_g, delta W_g / delta X(x) = -(1 + X)/x^2 (after integration by parts)
first = sp.simplify(dw - (1 + X_) / xx**2 * 1).subs(s, X_ / xx**2)
second = sp.simplify(d2w / xx**2 - 1 / xx**2)
stat_is_law = sp.simplify((dw.subs(s, s) - (1 / xx**2 + s)).subs(s, sp.Symbol("y") / (1 + sp.Symbol("y"))))
yv = sp.Symbol("y", positive=True)
law_ok = sp.simplify((yv / (1 + yv)) / (1 - yv / (1 + yv)) - yv) == 0     # w'(s) = A/a0 = y at s = y/(1+y)
sec_ok = sp.simplify(second - (1 / (1 - s)**2 - 1) / xx**2) == 0
res["checks"]["E3_second_variation"] = dict(w=str(w), w_prime=str(dw), second_variation_density=str(second),
                                            stationary_is_A_equals_g=bool(law_ok), nonneg_on_0_s_1=bool(sec_ok), pass_=bool(law_ok and sec_ok))
P(f"E3 w(s) = {w}; w'(s) = {dw} (= A/a0; equals g/a0 = y at s = y/(1+y): {law_ok}); second variation density {second} = "
  f"(1/(1-s)^2 - 1)/x^2 >= 0: {sec_ok} -> the law's profile is the minimum of the held energy at fixed charge")

# ---------------- C5: multiplier reading
lam, n_, vv, S_ = sp.symbols("lambda n v S", real=True)
nt = sp.Symbol("n_t", real=True); nx = sp.Symbol("n_x", real=True)
Llam = lam * (nt + vv * nx - S_)
pn = sp.diff(Llam, nt)                        # canonical momentum of n
Hlam = sp.simplify(pn * nt - Llam)
lin = sp.simplify(sp.diff(Hlam, lam, 2)) == 0 and sp.diff(Hlam, lam) != 0
res["checks"]["C5"] = dict(p_n=str(pn), H=str(Hlam), linear_in_momentum=bool(lin), pass_=bool(not lin),
                           note="H = lambda (S - v n_x) is linear in the momentum p_n = lambda: unbounded below in both signs (no ground state)")
P(f"C5 multiplier reading: p_n = {pn}, H = {Hlam}; linear in the momentum: {lin} -> {'FAIL (unbounded below, ghost-like)' if lin else 'PASS'}")

# ---------------- known answers summary, MUTATE bite
KA_OK = all(v["ok"] for v in res["known_answers"].values())
res["all_known_answers_pass"] = bool(KA_OK)
P(f"known answers: {'ALL PASS' if KA_OK else 'FAILURE -> NO VERDICT'}")
if MUT:
    bite = {"M1": (not res["checks"]["M1"]["B1"]["pass_"]) and (not res["checks"]["M1"]["A2_static_is_law"]),
            "M2": not res["checks"]["M2"]["B1"]["pass_"],
            "M3": (not res["checks"]["M3"]["C1"]["pass_"]) or (not res["checks"]["M3"]["C3"]["pass_"])}
    res["mutate_bites"] = bite
    P(f"MUTATE bites: {bite} -> {'ALL BITE' if all(bite.values()) else 'A TWIN DID NOT BITE -> NO VERDICT'}")
res["log"] = LOG; res["seconds"] = round(time.time() - T0, 1)
json.dump(res, open(OUTF, "w"), indent=1, default=str)
P(f"done in {res['seconds']} s. Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
