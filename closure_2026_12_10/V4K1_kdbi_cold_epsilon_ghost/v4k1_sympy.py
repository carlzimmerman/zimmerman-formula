"""V4K1 item 2: the proposal's NR quadratic action, Phi integrated out, against the claim and two references.

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Builds L2 term by term from the proposal's NR terms (FROZEN_CRITERIA item 2), one Fourier mode, amplitudes real
(the cross term is between Phi and xi_t, which share a phase), K = 4 pi G.
"""
import sympy as sp

LOG = []
def out(s=""):
    print(s); LOG.append(str(s))

K, k, mu, eps, rho0, c, qm, rs, Phi, xit, xi, db = sp.symbols(
    "K k mu epsilon rho_0 c q_max rho_star Phi xi_t xi delta_rho_b", real=True)
X = sp.symbols("x", positive=True)

out("# V4K1 sympy (v4k1_sympy.py). Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.")

# --- the DBI pieces from P_DBI(q) = rho_* c^2 q_max (1 - sqrt(1 - q^2/q_max^2))
q = sp.symbols("q", positive=True)
P = rs * c**2 * qm * (1 - sp.sqrt(1 - q**2 / qm**2))
P1 = sp.simplify(sp.diff(P, q)); P2 = sp.simplify(sp.diff(P, q, 2))
rhoP = sp.simplify((P1 / c**2).subs(q, X * qm))
cs2 = sp.simplify((P1 / P2).subs(q, X * qm) * c**2 / c**2)
out(f"rho_P = P'(q)/c^2 at q = x q_max: {rhoP}   (claim: rho_* x/sqrt(1-x^2)) -> "
    f"{'MATCH' if sp.simplify(rhoP - rs * X / sp.sqrt(1 - X**2)) == 0 else 'DIFF'}")
out(f"c_s^2 / c^2 = P'/(P'' c^2)... P'/P'' = {sp.factor(sp.simplify((P1 / P2).subs(q, X * qm)))}  (= q_max x (1-x^2))")
w = sp.symbols("w", positive=True)
cs2_w = sp.simplify((qm * X * (1 - X**2)).subs(X, w / sp.sqrt(1 + w**2)))
out(f"in w = rho_P/rho_*: c_s^2/c^2 = {cs2_w}  (DBI1 cs2B2 / c^2 = q w/(1+w^2)^(3/2)) -> "
    f"{'MATCH' if sp.simplify(cs2_w - qm * w / (1 + w**2)**sp.Rational(3, 2)) == 0 else 'DIFF'}")
# P'' c^-4 = rho_0 / c_s^2 at the background: mu^2 = K rho_0/c_s^2
P2_over_c4 = sp.simplify((P2 / c**4).subs(q, X * qm))
out(f"P''/c^4 = {P2_over_c4};  rho_P/c_s^2 = {sp.simplify(rhoP / (qm * X * (1 - X**2) * c**2))} -> "
    f"{'EQUAL' if sp.simplify(P2_over_c4 - rhoP / (qm * X * (1 - X**2) * c**2)) == 0 else 'DIFF'}  (so mu^2 = K rho_0/c_s^2)")

# --- L2 assembled (mode amplitudes; dQ = Phi - xi_t)
dQ = Phi - xit
L_EH = -(k**2) * Phi**2 / (2 * K)                      # -|grad Phi|^2 / (8 pi G)
L_AQ = (1 - eps) * k**2 * dQ**2 / (2 * K)              # (1-eps) a0^2/(8 pi G) W (s - F(s)), s -> |grad Q|^2/a0^2, s - F ~ s
L_P2 = mu**2 * dQ**2 / (2 * K)                         # P''/(2 c^4) dQ^2 = (rho_0/c_s^2) dQ^2/2
L_P1 = -rho0 * k**2 * xi**2 / 2                        # P'/c^2 * (-|grad xi|^2/2) = -rho_0 |grad xi|^2/2
L_b = -db * Phi                                        # baryon source
L2 = L_EH + L_AQ + L_P2 + L_P1
out("\nL2 = -k^2 Phi^2/2K + (1-eps) k^2 (Phi - xi_t)^2/2K + mu^2 (Phi - xi_t)^2/2K - rho_0 k^2 xi^2/2")
a_coef = sp.simplify(2 * K * sp.Poly(sp.expand(L2), Phi).coeff_monomial(Phi**2))
out(f"Phi's net coefficient a = {sp.factor(a_coef)}   (eps = 0: {sp.factor(a_coef.subs(eps, 0))}: the EH -k^2 cancels against the AQUAL +k^2)")
kin_pre = sp.simplify(2 * K * sp.Poly(sp.expand(L2), xit).coeff_monomial(xit**2))
out(f"G3 time-derivative coefficient before Phi is eliminated (x 2K): {sp.factor(kin_pre)}  (> 0 for eps < 1)")

# integrate out Phi (no baryons)
sol = sp.solve(sp.diff(L2, Phi), Phi)[0]
L2r = sp.simplify(L2.subs(Phi, sol))
A = sp.simplify(2 * K * sp.Poly(sp.expand(sp.together(L2r) * 1), xit).coeff_monomial(xit**2)) if False else None
L2r_num = sp.together(sp.expand(L2r))
A = sp.simplify(sp.diff(L2r, xit, 2) * K)              # coefficient in L = (1/2K) A xi_t^2 + ...
claimA = k**2 * (mu**2 + (1 - eps) * k**2) / (eps * k**2 - mu**2)
out(f"\nreduced xi_t coefficient (x 2K): {sp.factor(A)}")
out(f"claim: k^2 (mu^2 + (1-eps) k^2)/(eps k^2 - mu^2) -> {'REPRODUCED' if sp.simplify(A - claimA) == 0 else 'DIFFERS'}")
B = sp.simplify(sp.diff(L2r, xi, 2) * K)
out(f"xi coefficient (x 2K): {sp.factor(B)}  (claim -K rho_0 k^2) -> {'REPRODUCED' if sp.simplify(B + K * rho0 * k**2) == 0 else 'DIFFERS'}")
w2 = sp.simplify(-B / A)                               # A xi_tt = B xi -> omega^2 = -B/A
claim_w2 = K * rho0 * (eps * k**2 - mu**2) / (mu**2 + (1 - eps) * k**2)
out(f"omega^2 = {sp.factor(w2)} -> {'REPRODUCED' if sp.simplify(w2 - claim_w2) == 0 else 'DIFFERS'} (claim)")
out(f"eps = 0: omega^2 = {sp.factor(w2.subs(eps, 0))}: growth at every k, rate^2 <= K rho_0, -> K rho_0 mu^2/k^2 as k -> oo (bounded, no UV catastrophe)")
out(f"eps > 0: omega^2 = 0 at k^2 = mu^2/eps (k_J = mu/sqrt(eps)); reduced coefficient < 0 for k < k_J at EVERY eps (the claim's own eps = 2e-3 included)")

# references
out("\nReferences (same procedure):")
Lf = -(k**2) * Phi**2 / (2 * K) + mu**2 * dQ**2 / (2 * K) - rho0 * k**2 * xi**2 / 2     # plain self-gravitating barotropic fluid
solf = sp.solve(sp.diff(Lf, Phi), Phi)[0]; Lfr = sp.simplify(Lf.subs(Phi, solf))
Af = sp.simplify(sp.diff(Lfr, xit, 2) * K); wf = sp.simplify(-sp.simplify(sp.diff(Lfr, xi, 2) * K) / Af)
out(f"plain fluid: reduced coefficient {sp.factor(Af)} (< 0 for k < mu: the Jeans band), omega^2 = {sp.expand(wf.subs(mu**2, K*rho0/sp.Symbol('c_s')**2))}")
out(f"pressureless dust (mu -> oo): reduced coefficient -> {sp.limit(Af, mu, sp.oo)} (< 0 at EVERY k), omega^2 -> {sp.limit(wf, mu, sp.oo)}")
out("So the claim's ghost sign at eps = 0 is the sign ordinary dust coupled to Newtonian gravity has at every k: the")
out("reduced coefficient of the velocity potential after the Phi constraint is the Jeans (gravitational-instability) sign.")

# with baryons: kinetic (time-derivative) Hessian of the coupled system before and after eliminating Phi
eta, etat = sp.symbols("eta eta_t", real=True); rb = sp.symbols("rho_b", positive=True)
Lfull = L2 + rb * etat**2 / 2 - rb * k * eta * Phi     # baryon displacement eta: delta rho_b = -rho_b k eta (phase absorbed)
solb = sp.solve(sp.diff(Lfull, Phi), Phi)[0]; Lbr = sp.simplify(Lfull.subs(Phi, solb))
H = sp.Matrix([[sp.diff(Lbr, v1, v2) for v2 in (xit, etat)] for v1 in (xit, etat)])
out(f"\nwith baryons, velocity Hessian after eliminating Phi: diag-entries {sp.factor(H[0,0]*K)}/K, {sp.simplify(H[1,1])}; off {sp.simplify(H[0,1])}")
Hpre = sp.Matrix([[sp.diff(Lfull, v1, v2) for v2 in (xit, etat)] for v1 in (xit, etat)])
out(f"before eliminating Phi: {[sp.factor(e) for e in Hpre]} -> positive definite for eps < 1")

# W(T): T = O(delta^2), and s - F(s) vanishes on the background, so W enters at quartic order
s_ = sp.symbols("s", nonnegative=True); TV = sp.symbols("T_V", positive=True); tt = sp.symbols("tau")
F = s_ - 2 * sp.sqrt(s_) + 2 * sp.log(1 + sp.sqrt(s_))
ser = sp.series(s_ - F, s_, 0, 2).removeO()
out(f"\ns - F(s) near s = 0: {sp.simplify(ser)} + O(s^(3/2)): leading term s, so (1-eps) |grad Q|^2/2K is exact at quadratic order")
out(f"mu(x) = F'(x^2): {sp.simplify(sp.diff(F, s_).subs(s_, X**2))} (= x/(1+x)); mu_eps = 1 - (1-eps)(1 - mu) = "
    f"{sp.simplify(1 - (1 - eps) * (1 - X / (1 + X)))}")
out("W(T) multiplies (s - F(s)) = O(delta^2), and T = O(delta^2) on flat FRW slices: W - 1 = O(delta^2), so W(T) enters at O(delta^4).")
open(__file__.replace("v4k1_sympy.py", "v4k1_sympy.out"), "w").write("\n".join(LOG) + "\n")
