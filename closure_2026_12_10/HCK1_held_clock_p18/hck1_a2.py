"""HCK1 A2: P18M health H2 (Dirac analysis) and H1 (switch junction). Frozen criteria FROZEN_CRITERIA_A2.md.
Steps S1-S5 as named there. MUTATE (env HCK1A2_MUTATE=1): switch overshoot s = 2 in S1."""
import os, json, sympy as sp

MUT = os.environ.get("HCK1A2_MUTATE") == "1"
out = {"mutate": MUT}
def say(*a):
    print(*a, flush=True)

# ---------------------------------------------------------------- S1 mechanical Dirac algorithm
say("== S1 mechanical reduction: L = a(td-1)^2 - s a(tpd-1)^2 + s lam (t - tp)")
a = sp.symbols("a", positive=True)
s = sp.Integer(2) if MUT else sp.symbols("s", positive=True)
t, tp, lam, p, pp, pl, td, tpd, u = sp.symbols("tau taup lam p pp plam taud taupd u", real=True)
L = a*(td-1)**2 - s*a*(tpd-1)**2 + s*lam*(t-tp)
pv, ppv = sp.diff(L, td), sp.diff(L, tpd)
vel = sp.solve([sp.Eq(p, pv), sp.Eq(pp, ppv)], [td, tpd], dict=True)[0]
H = sp.simplify((p*td + pp*tpd - L).subs(vel))
say("H =", sp.expand(H))
q, P = [t, tp, lam], [p, pp, pl]
def PB(F, G):
    return sp.simplify(sum(sp.diff(F, q[i])*sp.diff(G, P[i]) - sp.diff(F, P[i])*sp.diff(G, q[i]) for i in range(3)))
HT = H + u*pl   # total Hamiltonian, u the multiplier of the primary constraint p_lam = 0
# Dirac chain, written out: phi1 primary; each next one is the time derivative reduced by positive factors
phi = [pl, t - tp, s*p + pp, lam]
dots = [sp.factor(PB(c, HT)) for c in phi]
for k, (c, d) in enumerate(zip(phi, dots)):
    say(f"  phi{k+1} = {c}:  d/dt = {d}")
# phi1' = s phi2; phi2' = phi3/(2 a s); phi3' = s (s - 1) lam -> phi4 = lam iff s != 1; phi4' = u fixes u = 0
chain = phi if sp.simplify(s - 1) != 0 else phi[:3]
cons_dot = [str(d) for d in dots]
out["S1_H"] = str(sp.expand(H)); out["S1_chain"] = [str(c) for c in chain]; out["S1_dots"] = cons_dot
n = len(chain)
M = sp.Matrix(n, n, lambda i, j: PB(chain[i], chain[j]))
say("bracket matrix =", M.tolist(), " det =", sp.factor(M.det()), " rank =", M.rank())
out["S1_bracket"] = str(M.tolist()); out["S1_det"] = str(sp.factor(M.det()))
n_second = M.rank(); n_first = n - n_second
dof = sp.Rational(6 - 2*n_first - n_second, 2)
say(f"constraints {n}: first class {n_first}, second class {n_second}, dof {dof}")
out["S1_classes"] = {"n": n, "first": n_first, "second": n_second, "dof": str(dof)}
# H on the constraint surface
surf = sp.solve(chain, [pl, t, pp, lam][:n], dict=True)[0]
Hs = sp.factor(sp.simplify(H.subs(surf)))
say("H on surface =", Hs)
out["S1_H_surface"] = str(Hs)
# reduced kinetic coefficient: substitute tp = t, tpd = td into L (holonomic constraint), coefficient of td^2
Lred = sp.expand(L.subs({tp: t, tpd: td}))
kin = sp.factor(Lred.coeff(td, 2))
say("reduced Lagrangian =", sp.factor(Lred), " kinetic coefficient =", kin)
out["S1_kin"] = str(kin)
# Lean's vector field is Hamilton's
VF = {"td": p/(2*a) + 1, "tpd": 1 - pp/(2*s*a), "pdot": s*lam, "ppdot": -s*lam, "pldot": s*(t-tp)}
chk = [sp.simplify(sp.diff(H, p) - VF["td"]), sp.simplify(sp.diff(H, pp) - VF["tpd"]),
       sp.simplify(-sp.diff(H, t) - VF["pdot"]), sp.simplify(-sp.diff(H, tp) - VF["ppdot"]),
       sp.simplify(-sp.diff(H, lam) - VF["pldot"])]
say("Lean vector field = symplectic gradient of H:", all(c == 0 for c in chk))
out["S1_lean_vf_ok"] = all(c == 0 for c in chk)

if MUT:
    word = "GHOST (reduced clock kinetic coefficient negative)" if (kin.subs(a, 1) < 0) else "no ghost"
    say("MUTATE s = 2:", word); out["MUTATE_word"] = word
    json.dump(out, open("hck1_a2_MUTATE.json", "w"), indent=1); raise SystemExit

# K1: at s = 1 the chain (redo with s = 1 literally) and lambda free
say("== K1: s = 1 literally")
s1 = 1
L1 = a*(td-1)**2 - a*(tpd-1)**2 + lam*(t-tp)
v1 = sp.solve([sp.Eq(p, sp.diff(L1, td)), sp.Eq(pp, sp.diff(L1, tpd))], [td, tpd], dict=True)[0]
H1 = sp.expand((p*td + pp*tpd - L1).subs(v1))
c1, c2, c3 = pl, t - tp, p + pp
d1, d2, d3 = PB(c1, H1 + u*pl), PB(c2, H1 + u*pl), PB(c3, H1 + u*pl)
say("H(s=1) =", H1, "; d/dt:", d1, "|", sp.factor(d2), "|", d3)
M1 = sp.Matrix(3, 3, lambda i, j: PB([c1, c2, c3][i], [c1, c2, c3][j]))
say("brackets(s=1) =", M1.tolist())
H1s = sp.simplify(H1.subs({tp: t, pp: -p}))
say("H on surface (s=1) =", H1s, "; lambda appears in d/dt chain:", any(sp.sympify(x).has(lam) for x in [d3]))
k1 = (d3 == 0) and M1 == sp.zeros(3, 3) and H1s == 0
say("K1 (first class, lambda undetermined, H weakly 0):", k1)
out["K1"] = {"H": str(H1), "dots": [str(d1), str(d2), str(d3)], "brackets_zero": M1 == sp.zeros(3, 3),
             "H_surface": str(H1s), "pass": bool(k1)}
# gauge generators at s = 1
eps = sp.symbols("eps")
gshift = sp.simplify(H1.subs({t: t+eps, tp: tp+eps}) - H1)
lshift = sp.factor(H1.subs(lam, lam+eps) - H1)
say("H change under tau, tau' -> +eps:", gshift, "; under lam -> +eps:", lshift, "(a multiple of phi2)")
out["gauge"] = {"tau_shift": str(gshift), "lam_shift": str(lshift)}

# ---------------------------------------------------------------- S2 field level ADM
say("== S2 field level ADM, general f, symbolic N, N^i, h^ij")
N = sp.symbols("N", positive=True)
Ni = sp.symbols("N1:4", real=True)
hs = sp.symbols("h11 h12 h13 h22 h23 h33", real=True)
hinv = sp.Matrix([[hs[0], hs[1], hs[2]], [hs[1], hs[3], hs[4]], [hs[2], hs[4], hs[5]]])
sqh = sp.symbols("sqrth", positive=True)
ti = sp.symbols("t1:4", real=True); tpi = sp.symbols("tp1:4", real=True)
sS = sp.symbols("s", positive=True)
f = sp.Function("f")
def Xof(vd, gr):
    g = sp.Matrix(gr)
    return (vd - sum(Ni[i]*gr[i] for i in range(3)))**2/N**2 - (g.T*hinv*g)[0]
X = Xof(td, ti); Xp = Xof(tpd, tpi)
Lf = N*sqh*f(X); Lm = -sS*N*sqh*f(Xp)          # (lambda term has no derivatives: no momentum, no flux)
pi_ = sp.diff(Lf, td); pip = sp.diff(Lm, tpd)
surfS = {tpd: td, **{tpi[i]: ti[i] for i in range(3)}}
i_ok = sp.simplify((sS*pi_ + pip).subs(surfS)) == 0
Hden = pi_*td + pip*tpd - Lf - Lm
Hf = pi_*td - Lf
ii_ok = sp.simplify((Hden - (1 - sS)*Hf).subs(surfS)) == 0
# momentum constraint contribution: H_i = pi tau_i + pi' tau'_i
iii_ok = sp.simplify((pi_*ti[0] + pip*tpi[0] - (1 - sS)*pi_*ti[0]).subs(surfS)) == 0
# spatial EL fluxes dL/d(tau_i) + dL/d(tau'_i) at s = 1
iv_ok = all(sp.simplify((sp.diff(Lf, ti[k]) + sp.diff(Lm, tpi[k])).subs(surfS).subs(sS, 1)) == 0 for k in range(3))
# velocity-recovery (the constraint {phi2, H} = v(pi) - v(-pi'/s)): d(pi)/d(taud) of the mirror is -s times f's
v_ok = sp.simplify((sp.diff(pip, tpd) + sS*sp.diff(pi_, td)).subs(surfS)) == 0
say("(i) s pi + pi' = 0 on the surface:", i_ok)
say("(ii) clock-pair Hamiltonian density = (1 - s) x f's:", ii_ok)
say("(iii) momentum-constraint density = (1 - s) x f's:", iii_ok)
say("(iv) spatial EL fluxes cancel at s = 1:", iv_ok)
say("(v) Hessians: mirror = -s x f's on the surface:", v_ok)
out["S2"] = {"i": bool(i_ok), "ii": bool(ii_ok), "iii": bool(iii_ok), "iv": bool(iv_ok), "v": bool(v_ok)}

# ---------------------------------------------------------------- S3 reduced action equivalence (flat, 1+1 with gradient)
say("== S3 full vs reduced Euler-Lagrange equations (flat 1+1, f = mu^2 (Q-1)^2/(2K))")
T, Z = sp.symbols("T Z", real=True)
mu, K = sp.symbols("mu K", positive=True)
s3 = sp.symbols("s3", positive=True)
tau = sp.Function("tau")(T, Z); taup = sp.Function("taup")(T, Z); lamf = sp.Function("lam")(T, Z)
def fQ(fn):
    Xv = sp.diff(fn, T)**2 - sp.diff(fn, Z)**2
    return mu**2*(sp.sqrt(Xv) - 1)**2/(2*K)
from sympy.calculus.euler import euler_equations
Lfull = fQ(tau) - s3*fQ(taup) + s3*lamf*(tau - taup)
eqs = euler_equations(Lfull, [tau, taup, lamf], [T, Z])
Lred3 = (1 - s3)*fQ(tau)
eqr = euler_equations(Lred3, [tau], [T, Z])[0]
Etau, Etaup, Elam = [e.lhs - e.rhs for e in eqs]
# lambda from tau''s equation; substitute tau' = tau
lam_sol = sp.solve(Etaup, lamf)[0]
on = lambda e: sp.simplify(e.subs(lamf, lam_sol).subs(taup, tau).doit())
s3_ok = sp.simplify(on(Etau) - (eqr.lhs - eqr.rhs)) == 0
say("tau's full equation with lambda from tau''s, at tau' = tau, equals the reduced equation:", s3_ok)
say("lambda's equation:", sp.simplify(Elam/s3), "= 0")
out["S3"] = bool(s3_ok)

# ---------------------------------------------------------------- S4 energy
say("== S4 energy along n of f(Q)")
Qs, aa = sp.symbols("Q aa", positive=True)
LK = aa*(Qs - 1)**2
rho = sp.factor(-LK + Qs*sp.diff(LK, Qs))
say("rho_K = -L_K + Q L_K' =", rho, "; min over Q >= 0:", sp.minimum(rho, Qs, sp.Interval(0, sp.oo)))
out["S4"] = {"rho_K": str(rho), "min": str(sp.minimum(rho, Qs, sp.Interval(0, sp.oo)))}

# ---------------------------------------------------------------- S5 junction (step switch, class W)
say("== S5 junction, step switch s = Theta(Psi - Psi_c), Psi class W")
# (J1) boundary terms: tau's kinetic term on both sides, tau' inside; with tau' = tau at Sigma the coefficient of
# delta tau on Sigma is -2 f'(X) d_N tau |_out (the inside pieces cancel since X' = X inside).
fp = sp.diff(LK, Qs)/(2*Qs)          # df/dX with X = Q^2
say("(J1) outside condition f'(X) d_N tau = 0 with f'(X) =", sp.factor(fp), "-> Q = 1 or d_N tau = 0")
# (J2) layer: ds/dfield = delta(Psi - Psi_c) dPsi/dfield multiplies (-f(X') + lam (tau - tau')) -> -f(X)|_Sigma
say("(J2) layer strength -L_K|_Sigma =", -LK, "; zero iff Q = 1:", sp.solve(LK, Qs))
# (J3) normal stress of T^Q at Sigma: N^m T_mn = N_n L_K + Q L_K' (N.n) n_n; N spacelike, n timelike, independent
c_N, c_n = LK, Qs*sp.diff(LK, Qs)
say("(J3) N_n coefficient", c_N, ", n_n coefficient", sp.factor(c_n), "x (N.n); both zero iff Q = 1:",
    sp.solve([c_N, c_n], Qs))
out["S5"] = {"fprime_X": str(sp.factor(fp)), "layer": str(-LK), "normal_stress": [str(c_N), str(sp.factor(c_n))]}
# (J4) layer size, Sun at L*, information only (c = 1 units -> SI): rho_E = mu^2 c^4 (Q-1)^2/(8 pi G); Q - 1 ~ -GM/(c^2 L*)
G_, c_, Msun, pc, Mpc = 6.674e-11, 2.998e8, 1.989e30, 3.0857e16, 3.0857e22
for name, Ls, mc, mt in [("canonical", 21.7*pc, 8.890e6, 1.00), ("alt", 22.9*pc, 8.889e6, 0.765)]:
    for br, m in [("constant", mc/Mpc), ("CTS1 upper", mt/Mpc)]:
        dq = G_*Msun/(c_**2*Ls)
        rhoE = m**2*c_**4*dq**2/(8*sp.pi.evalf()*G_)
        shellM = float(4*sp.pi.evalf()*Ls**3*rhoE/c_**2)
        say(f"(J4) {name} L* = {Ls/pc:.1f} pc, {br} mu = {m*Mpc:.3g}/Mpc: Q-1 = {dq:.3e}, L_K = {float(rhoE):.3e} J/m^3,"
            f" layer mass scale 4 pi L*^3 L_K/c^2 = {shellM:.3e} kg = {shellM/Msun:.3e} Msun")
        out.setdefault("J4", []).append({"footing": name, "branch": br, "dQ": dq, "LK_SI": float(rhoE),
                                         "shell_mass_Msun": shellM/Msun})

# ---------------------------------------------------------------- class C (switch from the clock)
say("== class C: Psi from the clock pair. At s = 1 the interior clock is pure gauge (K1 gauge shift);")
say("   Psi[tau] then changes under the gauge flow, so the set {Psi > Psi_c} is gauge-dependent: INCONSISTENT.")
out["classC"] = "INCONSISTENT (screened set depends on the gauge of the pure-gauge interior clock)"

json.dump(out, open("hck1_a2.json", "w"), indent=1, default=str)
say("done")
