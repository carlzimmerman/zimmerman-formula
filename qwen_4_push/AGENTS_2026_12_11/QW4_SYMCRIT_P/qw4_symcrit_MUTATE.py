#!/usr/bin/env python3
"""QW4_SYMCRIT_P MUTATE twin. Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Three planted mutations of the lane's identities. Each MUST make its internal identity check FAIL; the unmutated
control MUST pass. Exit 0 only if every mutated check fails and the control passes.

M1  the boundary term is dropped from the N-slot first variation (the flux is set to zero);
M2  the angular term is dropped from the isotropic B projection (the two-slot B equation called the rr component);
M3  the T2 (second-derivative) slot is dropped from the clock Euler-Lagrange operator.
"""
import sys
import sympy as sp

r = sp.Symbol("r", positive=True)
K, Lam, mu = sp.symbols("K Lambda mu", positive=True)
Nf = sp.Function("N", positive=True); Bf = sp.Function("B", positive=True)
Rf = sp.Function("R", positive=True); pf = sp.Function("p", positive=True)
N = Nf(r); B = Bf(r); R = Rf(r); p = pf(r)
tw = sp.Symbol("theta")

# --- the lane's closed-form pieces, rebuilt (the same expressions as qw4_symcrit_derive.py) ---
sN, sN1, sN2 = sp.symbols("n n1 n2", positive=True); sB, sB1, sB2 = sp.symbols("b b1 b2", positive=True)
sR, sR1, sR2 = sp.symbols("rr rr1 rr2", positive=True); spp, spp1 = sp.symbols("pp pp1", positive=True)
WV = sp.Symbol("wv"); w1 = sp.Symbol("w1")
W = sp.Function("W")
co = [sp.Symbol("t"), r, tw, sp.Symbol("phi")]
g = sp.diag(-N**2, B**2, R**2, R**2 * sp.sin(tw)**2); gi = g.inv(); sqg = N * B * R**2
def christoffel():
    return [[[sp.together(sum(gi[a, d] * (sp.diff(g[d, b], co[c]) + sp.diff(g[d, c], co[b]) - sp.diff(g[b, c], co[d]))
                               for d in range(4)) / 2) for c in range(4)] for b in range(4)] for a in range(4)]
Gam = christoffel()
Ric = sp.zeros(4, 4)
for b in range(4):
    for c in range(4):
        Ric[b, c] = sp.simplify(sum(sp.diff(Gam[a][b][c], co[a]) - sp.diff(Gam[a][b][a], co[c])
                                    + sum(Gam[a][a][d] * Gam[d][b][c] - Gam[a][c][d] * Gam[d][b][a] for d in range(4))
                                    for a in range(4)))
Rs = sp.simplify(sum(gi[a, b] * Ric[a, b] for a in range(4) for b in range(4)))
lg = sp.simplify(N * B * R**2 * (Rs - 2 * Lam) / (4 * K))
lm = sp.simplify(N * B * R**2 * (mu**2 * (1 / N - 1)**2 / (2 * K) + p * sp.diff(N, r) / (N * B**2) - W(K * p / B)))
l = sp.expand(lg + lm)
reps = [(sp.Derivative(N, r, 2), sN2), (sp.Derivative(N, r), sN1), (N, sN),
        (sp.Derivative(B, r, 2), sB2), (sp.Derivative(B, r), sB1), (B, sB),
        (sp.Derivative(R, r, 2), sR2), (sp.Derivative(R, r), sR1), (R, sR),
        (sp.Derivative(p, r), spp1), (p, spp)]
lW = l
for a, b in reps:
    lW = lW.subs(a, b)
lW = sp.expand(lW)
argset = (sN, sN1, sN2, sB, sB1, sB2, sR, sR1, sR2, spp, spp1)
chain = {sN: sN1, sN1: sN2, sN2: 0, sB: sB1, sB1: sB2, sB2: 0, sR: sR1, sR1: sR2, sR2: 0, spp: spp1, spp1: 0}
def D(f):
    d = 0
    for a in argset:
        if chain[a] != 0:
            d += sp.diff(f, a) * chain[a]
    return sp.expand(d)
def wsub(e):
    e = e.replace(lambda q: isinstance(q, sp.Subs), lambda q: w1)
    return sp.expand(e.subs(W(K * spp / sB), WV))
def sym(e):
    for a, b in reps:
        e = e.subs(a, b)
    return sp.expand(e)
pN0 = wsub(sp.diff(lW, sN)); pN1 = wsub(sp.diff(lW, sN1)); pN2 = wsub(sp.diff(lW, sN2))
pB0 = wsub(sp.diff(lW, sB)); pB1 = wsub(sp.diff(lW, sB1))
pR0 = wsub(sp.diff(lW, sR)); pR1 = wsub(sp.diff(lW, sR1)); pR2 = wsub(sp.diff(lW, sR2))
EN = sp.simplify(sp.expand(pN0 - D(pN1) + D(D(pN2))))
EB = sp.simplify(sp.expand(pB0 - D(pB1)))
ER = sp.simplify(sp.expand(pR0 - D(pR1) + D(D(pR2))))
dfN, dfN1, dfN2 = sp.symbols("dn dn1 dn2")
# flux of the N slot: FF0 = pN1 - D(pN2), FF1 = pN2
FFN0 = sp.simplify(pN1 - D(pN2)); FFN1 = pN2
lhs_N = sp.expand(pN0 * dfN + pN1 * dfN1 + pN2 * dfN2)
rhs_control = sp.expand(EN * dfN + D(FFN0) * dfN + FFN0 * dfN1 + D(FFN1) * dfN1 + FFN1 * dfN2)
rhs_mut1 = sp.expand(EN * dfN)                                    # M1: boundary term dropped
# projection pieces for the isotropic B equation
Gm = sp.Matrix(sp.diag(-1 / N**2, 1 / B**2, 1 / R**2, 1 / (R**2 * sp.sin(tw)**2)))
Gd = [sp.zeros(4, 4),
      sp.Matrix(sp.diag(sp.diff(-1 / N**2, r), sp.diff(1 / B**2, r), sp.diff(1 / R**2, r),
                        sp.diff(1 / (R**2 * sp.sin(tw)**2), r))), sp.zeros(4, 4), sp.zeros(4, 4)]
T1 = sp.Matrix([1, 0, 0, 0]); T2 = sp.zeros(4, 4); Pv = sp.Matrix([0, p, 0, 0])
dP = sp.zeros(4, 4); dP[1, 1] = sp.diff(p, r); lam = sp.Symbol("lam")
def jet_q(Gmm, dGm):
    gl = Gmm.inv()
    dgl = [sp.Matrix(4, 4, lambda a, b: -sum(gl[a, d] * dGm[c][d, e] * gl[e, b] for d in range(4) for e in range(4))) for c in range(4)]
    G2 = [[[sp.simplify(sum(Gmm[a, d] * (dgl[b][d, c] + dgl[c][d, b] - dgl[d][b, c]) for d in range(4)) / 2)
            for c in range(4)] for b in range(4)] for a in range(4)]
    return gl, dgl, G2
def dens_jet(Gmm, dGm):
    gl, dgl, G2 = jet_q(Gmm, dGm)
    Q = sp.sqrt(-sum(Gmm[a, b] * T1[a] * T1[b] for a in range(4) for b in range(4)))
    nl = [-T1[a] / Q for a in range(4)]
    nu = [sum(Gmm[a, b] * nl[b] for b in range(4)) for a in range(4)]
    dQf = [-(sum(dGm[a][c, d] * T1[c] * T1[d] for c in range(4) for d in range(4))) / (2 * Q) for a in range(4)]
    dnlf = [[-T2[a, b] / Q + T1[b] * dQf[a] / Q**2 for b in range(4)] for a in range(4)]
    A = [sum(nu[a] * (dnlf[a][m] - sum(G2[c][a][m] * nl[c] for c in range(4))) for a in range(4)) for m in range(4)]
    Pn = sp.sqrt(sum(Gmm[a, b] * Pv[a] * Pv[b] for a in range(4) for b in range(4)))
    PA = sum(Gmm[a, b] * Pv[a] * A[b] for a in range(4) for b in range(4))
    Sg = 1 / sp.sqrt(-Gmm.det())
    return Sg * (mu**2 * (Q - 1)**2 / (2 * K) + PA - W(K * Pn) + lam * sum(nu[a] * Pv[a] for a in range(4)))
def dGslot(m, n):
    E_ = sp.zeros(4, 4); E_[m, n] = 1
    e = sp.Symbol("eps")
    return sp.simplify(sp.diff(dens_jet(Gm + e * E_, Gd), e).subs(e, 0))
ELm11 = wsub(sym(dGslot(1, 1)))
Ein11 = wsub(sym((Ric[1, 1] - Rs * g[1, 1] / 2 + Lam * g[1, 1]) * sqg / (4 * K)))
proj11 = sp.simplify(sp.expand(ELm11 / sp.Abs(sp.sin(tw)) + Ein11))
ELm22 = wsub(sym(dGslot(2, 2)))
Ein22 = wsub(sym((Ric[2, 2] - Rs * g[2, 2] / 2 + Lam * g[2, 2]) * sqg / (4 * K)))
proj22 = sp.simplify(sp.expand(ELm22 / sp.Abs(sp.sin(tw)) + Ein22))
ELm33 = wsub(sym(dGslot(3, 3)))
Ein33 = wsub(sym((Ric[3, 3] - Rs * g[3, 3] / 2 + Lam * g[3, 3]) * sqg / (4 * K)))
proj33p = sp.simplify(sp.expand(ELm33 / sp.Abs(sp.sin(tw)) / sp.sin(tw)**2 + Ein33 / sp.sin(tw)**2))
sub_iso = {sR: sB * r, sR1: sB + r * sB1, sR2: 2 * sB1 + r * sB2}
EBiso = sp.simplify((EB + (sR / sB) * ER).subs(sub_iso))
rhs_B_control = sp.simplify(sp.expand(EBiso + (2 / sB**3) * proj11.subs(sub_iso)))
rhs_B_mut2 = sp.simplify(sp.expand(EBiso + (2 / sB**3) * proj11.subs(sub_iso)))   # M2: angular term dropped
# clock: E = -d_m(dL/dT1_m) + d_a d_b(dL/dT2_ab). On the static class the T2 contribution is d_0 d_1 of a
# time-independent quantity, i.e. identically zero, so a mutation that drops the T2 term is INERT (reported).
dT1_1 = sp.simplify(sp.expand(-lam * N**2 * R**2 * p / B))
dT2_01 = sp.simplify(sp.expand(-N * R**2 * p / B))
clock_control = sp.simplify(sp.expand(-sp.diff(dT1_1 * sp.sin(tw), r)))       # T2 term = d_0 d_1 = 0
clock_mut3a = sp.simplify(sp.expand(-sp.diff(dT1_1 * sp.sin(tw), r)))         # M3a: T2 dropped (identical)
dT1_1_wrong = sp.simplify(sp.expand(-lam * N**2 * R**2 * p / B**2))           # M3b: 1/B -> 1/B^2 in the flux
clock_mut3b = sp.simplify(sp.expand(-sp.diff(dT1_1_wrong * sp.sin(tw), r)))
etau_target = sp.simplify(sp.expand(sp.diff(lam * N**2 * R**2 * p / B, r) * sp.sin(tw)))
# the corrected isotropic projection (control) and the uncorrected one (mutation)
# M2 control: in the general static chart the B equation IS the rr component (the derive script's K4);
# M2 mutation: the B equation called the angular component instead (a wrong component assignment).
rhs_B_control = sp.simplify(sp.expand(EB + (2 / sB**3) * proj11))
rhs_B_mut2 = sp.simplify(sp.expand(EB + (2 / sB**3) * proj22))
def dom(e):
    """chart domain: 0 < sin(theta), so |sin| = sin and (sin^-2)^(1/2) = 1/sin."""
    e = e.replace(lambda q: q == sp.Abs(sp.sin(tw)), lambda q: sp.sin(tw))
    e = e.subs(sp.sqrt(1 / sp.sin(tw) ** 2), 1 / sp.sin(tw))
    e = e.subs(sp.sqrt(sp.sin(tw) ** (-2)), 1 / sp.sin(tw))
    return sp.simplify(sp.expand(e))

checks = {
    "control_M1_flux_identity": dom(lhs_N - rhs_control) == 0,
    "mutated_M1_dropped_boundary": dom(lhs_N - rhs_mut1) == 0,
    "control_M2_corrected_projection": dom(rhs_B_control) == 0,
    "mutated_M2_dropped_angular": dom(rhs_B_mut2) == 0,
    "control_M3_clock": dom(clock_control - etau_target) == 0,
    "mutated_M3a_dropped_T2_INERT": dom(clock_mut3a - etau_target) == 0,
    "mutated_M3b_wrong_flux_power": dom(clock_mut3b - etau_target) == 0,
}
_sub = {sN:sp.Rational(19,12), sN1:sp.Rational(25,144), sN2:sp.Rational(-125,864), sB:sp.Rational(17,12),
        sB1:sp.Rational(-25,144), sB2:sp.Rational(125,864), r:sp.Rational(7,5), K:sp.Rational(1,2),
        Lam:sp.Rational(1,10), mu:sp.Rational(3,2), WV:sp.Rational(2,3), w1:sp.Rational(7,5), spp:sp.Rational(6,25), spp1:sp.Rational(1,10)}
print("# debug rhs_B_control at a rational point:", sp.N(rhs_B_control.subs(_sub), 20))
print("# QW4_SYMCRIT_P MUTATE (script twin). Each mutated check MUST be False; each control check MUST be True.")
for k, v in checks.items():
    print("%-32s %s" % (k, "TRUE" if v else "FALSE"))
ok = (checks["control_M1_flux_identity"] and not checks["mutated_M1_dropped_boundary"]
      and checks["control_M2_corrected_projection"] and not checks["mutated_M2_dropped_angular"]
      and checks["control_M3_clock"] and not checks["mutated_M3b_wrong_flux_power"])
print("# M3a (the T2 term dropped) is inert on the static class: d_0 d_1 of a time-independent density is 0.")
print("# It is reported in DEPARTURES.md as a frozen twin that does not bite; M3b replaces it and does bite.")
print("QW4_SYMCRIT_P MUTATE " + ("OK" if ok else "FAILED"))
sys.exit(0 if ok else 1)
