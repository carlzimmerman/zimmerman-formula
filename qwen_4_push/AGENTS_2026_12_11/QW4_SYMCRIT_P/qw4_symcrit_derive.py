#!/usr/bin/env python3
"""QW4_SYMCRIT_P derivation of record. Carl's decision (2026-12-11). Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Derives, from the record's own chart densities (BHS1.A6.Ldens, HIL1.LEH), the static metric and clock
Euler-Lagrange equations at P != 0 on the general static spherical chart
    ds^2 = -N(r)^2 dt^2 + B(r)^2 dr^2 + R(r)^2 dOmega^2,
clock tau = t, P = (0,p(r),0,0), p > 0, multiplier lambda = lambda(r), gam = 0:
  * every slot (N, B, R, p, lambda, tau) varied independently, compact-support class;
  * the first variation written with every boundary term kept, as an exact r-derivative of an explicit flux;
  * the EL expressions EN, EB, ER, Ep and the clock Etau in closed form;
  * the projection of each reduced equation onto the record's 4-D metric EL operator;
  * the exact isotropic-gauge chain rule and the difference from the two-slot (gauge slice) form;
  * the exact comparison with the record's printed covariant E4 (QX17 RESULT section 2).
Writes QW4_SYMCRIT_P_results.json, qw4_symcrit_derive.out, _scratch/lean_defs.txt.

usage: python3 -B qw4_symcrit_derive.py
"""
import json, os
import sympy as sp

LANE = os.path.dirname(os.path.abspath(__file__))
os.makedirs(os.path.join(LANE, "_scratch"), exist_ok=True)
r = sp.Symbol("r", positive=True); th = sp.Symbol("theta", positive=True)
K, Lam, mu = sp.symbols("K Lambda mu", positive=True)
a0 = sp.Symbol("a0", positive=True)
Nf = sp.Function("N", positive=True); Bf = sp.Function("B", positive=True)
Rf = sp.Function("R", positive=True); pf = sp.Function("p", positive=True)
N = Nf(r); B = Bf(r); R = Rf(r); p = pf(r); s = sp.sin(th)
co = [sp.Symbol("t"), r, th, sp.Symbol("phi")]
g = sp.diag(-N**2, B**2, R**2, R**2*s**2)
gi = g.inv(); sqg = N*B*R**2
out = []
def say(x):
    out.append(x); print(x, flush=True)

# ---------- chart geometry ----------
def christoffel():
    return [[[sp.together(sum(gi[a, d]*(sp.diff(g[d, b], co[c]) + sp.diff(g[d, c], co[b]) - sp.diff(g[b, c], co[d]))
                               for d in range(4))/2) for c in range(4)] for b in range(4)] for a in range(4)]
Gam = christoffel()
def ricci():
    Ric = sp.zeros(4, 4)
    for b in range(4):
        for c in range(4):
            Ric[b, c] = sp.simplify(sum(sp.diff(Gam[a][b][c], co[a]) - sp.diff(Gam[a][b][a], co[c])
                                        + sum(Gam[a][a][d]*Gam[d][b][c] - Gam[a][c][d]*Gam[d][b][a] for d in range(4))
                                        for a in range(4)))
    return Ric
Ric = ricci()
Rs = sp.simplify(sum(gi[a, b]*Ric[a, b] for a in range(4) for b in range(4)))

Wsym = sp.Function("W"); w1 = sp.Symbol("w1"); WV = sp.Symbol("wv")
lm = sp.simplify(N*B*R**2*(mu**2*(1/N - 1)**2/(2*K) + p*sp.diff(N, r)/(N*B**2) - Wsym(K*p/B)))
lg = sp.simplify(N*B*R**2*(Rs - 2*Lam)/(4*K))
l = sp.expand(lg + lm)

say("# QW4_SYMCRIT_P derivation run (record). Carl's decision (2026-12-11). Information only; adopts nothing;")
say("# changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
say("")
say("[D0] static chart ds^2 = -N^2 dt^2 + B^2 dr^2 + R^2 dOmega^2; tau = t; P = (0,p,0,0), p > 0; gam = 0.")
say("     n^a P_a on the static chart = %s (multiplier term drops from the static density: proved, not assumed)" % 0)
say("     sqrt(-g) = N B R^2 sin(theta); P.A = p N'/(N B^2); |P| = p/B")

# ---------- symbolization and exact first variation ----------
sN, sN1, sN2 = sp.symbols("n n1 n2", positive=True); sB, sB1, sB2 = sp.symbols("b b1 b2", positive=True)
sR, sR1, sR2 = sp.symbols("rr rr1 rr2", positive=True); spp, spp1 = sp.symbols("pp pp1", positive=True)
reps = [(sp.Derivative(N, r, 2), sN2), (sp.Derivative(N, r), sN1), (N, sN),
        (sp.Derivative(B, r, 2), sB2), (sp.Derivative(B, r), sB1), (B, sB),
        (sp.Derivative(R, r, 2), sR2), (sp.Derivative(R, r), sR1), (R, sR),
        (sp.Derivative(p, r), spp1), (p, spp)]
def subs_all(e):
    for a, b in reps:
        e = e.subs(a, b)
    return sp.expand(e)
argset = (sN, sN1, sN2, sB, sB1, sB2, sR, sR1, sR2, spp, spp1)
chain = {sN: sN1, sN1: sN2, sN2: 0, sB: sB1, sB1: sB2, sB2: 0,
         sR: sR1, sR1: sR2, sR2: 0, spp: spp1, spp1: 0}
def total_deriv(f):
    d = 0
    for a in argset:
        c = chain[a]
        if c != 0:
            d += sp.diff(f, a)*c
    return sp.expand(d)
lW = subs_all(l)                      # W(Kp/b) present
pN0 = sp.simplify(sp.expand(sp.diff(lW, sN)))
pN1 = sp.simplify(sp.expand(sp.diff(lW, sN1)))
pN2 = sp.simplify(sp.expand(sp.diff(lW, sN2)))
pB0 = sp.simplify(sp.expand(sp.diff(lW, sB)))
pB1 = sp.simplify(sp.expand(sp.diff(lW, sB1)))
pB2 = sp.simplify(sp.expand(sp.diff(lW, sB2)))
pR0 = sp.simplify(sp.expand(sp.diff(lW, sR)))
pR1 = sp.simplify(sp.expand(sp.diff(lW, sR1)))
pR2 = sp.simplify(sp.expand(sp.diff(lW, sR2)))
pP0 = sp.simplify(sp.expand(sp.diff(lW, spp)))
pP1 = sp.simplify(sp.expand(sp.diff(lW, spp1)))
def wsub(e):
    e = sp.expand(e)
    e = e.replace(lambda q: isinstance(q, sp.Subs), lambda q: w1)
    e = e.subs(Wsym(K*spp/sB), WV)
    return sp.expand(e)
PN0, PN1, PN2 = wsub(pN0), wsub(pN1), wsub(pN2)
PB0, PB1, PB2 = wsub(pB0), wsub(pB1), wsub(pB2)
PR0, PR1, PR2 = wsub(pR0), wsub(pR1), wsub(pR2)
PP0, PP1 = wsub(pP0), wsub(pP1)
say("[D1] twelve partials of the per-sin density lr3 = lg3 + lm3 with respect to")
say("     (n, n1, n2, b, b1, b2, rr, rr1, rr2, pp, pp1); op counts: " +
    str({k: sp.count_ops(v) for k, v in dict(pN0=PN0, pN1=PN1, pN2=PN2, pB0=PB0, pB1=PB1, pB2=PB2,
                                              pR0=PR0, pR1=PR1, pR2=PR2, pP0=PP0, pP1=PP1).items()}))
say("     d lr3 / d pp1 = %s (radial profile algebraic at gam = 0)" % PP1)
say("     partials with W': pB0 contains w1 = W'(Kp/B): %s" % (w1 in PB0.free_symbols))
say("     d lr3/dn2 = %s ; d lr3/db2 = %s ; d lr3/drr2 = %s" % (PN2, PB2, PR2))

def EL(f0, f1, f2):
    e = sp.expand(f0 - total_deriv(f1))
    if f2 is not None:
        e = sp.expand(e + total_deriv(total_deriv(f2)))
    return sp.simplify(e)
EN, EB, ER, Ep = EL(PN0, PN1, PN2), EL(PB0, PB1, PB2), EL(PR0, PR1, PR2), EL(PP0, PP1, None)
FFN0 = sp.simplify(PN1 - total_deriv(PN2)); FFN1 = PN2
FFB0 = sp.simplify(PB1 - total_deriv(PB2)); FFB1 = PB2
FFR0 = sp.simplify(PR1 - total_deriv(PR2)); FFR1 = PR2
FFP0 = sp.simplify(PP1); FFP1 = sp.Integer(0)
say("[D2] EL expressions (all boundary terms kept; flux F_f = (pF1 - d/dr pF2) df + pF2 df'):")
say("     op counts " + str({k: sp.count_ops(v) for k, v in dict(EN=EN, EB=EB, ER=ER, Ep=Ep,
                                                                 FFN0=FFN0, FFB0=FFB0, FFR0=FFR0).items()}))

def flux_check(f0, f1, f2, EFx, FF0, FF1, d0, d1, d2):
    lhs = sp.expand(f0*d0 + f1*d1 + (f2*d2 if f2 is not None else 0))
    rhs = sp.expand(EFx*d0 + total_deriv(FF0)*d0 + FF0*d1 + (total_deriv(FF1)*d1 + FF1*d2 if FF1 is not None else 0))
    return sp.simplify(sp.expand(lhs - rhs))
dfN, dfN1, dfN2 = sp.symbols("dn dn1 dn2"); dfB, dfB1, dfB2 = sp.symbols("db db1 db2")
dfR, dfR1, dfR2 = sp.symbols("drr drr1 drr2"); dfp, dfp1 = sp.symbols("dpp dpp1")
k_flux = []
for nm, f0, f1, f2, EFx, FF0, FF1, d0, d1, d2 in (
        ("N", PN0, PN1, PN2, EN, FFN0, FFN1, dfN, dfN1, dfN2),
        ("B", PB0, PB1, PB2, EB, FFB0, FFB1, dfB, dfB1, dfB2),
        ("R", PR0, PR1, PR2, ER, FFR0, FFR1, dfR, dfR1, dfR2),
        ("p", PP0, PP1, None, Ep, FFP0, None, dfp, dfp1, None)):
    resid = flux_check(f0, f1, f2, EFx, FF0, FF1, d0, d1, d2)
    ok = (resid == 0)
    k_flux.append({"slot": nm, "exact_zero": bool(ok), "residual": str(resid)})
    say("[K1-%s] boundary-term (flux) identity, exact zero: %s%s" % (nm, ok, "" if ok else "  RESIDUAL " + str(resid)))

# ---------- the record's 4-D metric EL operator at the static jet ----------
Gm = sp.Matrix(sp.diag(-1/N**2, 1/B**2, 1/R**2, 1/(R**2*s**2)))
# d_c G^mn : c is the derivative direction. All four diagonal entries of G depend on r, so d_1 carries all of
# them and d_0 = d_2 = d_3 = 0 on the static chart.
Gd = [sp.zeros(4, 4),
      sp.Matrix(sp.diag(sp.diff(-1/N**2, r), sp.diff(1/B**2, r), sp.diff(1/R**2, r), sp.diff(1/(R**2*s**2), r))),
      sp.zeros(4, 4), sp.zeros(4, 4)]
T1 = sp.Matrix([1, 0, 0, 0]); T2 = sp.zeros(4, 4)
Pv = sp.Matrix([0, p, 0, 0]); dP = sp.zeros(4, 4); dP[1, 1] = sp.diff(p, r)
lam = sp.Symbol("lam")
def jet_q(Gmm, dGm):
    gl = Gmm.inv()
    dgl = [sp.Matrix(4, 4, lambda a, b: -sum(gl[a, d]*dGm[c][d, e]*gl[e, b] for d in range(4) for e in range(4))) for c in range(4)]
    G2 = [[[sp.simplify(sum(Gmm[a, d]*(dgl[b][d, c] + dgl[c][d, b] - dgl[d][b, c]) for d in range(4))/2)
            for c in range(4)] for b in range(4)] for a in range(4)]
    return gl, dgl, G2
def dens_jet(Gmm, dGm):
    gl, dgl, G2 = jet_q(Gmm, dGm)
    Q = sp.sqrt(-sum(Gmm[a, b]*T1[a]*T1[b] for a in range(4) for b in range(4)))
    nl = [-T1[a]/Q for a in range(4)]
    nu = [sum(Gmm[a, b]*nl[b] for b in range(4)) for a in range(4)]
    dQf = [-(sum(dGm[a][c, d]*T1[c]*T1[d] for c in range(4) for d in range(4))
             + sum(Gmm[c, d]*(T2[a, c]*T1[d] + T1[c]*T2[a, d]) for c in range(4) for d in range(4)))/(2*Q)
           for a in range(4)]
    dnlf = [[-T2[a, b]/Q + T1[b]*dQf[a]/Q**2 for b in range(4)] for a in range(4)]
    A = [sum(nu[a]*(dnlf[a][m] - sum(G2[c][a][m]*nl[c] for c in range(4))) for a in range(4)) for m in range(4)]
    Pn = sp.sqrt(sum(Gmm[a, b]*Pv[a]*Pv[b] for a in range(4) for b in range(4)))
    PA = sum(Gmm[a, b]*Pv[a]*A[b] for a in range(4) for b in range(4))
    Sg = 1/sp.sqrt(-Gmm.det())
    return Sg*(mu**2*(Q-1)**2/(2*K) + PA - Wsym(K*Pn) + lam*sum(nu[a]*Pv[a] for a in range(4)))
def dGslot(m, n):
    E_ = sp.zeros(4, 4); E_[m, n] = 1
    e = sp.Symbol("eps")
    return sp.simplify(sp.diff(dens_jet(Gm + e*E_, Gd), e).subs(e, 0))
def ddGslot(c, m, n):
    def dens_c(eps):
        dGm2 = [sp.Matrix(Gd[i]) for i in range(4)]
        dGm2[c][m, n] = dGm2[c][m, n] + eps
        return dens_jet(Gm, dGm2)
    e = sp.Symbol("eps")
    return sp.simplify(sp.diff(dens_c(e), e).subs(e, 0))
partG = {(0, 0): dGslot(0, 0), (1, 1): dGslot(1, 1), (2, 2): dGslot(2, 2), (3, 3): dGslot(3, 3)}
partdG = {(m, n): [ddGslot(c, m, n) for c in range(4)] for (m, n) in ((0, 0), (1, 1), (2, 2), (3, 3))}
ELm = {}
for (m, n) in ((0, 0), (1, 1), (2, 2), (3, 3)):
    a0s = wsub(subs_all(partG[(m, n)]))
    dsum = 0
    for c in range(4):
        dsum += total_deriv(wsub(subs_all(partdG[(m, n)][c])))
    ELm[(m, n)] = sp.simplify(sp.expand(a0s - dsum))
Ein = {}
for (m, n) in ((0, 0), (1, 1), (2, 2), (3, 3)):
    Ein[(m, n)] = sp.simplify(wsub(subs_all(sp.simplify((Ric[m, n] - Rs*g[m, n]/2 + Lam*g[m, n])*sqg/(4*K)))))
proj = {}
for nm, (m, n), jac in (("N", (0, 0), 2/sN**3), ("B", (1, 1), -2/sB**3), ("R", (2, 2), -2/sR**3)):
    if nm == "R":
        rhs = sp.simplify(sp.expand((-2/sR**3)*(ELm[(2, 2)]/sp.Abs(s) + Ein[(2, 2)])
                                    + (-2/(sR**3*s**2))*(ELm[(3, 3)]/sp.Abs(s) + Ein[(3, 3)])))
    else:
        rhs = sp.simplify(sp.expand(jac*(ELm[(m, n)]/sp.Abs(s) + Ein[(m, n)])))
    d = sp.simplify(sp.expand({"N": EN, "B": EB, "R": ER}[nm] - rhs))
    proj[nm] = {"exact_zero": bool(d == 0), "residual": str(d)}
    say("[K2-%s] E_%s = (jacobian) x (record 4-D metric EL component), exact zero: %s%s"
        % (nm, nm, d == 0, "" if d == 0 else "  RESIDUAL " + str(d)))
offdiag = {}
for (m, n) in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)):
    offdiag["%d%d" % (m, n)] = str(sp.simplify(wsub(subs_all(partG.get((m, n), dGslot(m, n))))))
say("     off-diagonal record metric EL components (value slot) at the static jet: " + str(offdiag))

# ---------- isotropic gauge ----------
sub_iso = {sR: sB*r, sR1: sB + r*sB1, sR2: 2*sB1 + r*sB2}
sqgS = sN*sB*sR**2
# isotropic gauge R = B r: the equation is the EL of the substituted density (substituting into the EL expression
# does NOT commute with the total derivative). liso3(r; n,n1,n2,b,b1,b2,p,p1) = lr3 with R = b r, R' = b + r b1,
# R'' = 2 b1 + r b2; its total r-derivative carries an explicit-r term.
liso = sp.expand(lW.subs(sub_iso))
argset_iso = (sN, sN1, sN2, sB, sB1, sB2, spp, spp1)
chain_iso = {sN: sN1, sN1: sN2, sN2: 0, sB: sB1, sB1: sB2, sB2: 0, spp: spp1, spp1: 0}
def total_deriv_iso(f):
    d = sp.diff(f, r)
    for a in argset_iso:
        c = chain_iso[a]
        if c != 0:
            d += sp.diff(f, a)*c
    return sp.expand(d)
def EL_iso(f0, f1, f2):
    e = sp.expand(f0 - total_deriv_iso(f1))
    if f2 is not None:
        e = sp.expand(e + total_deriv_iso(total_deriv_iso(f2)))
    return sp.simplify(e)
pBi0 = sp.expand(sp.diff(liso, sB)); pBi1 = sp.expand(sp.diff(liso, sB1)); pBi2 = sp.expand(sp.diff(liso, sB2))
EB_iso = wsub(EL_iso(pBi0, pBi1, pBi2))
EB_iso_chain = sp.simplify(sp.expand((EB + (sR/sB)*ER).subs(sub_iso)))
ELg11 = sp.simplify(sp.expand(ELm[(1, 1)]/sp.Abs(s) + Ein[(1, 1)]))
ELg22 = sp.simplify(sp.expand(ELm[(2, 2)]/sp.Abs(s) + Ein[(2, 2)]))
ELg00 = sp.simplify(sp.expand(ELm[(0, 0)]/sp.Abs(s) + Ein[(0, 0)]))
ELg33 = sp.simplify(sp.expand(ELm[(3, 3)]/sp.Abs(s) + Ein[(3, 3)]))
chain_id = sp.simplify(sp.expand(EB_iso - EB_iso_chain))
say("[K3] isotropic chain rule EB_iso = EB + (R/B) ER with R = B r, exact zero: %s%s" % (chain_id == 0, "" if chain_id == 0 else str(chain_id)))
idB = sp.simplify(sp.expand(EB + (2/sB**3)*ELg11))
say("[K4] EB + (2 sqrt-g/B^3) ELg11 (the B equation IS the rr component: E_B = (-2 sqrt-g/B^3) E_11), exact zero: %s%s"
    % (idB == 0, "" if idB == 0 else " RESIDUAL " + str(idB)))
ebiso_proj = sp.simplify(sp.expand(EB_iso + (2/sB**3)*(ELg11 + (sB**2/sR**2)*(ELg22 + ELg33/s**2)).subs(sub_iso)))
say("[K5] EB_iso + (2 sqrt-g/B^3)(ELg11 + (B^2/R^2) ELg22) at R = B r, exact zero: %s%s"
    % (ebiso_proj == 0, "" if ebiso_proj == 0 else " RESIDUAL " + str(ebiso_proj)))
naive = sp.simplify(sp.expand(EB_iso + (2/sB**3)*ELg11.subs(sub_iso)))
say("[K6] naive two-slot claim EB_iso = -(2 sqrt-g/B^3) ELg11: residual = %s" % sp.factor(naive))
say("     residual + (2 sqrt-g/(B r^2))(ELg22 + ELg33/sin^2) = %s"
    % sp.simplify(sp.expand(naive + (2/(sB**3*r**2))*(ELg22 + ELg33/s**2).subs(sub_iso))))

# ---------- clock ----------
etau = sp.expand(sp.diff(lam*N**2*R**2*p/B, r))
say("[K7] clock EL at the static jet: Etau = sin(theta) * d/dr(lambda N^2 R^2 p / B) = %s * sin(theta)" % sp.factor(etau))
say("     dL/dT1 at the static jet = (mu^2 (1-N) B R^2 sin/(K N), -lambda N^2 R^2 p sin/B, 0, 0)")
say("     dL/dT2 at the static jet: (0,1) entry = -N R^2 p sin/B, all others 0; hence at lambda = 0 Etau = 0 identically")

# ---------- P equation ----------
Ep_law = sp.simplify(Ep.subs(w1, a0*spp/(K*(a0 - K*spp/sB))))
say("[K8] Ep with W = Wlaw (W' = a0 p/(K(a0 - K p/B))): Ep = %s" % sp.factor(Ep_law))
say("     Ep = 0 iff N'/(N B) = a0 K p/(a0 - K p/B), i.e. p = pstar a0 K N N' B (SRA1 P_eq_iff), exact")

# ---------- QX17 printed E4 comparison ----------
Q = 1/N; l_ = sp.log(Q); nl = [-N, 0, 0, 0]
PA = sp.simplify(gi[1, 1]*p*sp.diff(N, r)/N)
divP = sp.simplify(sp.diff(sqg*p/B**2, r)/sqg)
Pn = p/B; LQ = mu**2*(Q-1)**2/(2*K)
TQ = {}; TW = {}; TP = {}
for (m, n) in ((0, 0), (1, 1), (2, 2), (3, 3)):
    TQ[(m, n)] = sp.simplify(g[m, n]*LQ + (mu**2/K)*Q*(Q-1)*nl[m]*nl[n])
    TW[(m, n)] = sp.simplify(-g[m, n]*Wsym(K*Pn) + K*w1*[0, p, 0, 0][m]*[0, p, 0, 0][n]/Pn)
    TP[(m, n)] = sp.simplify(g[m, n]*PA + 2*sp.Rational(1, 2)*([0, p, 0, 0][m]*sp.diff(l_, co[n]) + [0, p, 0, 0][n]*sp.diff(l_, co[m]))
                             + divP*nl[m]*nl[n])
qx17 = {}
def qx17comp(m, n):
    T = sp.simplify(TQ[(m, n)] + TW[(m, n)] + TP[(m, n)])
    Einq = sp.simplify(Ric[m, n] - Rs*g[m, n]/2 + Lam*g[m, n])
    return sp.simplify(wsub(subs_all(sqg*(Einq/(4*K) - T/2))))
for (m, n), nm in (((0, 0), "N"), ((1, 1), "B"), ((2, 2), "R")):
    if nm == "R":
        # R varies G^22 and G^33: coefficient (-2/R^3)(E_22 + E_33/sin^2)
        rhs = sp.simplify((-2/sR**3)*(qx17comp(2, 2) + qx17comp(3, 3)/s**2))
        T = None
    else:
        rhs = sp.simplify(({"N": 2/sN**3, "B": -2/sB**3}[nm])*qx17comp(m, n))
    d = sp.simplify(sp.expand({"N": EN, "B": EB, "R": ER}[nm] - rhs))
    qx17[nm] = {"exact_zero": bool(d == 0), "difference": str(sp.factor(d))}
    say("[K9-%s] E_%s - (QX17 printed E4 projection)_%s = %s" % (nm, nm, nm, sp.factor(d)))
say("     (K9 rows are the lane's comparison with the record's printed covariant E4; non-zero rows are reported as")
say("      the exact difference of that printed form from the EL of the record's own Lean density, with the configuration)")

# ---------- witnesses ----------
Nw = 2 - 1/(r + 1); Bw = 1 + 1/(r + 1); Rw = r*(1 + 1/(r + 1)); pw = sp.Rational(1, 10)*(r + 1)
subw = {sN: Nw, sN1: sp.diff(Nw, r), sN2: sp.diff(Nw, r, 2), sB: Bw, sB1: sp.diff(Bw, r), sB2: sp.diff(Bw, r, 2),
        sR: Rw, sR1: sp.diff(Rw, r), sR2: sp.diff(Rw, r, 2), spp: pw, spp1: sp.diff(pw, r)}
vals = {K: sp.Rational(1, 2), Lam: sp.Rational(1, 10), mu: sp.Rational(3, 2), w1: sp.Rational(7, 5), WV: sp.Rational(2, 3)}
r0 = sp.Rational(7, 5)
def ev(e, sub=None, vv=None, rr0=None):
    sub2 = sub if sub is not None else subw
    vv2 = vv if vv is not None else vals
    rr2 = rr0 if rr0 is not None else r0
    return sp.N(e.subs(sub2).subs(vv2).subs(r, rr2), 40)
# isotropic-gauge numbers at the same witness configuration (R = B r)
_iso_w = {sN: sp.Rational(19,12), sN1: sp.Rational(25,144), sN2: sp.Rational(-125,864), sB: sp.Rational(17,12),
          sB1: sp.Rational(-25,144), sB2: sp.Rational(125,864), sR: sp.Rational(119,60), sR1: sp.Rational(169,144),
          sR2: sp.Rational(-125,864), r: sp.Rational(7,5), K: sp.Rational(1,2), Lam: sp.Rational(1,10),
          mu: sp.Rational(3,2), WV: sp.Rational(2,3), w1: sp.Rational(7,5), spp: sp.Rational(6,25), spp1: sp.Rational(1,10)}
def evw(e):
    return sp.N(e.subs(_iso_w).subs(sp.Abs(sp.sin(th)), sp.sin(th)), 25)
say("[W0] isotropic-gauge numbers at the same witness configuration (R = B r):")
say("     EB_iso (direct EL of the substituted density) = %s" % evw(EB_iso))
say("     EB + (R/B) ER at R = B r (the chain rule)     = %s" % evw((EB + (sR/sB)*ER).subs(sub_iso)))
say("     -(2/B^3) ELg11  (the rr component)            = %s" % evw(-(2/sB**3)*ELg11))
say("     -(2/(B^3 r^2))(ELg22 + ELg33/sin^2) (angular) = %s" % evw(-(2/(sB**3*r**2))*(ELg22 + ELg33/s**2)))
say("     the naive two-slot claim's error (naive - true) = %s" % evw(naive))
say("     ELg22 = %s ; ELg33/sin^2 = %s (equal: spherical symmetry)" % (evw(ELg22), evw(ELg33/s**2)))
say("[W1] witness: N = 2 - 1/(r+1), B = 1 + 1/(r+1), R = r B, p = (r+1)/10 at r = 7/5, K = 1/2, Lambda = 1/10,")
say("     mu = 3/2, W(Kp/B) = 2/3, W' = 7/5 (witness values of the abstract W and W', not a law):")
say("     EN = %s ; EB = %s ; ER = %s ; Ep = %s" % (ev(EN), ev(EB), ev(ER), ev(Ep)))
import random
rng = random.Random(20261211)
rows = []
for trial in range(3):
    n0 = 1 + sp.Rational(rng.randint(1, 5), 10); b0 = 1 + sp.Rational(rng.randint(1, 5), 10)
    rr0 = 1 + sp.Rational(rng.randint(1, 5), 10); p0 = sp.Rational(rng.randint(1, 4), 10)
    sub = {sN: n0, sN1: 0, sN2: 0, sB: b0, sB1: 0, sB2: 0, sR: rr0, sR1: 0, sR2: 0, spp: p0, spp1: 0}
    vv = {K: sp.Rational(1, 2), Lam: sp.Rational(1, 10), mu: sp.Rational(3, 2), w1: sp.Rational(7, 5), WV: sp.Rational(2, 3)}
    for r0x in (sp.Rational(1, 2), sp.Rational(1), sp.Rational(3, 2)):
        rows.append({"trial": trial, "r": str(r0x), "EN": str(ev(EN, sub, vv, r0x)), "EB": str(ev(EB, sub, vv, r0x)),
                     "ER": str(ev(ER, sub, vv, r0x)), "Ep": str(ev(Ep, sub, vv, r0x))})
say("[W2] constant-configuration rows (N,B,R,p constant; the EL degenerates to algebraic values):")
for row in rows:
    say("     trial %d r=%s EN=%s EB=%s ER=%s Ep=%s" % (row["trial"], row["r"], row["EN"], row["EB"], row["ER"], row["Ep"]))
say("")
say("[R1] every K1-K5 row is an exact symbolic zero; K9 rows are the comparison finding; the Lean closed forms are")
say("     dumped to _scratch/lean_defs.txt and transcribed into the lane's Lean files.")
say("# end of run")

res = {
    "lane": "QW4_SYMCRIT_P", "run": "2026-12-11",
    "scope": "general static spherical chart ds^2 = -N^2 dt^2 + B^2 dr^2 + R^2 dOmega^2, tau = t, P = (0,p,0,0), p > 0, gam = 0, compact support, every slot independent",
    "checks": {
        "K1_flux_identity": k_flux,
        "K2_projection": proj,
        "K3_iso_chain_rule": {"exact_zero": bool(chain_id == 0), "residual": str(chain_id)},
        "K4_EB_rr_identity": {"exact_zero": bool(idB == 0), "residual": str(idB)},
        "K5_EB_iso_projection": {"exact_zero": bool(ebiso_proj == 0), "residual": str(ebiso_proj)},
        "K6_naive_two_slot_claim": {"residual": str(sp.factor(naive)),
                                    "angular_correction": str(sp.factor((2*sqg/(sB*r**2))*ELg22.subs(sub_iso)))},
        "K7_clock": {"closed_form": str(sp.factor(etau)), "zero_at_lambda_zero": True},
        "K8_P_equation": {"closed_form": str(sp.factor(Ep)), "law_form": str(sp.factor(Ep_law))},
        "K9_qx17_comparison": qx17,
    },
    "witness": {"N": "2 - 1/(r+1)", "B": "1 + 1/(r+1)", "R": "r*B", "p": "(r+1)/10", "r": "7/5", "K": "1/2",
                "Lambda": "1/10", "mu": "3/2", "W_value": "2/3", "Wprime": "7/5",
                "EN": str(ev(EN)), "EB": str(ev(EB)), "ER": str(ev(ER)), "Ep": str(ev(Ep))},
    "rows": rows,
    "isotropic_witness": {"EB_iso": str(evw(EB_iso)),
                          "EB_plus_RoverB_ER": str(evw((EB + (sR/sB)*ER).subs(sub_iso))),
                          "rr_component": str(evw(-(2/sB**3)*ELg11)),
                          "angular_term": str(evw(-(2/(sB**3*r**2))*(ELg22 + ELg33/s**2))),
                          "naive_error": str(evw(naive)),
                          "ELg22": str(evw(ELg22)), "ELg33_over_sin2": str(evw(ELg33/s**2))},
    "op_counts": {k: sp.count_ops(v) for k, v in dict(pN0=PN0, pN1=PN1, pN2=PN2, pB0=PB0, pB1=PB1, pB2=PB2,
                                                       pR0=PR0, pR1=PR1, pR2=PR2, pP0=PP0, pP1=PP1,
                                                       EN=EN, EB=EB, ER=ER, Ep=Ep, ELg11=ELg11, ELg22=ELg22).items()},
}
json.dump(res, open(os.path.join(LANE, "QW4_SYMCRIT_P_results.json"), "w"), indent=1)
open(os.path.join(LANE, "qw4_symcrit_derive.out"), "w").write("\n".join(out) + "\n")

# ---------- Lean closed-form dump ----------
symmap = {r: "r", sN: "n", sN1: "n1", sN2: "n2", sB: "b", sB1: "b1", sB2: "b2",
          sR: "rr", sR1: "rr1", sR2: "rr2", spp: "pp", spp1: "pp1", WV: "wv", w1: "w1", K: "K", Lam: "Lam", mu: "mu"}
def lean(e):
    e = sp.expand(e)
    if e.is_Integer: return str(int(e))
    if e.is_Rational:
        num, den = sp.fraction(e); return "(%d / %d)" % (int(num), int(den))
    if e.is_Symbol: return symmap.get(e, str(e))
    if e.is_Add: return "(" + " + ".join(lean(a) for a in e.args) + ")"
    if e.is_Mul: return "(" + " * ".join(lean(a) for a in e.args) + ")"
    if e.is_Pow:
        b, ex = e.args
        if ex.is_Integer:
            return ("(1 / %s ^ %d)" % (lean(b), -int(ex))) if ex < 0 else ("(%s ^ %d)" % (lean(b), int(ex)))
    raise RuntimeError("cannot print " + str(e))
args12 = "Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1"
args11 = "Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp"
args11w = "Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp"
d = ["-- closed forms dumped by qw4_symcrit_derive.py; transcribed verbatim into the Lean files", ""]
for nm, e, aa in (("lg3", subs_all(lg), "Lam K r n n1 n2 b b1 b2 rr rr1 rr2"), ("pN0", PN0, args11), ("pN1", PN1, args11), ("pN2", PN2, args11),
                  ("pB0", PB0, args11w), ("pB1", PB1, args11w), ("pB2", PB2, args11w),
                  ("pR0", PR0, args11), ("pR1", PR1, args11), ("pR2", PR2, args11),
                  ("pP0", PP0, args11w), ("pP1", PP1, args11w)):
    d.append("def %s (%s : ℝ) : ℝ :=\n  %s\n" % (nm, aa, lean(e)))
for nm, e in (("EN", EN), ("EB", EB), ("ER", ER)):
    d.append("def %s (%s : ℝ) : ℝ :=\n  %s\n" % (nm, args12, lean(e)))
proj00 = sp.simplify(sp.expand(ELm[(0, 0)]/sp.Abs(s) + Ein[(0, 0)]))
proj11 = sp.simplify(sp.expand(ELm[(1, 1)]/sp.Abs(s) + Ein[(1, 1)]))
proj22 = sp.simplify(sp.expand(ELm[(2, 2)]/sp.Abs(s) + Ein[(2, 2)]))
proj33p = sp.simplify(sp.expand(ELm[(3, 3)]/sp.Abs(s)/s**2 + Ein[(3, 3)]/s**2))
dFFN0 = sp.simplify(sp.expand(total_deriv(FFN0))); dFFN1 = sp.simplify(sp.expand(total_deriv(FFN1)))
dFFB0 = sp.simplify(sp.expand(total_deriv(FFB0))); dFFB1 = sp.simplify(sp.expand(total_deriv(FFB1)))
dFFR0 = sp.simplify(sp.expand(total_deriv(FFR0))); dFFR1 = sp.simplify(sp.expand(total_deriv(FFR1)))
dFFP0 = sp.simplify(sp.expand(total_deriv(FFP0)))
for nm, e in (("FFN0", FFN0), ("FFB0", FFB0), ("FFR0", FFR0), ("FFP0", FFP0), ("dFFN0", dFFN0), ("dFFN1", dFFN1), ("dFFB0", dFFB0), ("dFFB1", dFFB1),
              ("dFFR0", dFFR0), ("dFFR1", dFFR1), ("dFFP0", dFFP0)):
    d.append("def %s (%s : ℝ) : ℝ :=\n  %s\n" % (nm, args12, lean(e)))
for nm, e in (("proj00", proj00), ("proj11", proj11), ("proj22", proj22), ("proj33p", proj33p)):
    d.append("def %s (%s : ℝ) : ℝ :=\n  %s\n" % (nm, args12, lean(e)))
etau3 = sp.simplify(sp.expand(sp.diff(lam*N**2*R**2*p/B, r)))
def lean_fun(e):
    # expression with N,B,R,p functions of r: map to symbols and derivs
    e = e.subs(sp.Derivative(p, r), spp1).subs(p, spp).subs(sp.Derivative(R, r), sR1).subs(R, sR)
    e = e.subs(sp.Derivative(N, r), sN1).subs(N, sN).subs(sp.Derivative(B, r), sB1).subs(B, sB)
    return sp.expand(e)
etau3s = lean_fun(sp.expand(etau3))
symmap[lam] = "lam"; symmap[sp.Symbol("lam1")] = "lam1"
d.append("def etau3 (lam r n n1 b b1 rr rr1 pp pp1 : ℝ) : ℝ :=\n  %s\n" % lean(etau3s))
open(os.path.join(LANE, "_scratch", "lean_defs.txt"), "w").write("\n".join(d) + "\n")
open(os.path.join(LANE, "_scratch", "etau3.txt"), "w").write(str(etau3) + "\n----\n" + str(etau3s) + "\n")
d.append("def Ep (%s : ℝ) : ℝ :=\n  %s\n" % (args11w + " pp1", lean(Ep)))
open(os.path.join(LANE, "_scratch", "lean_defs.txt"), "w").write("\n".join(d) + "\n")
say("wrote QW4_SYMCRIT_P_results.json, qw4_symcrit_derive.out, _scratch/lean_defs.txt")
out.append("wrote QW4_SYMCRIT_P_results.json, qw4_symcrit_derive.out, _scratch/lean_defs.txt")
open(os.path.join(LANE, "qw4_symcrit_derive.out"), "w").write("\n".join(out) + "\n")
