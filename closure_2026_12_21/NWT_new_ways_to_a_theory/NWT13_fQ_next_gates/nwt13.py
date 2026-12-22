#!/usr/bin/env python3
"""NWT13: f(Q) gravity, gates 1 and 2 (CANDIDATES.md, 4def9cdd42). --mutate sets H = 0: the word must become LAW KEPT, exit 1.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. f is solved backwards from the law (input)."""
import os, sys, json, math
import sympy as sp
MUT = "--mutate" in sys.argv; HERE = os.path.dirname(os.path.abspath(__file__)); LOG = []; OUT = {"mutate": MUT}; CHK = {}
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
def ck(name, ok):
    CHK[name] = bool(ok); P(f"   check {name}: {'PASS' if ok else 'FAIL'}")
rg = range(4)
def Qform(N, gi):
    """FPP2/FQ1 combination and sign, N[a][m][n] = nabla_a g_mn, any (possibly truncated later) inverse metric gi."""
    U = [[[sum(gi[m, i]*N[a][i][k] for i in rg) for k in rg] for m in rg] for a in rg]
    Qa = [sum(U[a][m][m] for m in rg) for a in rg]; Qt = [sum(U[m][m][a] for m in rg) for a in rg]
    T1 = sum(gi[a, b]*U[a][m][k]*U[b][k][m] for a in rg for b in rg if gi[a, b] != 0 for m in rg for k in rg)
    T2 = sum(U[a][m][k]*gi[k, j]*U[m][a][j] for a in rg for m in rg for k in rg for j in rg if gi[k, j] != 0)
    T3 = sum(gi[a, b]*Qa[a]*Qa[b] for a in rg for b in rg); T4 = sum(gi[a, b]*Qa[a]*Qt[b] for a in rg for b in rg)
    return -T1/4 + T2/2 + T3/4 - T4/2

# ------------------------------------------------------------------ GATE 1
P("=== GATE 1a: static spherical, Cartesian coincident frame, h = diag(2a, 2b radial, 2c angular), a b c free")
eta = sp.diag(-1, 1, 1, 1); r = sp.symbols("r", positive=True)
a1, c1, d = sp.symbols("a1 c1 d")       # a', c', d = (b - c)/r ; b' = b1
b1 = sp.symbols("b1")
N = [[[0]*4 for _ in rg] for _ in rg]   # at the point (0, 0, r); h_ij = 2c delta + 2(b - c) n n
N[3][0][0] = 2*a1; N[3][1][1] = N[3][2][2] = 2*c1; N[3][3][3] = 2*b1
N[1][1][3] = N[1][3][1] = N[2][2][3] = N[2][3][2] = 2*d
q = sp.expand(Qform(N, eta)); P("Q at second order =", q)
Fr = sp.Function("F")(r); af, cf, df = [sp.Function(k)(r) for k in ("a", "c", "D")]      # D = b - c
sub = {a1: sp.diff(af, r), c1: sp.diff(cf, r), b1: sp.diff(cf+df, r), d: df/r}
qb, qc, qd, qA = [sp.diff(q, k).subs(sub) for k in (b1, c1, d, a1)]
Eb = r*Fr*qd-sp.diff(r**2*Fr*qb, r); Ec = -r*Fr*qd-sp.diff(r**2*Fr*qc, r)               # Euler-Lagrange of r^2 f(Q) for b and c
ck("b + c equations = total derivative of r^2 F (q_b + q_c)", sp.simplify(Eb+Ec+sp.diff(r**2*Fr*(qb+qc), r)) == 0)
cs = sp.solve(qb+qc, sp.diff(cf, r))[0]; P("regular centre: q_b + q_c = 0 -> c' =", cs)
Eb2 = sp.factor(sp.simplify(sp.expand(Eb.doit()).subs(sp.diff(cf, r), cs).doit())); P("the b equation is then", Eb2, "= 0")
ck("b equation = const * r * F' * (b - c): isotropic wherever F' != 0; free (a coordinate choice) where F' = 0, as in GR", sp.simplify(Eb2/(r*sp.diff(Fr, r)*df)).is_number)
sol = {c1: a1, b1: a1, d: 0}; qa = sp.diff(q, a1).subs(sol); q_on = sp.factor(q.subs(sol))
P("so c' = a' (equal potentials). a equation: (r^2 F *", qa, ")' = source ; Q on the solution =", q_on)
ck("a equation is the law's operator (r^2 F Phi')', Q = -2 Phi'^2", sp.simplify(q_on+2*a1**2) == 0 and sp.simplify(sp.diff(qa, a1, 2)) == 0 and qa != 0)

P("=== GATE 1b: no symmetry (two bodies), generic Phi and generic F: connection equation d_m d_n (F P^mn_l) = 0")
S = [[[sp.Symbol(f"N{a}{min(m,k)}{max(m,k)}") for k in rg] for m in rg] for a in rg]
qs = sp.expand(Qform(S, eta)); ph = [0]+list(sp.symbols("p1 p2 p3"))
val = {S[a][m][k]: (-2*ph[a] if m == k else 0) for a in rg for m in rg for k in rg}
def Pc(m, n, l):   # P^{mn}_l = dQ/dN_{mnl}, lower index l, symmetric pair (n, l)
    s = S[m][n][l]; return sp.diff(qs, s).subs(val)/(1 if n == l else 2)*eta[l, l]
spatial = {(m, n, l): sp.simplify(Pc(m, n, l)) for m in (1, 2, 3) for n in (1, 2, 3) for l in rg}
P("nonzero P^{jk}_l for h = -2 Phi delta (static, so only d_j d_k acts):", {k: v for k, v in spatial.items() if v != 0})
ck("connection equation holds identically for generic Phi and F at leading order", all(v == 0 for v in spatial.values()))
val2 = dict(val); val2.update({S[a][m][m]: -2*ph[a]*(1 if m == 0 else sp.Rational(1, 2)) for a in rg for m in rg})
ck("control: unequal potentials (Psi = Phi/2) break it", any(sp.simplify((sp.diff(qs, S[m][n][l])).subs(val2)) != 0 for m in (1, 2, 3) for n in (1, 2, 3) for l in (1, 2, 3)))

# ------------------------------------------------------------------ GATE 2
P("=== GATE 2a: X^0 = T(t,r), X^i = R(t,r) n^i arbitrary; metric variation h_tt, h_tr, h_rr, h_ang about the local static metric (leading order flat)")
t, th, f, e = sp.symbols("t theta phi e", positive=True); X = [t, r, th, f]; pt = {th: sp.pi/2, f: 0}
T = sp.Function("T")(t, r); R = sp.Function("R")(t, r)
al, be, ga, de, mu_ = [sp.Function(k)(t, r) for k in ("al", "be", "ga", "de", "mu")]
nn = [sp.sin(th)*sp.cos(f), sp.sin(th)*sp.sin(f), sp.cos(th)]; XA = [T]+[R*k for k in nn]
Ji = sp.Matrix(4, 4, lambda A, m: sp.diff(XA[A], X[m])).subs(pt).inv().applyfunc(sp.simplify)
Gam = [[[sp.simplify(sum(Ji[a, A]*sp.diff(XA[A], X[m], X[k]).subs(pt) for A in rg)) for k in rg] for m in rg] for a in rg]
def tr1(x):
    x = sp.expand(x); return x.coeff(e, 0)+e*x.coeff(e, 1)
def lagr(Gam, fields, point):
    al, be, ga, de = fields
    h = sp.zeros(4); h[0, 0] = al; h[0, 1] = h[1, 0] = be; h[1, 1] = ga; h[2, 2] = r**2*de; h[3, 3] = r**2*sp.sin(th)**2*de
    g0 = sp.diag(-1, 1, r**2, r**2*sp.sin(th)**2); gf = g0+e*h
    dg = [[[sp.diff(gf[m, k], X[a]).subs(point) for k in rg] for m in rg] for a in rg]; g = gf.subs(point); gi0 = g0.subs(point).inv()
    gi = (gi0-e*gi0*h.subs(point)*gi0)
    N = [[[tr1(dg[a][m][k]-sum(Gam[l][a][m]*g[l, k]+Gam[l][a][k]*g[m, l] for l in rg)) for k in rg] for m in rg] for a in rg]
    return N, gi
# opaque-symbol evaluation keeps the expansion short: Q is evaluated on symbols for Gamma, then Gamma is put back
Gs = [[[0 if Gam[a][min(m, k)][max(m, k)] == 0 else sp.Symbol(f"G{a}{min(m,k)}{max(m,k)}") for k in rg] for m in rg] for a in rg]
back = {Gs[a][m][k]: Gam[a][m][k] for a in rg for m in rg for k in rg if Gs[a][m][k] != 0}
N1, gi1 = lagr(Gs, (al, be, ga, de), pt)
L = tr1(r**2*(1+e*(-al+ga+2*de)/2)*tr1(Qform(N1, gi1)))
Q0 = sp.expand(L.coeff(e, 0)/r**2); L1 = sp.expand(L.coeff(e, 1))
qr, constF = {}, True
for nm, fl in zip(("tt", "tr", "rr", "ang"), (al, be, ga, de)):
    dr, dt = L1.coeff(sp.diff(fl, r)), L1.coeff(sp.diff(fl, t)); q0 = L1.subs({sp.diff(fl, t): 0, sp.diff(fl, r): 0}).coeff(fl)
    qr[nm] = sp.expand(dr); constF &= sp.simplify(q0.subs(back)-sp.diff(dt.subs(back), t)-sp.diff(dr.subs(back), r)) == 0
    P(f"   E_{nm}: dF/dr multiplies {sp.factor(dr)}")
ck("control: constant F, the four equations hold for EVERY T, R (f(Q) = GR there)", constF)
P("=== GATE 2b: solve them (Gamma^a_mn written Gamn; 0 = t, 1 = r, 2 = theta)")
un = [Gs[1][2][2], Gs[1][0][0], Gs[0][0][1], Gs[0][0][0]]
ss = sp.solve([x.subs(Gs[1][3][3], Gs[1][2][2]) for x in qr.values()], un, dict=True)[0]   # equator: G^r_phph = G^r_thth
# the angular entries G233, G323 equal G2_12-type values; put R'/R and Rdot/R in by name
B, A = sp.symbols("b v")
def nm(x):
    x = sp.sympify(x)
    return sp.simplify(x.subs({s: (B if sp.simplify(v-sp.diff(R, r)/R) == 0 else A if sp.simplify(v-sp.diff(R, t)/R) == 0 else s) for s, v in back.items()}))
named = {str(k): nm(v) for k, v in ss.items()}; P("   with b = R'/R, v = Rdot/R:", named)
rate = Gs[1][0][1]
ck("result: G^r_thth = -r, G^r_tt = 0, G^t_tr = 2/r - 2b, G^t_tt = G^r_tr - 2v",
   sp.simplify(nm(ss[un[0]])+r) == 0 and nm(ss[un[1]]) == 0 and sp.simplify(nm(ss[un[2]])-2/r+2*B) == 0 and sp.simplify(nm(ss[un[3]])-rate+2*A) == 0)
P("   identity G^r_thth R' + G^t_thth Rdot = -R gives b = (1 + v G^t_thth)/r = 1/r up to (Hr/c)^2, so R = r exp(w(t)):")
P("   the rate v = dw/dt is the SAME at every radius where dF/dr is not zero, and T_tt/T_t = -v. A non-zero rate IS allowed.")
w = sp.Function("w")(t); s = sp.symbols("s"); Sf = sp.Function("S")(r); th_ = sp.Function("tau")(t)
def at(expr, Rv, Tv):
    return sp.simplify(expr.subs(back).subs({R: Rv, T: Tv}).doit())
v = sp.diff(w, t)
q_in = sp.simplify(at(Q0, r*sp.exp(w), th_).subs(sp.diff(th_, t, 2), -v*sp.diff(th_, t))); P("   Q of this connection:", q_in)
ck("Q_connection = -6 v^2 (control: FRW's -6 H^2 for v = -H)", sp.simplify(q_in+6*v**2) == 0)
q_S = at(Q0, r*sp.exp(w), th_+s*Sf).subs(sp.diff(th_, t, 2), -v*sp.diff(th_, t))
q_S1 = sp.simplify(sp.series(sp.simplify(q_S), s, 0, 2).removeO().coeff(s, 1)); P("   change of Q at first order in a radial re-slicing T -> T + s S(r):", q_S1)
Pt = sp.Function("Phi")(r)
cross = sp.simplify((L1.subs(back).subs({al: -2*Pt, be: 0, ga: -2*Pt, de: -2*Pt}).doit()/r**2 - Q0.subs(back)*(-2*Pt)*1).subs({R: r*sp.exp(w), T: th_}).doit().subs(sp.diff(th_, t, 2), -v*sp.diff(th_, t)))
P("   first-order cross term of Q with the galaxy's Phi:", cross, "(each term carries v^2 Phi or v times a slicing: negligible, Phi/c^2 ~ 1e-6)")
res = {k: at(x, r*sp.exp(w), th_).subs(sp.diff(th_, t, 2), -v*sp.diff(th_, t)) for k, x in qr.items()}; res = {k: sp.simplify(x) for k, x in res.items()}
P("   leftovers of the four conditions on R = r e^w, T_tt = -v T_t:", res)
ck("leftovers are second order in the rate only", all(sp.simplify(x.subs(sp.diff(w, t, 2), 0).subs(v, 0)) == 0 for x in res.values()) and res["tr"] == 0)
comov = at(qr["tr"], r*sp.exp(w), t); P("   same with cosmic time kept as T = t: E_tr leftover", comov, "(first order in v: not allowed where dF/dr is not zero)")

rs = 2*6.674e-11*1e11*1.98847e30/2.99792458e8**2/(50*3.0856775814913673e19)
P(f"   what the metric could absorb instead: a mass change in time. Size: (dM/dt)/(H M) = (v/H) (dlnF/dln r) / (r_s/r); r_s/r = {rs:.1e} at 50 kpc for 1e11 Msun, so {1/rs:.0e} masses per Hubble time")
P("=== GATE 2: the joined solution, per footing")
P("   where dF/dr is not zero: Q = -(6 v^2 + 2 g^2/c^4), v uniform; it must run continuously into the exterior Q = -6 H^2/c^2.")
P("   F never rises outward: in a zone with dF/dr not zero (any v) x mu(sqrt(u_v^2 + x^2)) = y fixes it; elsewhere it is constant.")
P("   isolated galaxy: F g r^2 = GM with x mu increasing, so g falls outward; |Q| falls outward; so F(inside) >= F(FRW) everywhere, for every v.")
C = 2.99792458e8; MPC = 3.0856775814913673e22; mu = lambda u: u/(1+u); nu = lambda y: .5+math.sqrt(.25+1/y)
def bis(fn, lo, hi):
    for _ in range(300):
        m = math.sqrt(lo*hi); lo, hi = (m, hi) if fn(m) < 0 else (lo, m)
    return math.sqrt(lo*hi)
words = {}
for fo, a0 in (("canonical", 9.3603e-11), ("alt", 1.1312e-10)):
    for h0 in (67.4, 73.0):
        uF = 0.0 if MUT else math.sqrt(3)*C*h0*1e3/MPC/a0; row = {}
        for y in (0.01, 0.1, 1.0):
            best = {}
            for frac in (0.0, 0.5, 1.0):          # v / H inside
                vin = frac*uF; x = bis(lambda x: x*mu(math.hypot(vin, x))-y, 1e-12, 1e12)
                Fv = mu(math.hypot(vin, x)); F = max(Fv, mu(uF)) if uF else Fv     # F = const = F_FRW once |Q| has fallen to the FRW value
                best[f"v={frac}H"] = 1/F
            m = max(best.values()); row[y] = dict(nu_eff=best, best=m, nu=nu(y), dex=math.log10(m/nu(y)))
        gw = uF; lost = abs(row[0.1]["dex"]) > 0.1
        P(f"[{fo}] H0 {h0}: u_F {uF:.3f}; ceiling 1/F_FRW = {1/mu(uF) if uF else float('inf'):.4f}; law zone ends where g = {gw:.1f} a0 at the latest (v = 0); " +
          "; ".join(f"y {y}: best nu_eff {d_['best']:.4f} vs nu {d_['nu']:.4f} ({d_['dex']:+.3f} dex)" for y, d_ in row.items()))
        OUT[f"{fo}_{h0}"] = {str(k): x for k, x in row.items()}
        if h0 == 67.4:
            words[fo] = "LAW LOST" if lost else "LAW KEPT"
g1 = "PASSES" if all(v_ for k, v_ in CHK.items() if not k.startswith(("control: constant", "result", "Q_conn", "left"))) else "FAILS"
allok = all(CHK.values()); OUT.update(checks=CHK, gate1=g1, gate2=words); P(f"checks {sum(CHK.values())}/{len(CHK)}")
for fo, w_ in words.items():
    fin = "FAILS AT 2 (expansion)" if w_ == "LAW LOST" else "SURVIVES GATE 2"
    P(f"WORD [{fo}]: gate 1 {g1} (leading weak-field order); gate 2 {w_} -> {fin}"); OUT["word_"+fo] = fin
tag = "_MUTATE" if MUT else ""
open(os.path.join(HERE, f"nwt13{tag}.out"), "w").write("\n".join(LOG)+"\n"); json.dump(OUT, open(os.path.join(HERE, f"nwt13{tag}.json"), "w"), indent=1, default=str)
sys.exit(1 if MUT and all(x == "LAW KEPT" for x in words.values()) else (0 if allok else 2))
