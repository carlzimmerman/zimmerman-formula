"""Reader check V7(a): density of action (A), Lean definitions against QX17's text. One process."""
import os, re, random, sys, time
import mpmath as mp, sympy as sp
mp.mp.dps = 50
R4 = range(4); H = mp.mpf(10)**-13
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..")) + "/"
src = open(REPO+"fable_independent_2026/lean_2026/BHS1/Variations.lean").read()
topy = lambda s: re.sub(r"G (\d) (\d)", r"G[\1][\2]", s)
det_src = topy(re.search(r"def det4 \(G : M4\) : ℝ := (.*)", src).group(1))
cof_src = topy(re.search(r"def cof \(G : M4\) : M4 := (.*)", src).group(1)).replace("![", "[")
# "G[0][0]" is untouched by the "![" replacement
det4 = eval("lambda G: "+det_src); cof = eval("lambda G: "+cof_src)

# ---------- LEAN SIDE: pd is a limit of difference quotients, everything else copied line by line ----------
def pd(i, F, x):
    a, b = list(x), list(x); a[i] += H; b[i] -= H
    return (F(a)-F(b))/(2*H)
def memo(f):
    c = {}
    def g(x):
        k = tuple(x)
        if k not in c: c[k] = f(k)
        return c[k]
    return g
class Lean:
    def __init__(s, Gf, tau, P, lam):
        s.Gf, s.tau, s.P, s.lam = memo(Gf), tau, P, lam
        s.low = memo(lambda x: s._gl(s.Gf(x))); s.Gam = memo(s._Gam)
    @staticmethod
    def _gl(G):
        d, c = det4(G), cof(G); return [[c[b][a]/d for b in R4] for a in R4]
    def _Gam(s, x):
        G = s.Gf(x); L = [[[pd(k, lambda y: s.low(y)[a][b], x) for b in R4] for a in R4] for k in R4]
        return [[[sum(G[a][d]*(L[b][d][c]+L[c][d][b]-L[d][b][c])/2 for d in R4) for c in R4] for b in R4] for a in R4]
    def Ric(s, x):
        g = s.Gam(x)
        dG = [[[[pd(k, lambda y: s.Gam(y)[a][b][c], x) for c in R4] for b in R4] for a in R4] for k in R4]
        return [[sum(dG[a][a][b][c]-dG[c][a][b][a] for a in R4)
                 + sum(g[a][a][e]*g[e][b][c]-g[a][c][e]*g[e][b][a] for a in R4 for e in R4) for c in R4] for b in R4]
    def Rs(s, x):
        r, G = s.Ric(x), s.Gf(x); return sum(G[b][c]*r[b][c] for b in R4 for c in R4)
    def sq(s, x): return 1/mp.sqrt(-det4(s.Gf(x)))
    def LEH(s, Lam, K, x): return s.sq(x)*(s.Rs(x)-2*Lam)/(4*K)
    def Ldens(s, mu, gam, K, W, F, x, sgnA=1):
        G = s.Gf(x); gl = s._gl(G)
        dG = [[[pd(c, lambda y: s.Gf(y)[a][b], x) for b in R4] for a in R4] for c in R4]
        T1 = [pd(a, s.tau, x) for a in R4]
        T2 = [[pd(a, lambda y: pd(b, s.tau, y), x) for b in R4] for a in R4]
        P = s.P(x); dP = [[pd(b, lambda y: s.P(y)[c], x) for c in R4] for b in R4]; lam = s.lam(x)
        dgl = [[[-sum(gl[a][d]*dG[c][d][e]*gl[e][b] for d in R4 for e in R4) for b in R4] for a in R4] for c in R4]
        Gm = [[[sum(G[a][d]*(dgl[b][d][c]+dgl[c][d][b]-dgl[d][b][c])/2 for d in R4) for c in R4] for b in R4] for a in R4]
        Q = mp.sqrt(-sum(G[a][b]*T1[a]*T1[b] for a in R4 for b in R4))
        nl = [-T1[a]/Q for a in R4]; nu = [sum(G[a][b]*nl[b] for b in R4) for a in R4]
        dQ = [-(sum(dG[a][c][d]*T1[c]*T1[d] for c in R4 for d in R4)
                + sum(G[c][d]*(T2[a][c]*T1[d]+T1[c]*T2[a][d]) for c in R4 for d in R4))/(2*Q) for a in R4]
        dnl = [[-T2[a][b]/Q+T1[b]*dQ[a]/Q**2 for b in R4] for a in R4]
        A = [sum(nu[a]*(dnl[a][m]-sum(Gm[c][a][m]*nl[c] for c in R4)) for a in R4) for m in R4]
        Pi = (sum(G[b][c]*(dP[b][c]-sum(Gm[d][b][c]*P[d] for d in R4)) for b in R4 for c in R4)
              - sum(G[b][c]*P[b]*A[c] for b in R4 for c in R4))
        PP = sum(G[a][b]*P[a]*P[b] for a in R4 for b in R4); Pn = mp.sqrt(max(PP, 0))      # Real.sqrt
        S = 1/mp.sqrt(-det4(G))
        val = S*(mu**2*(Q-1)**2/(2*K)+sgnA*sum(G[a][b]*P[a]*A[b] for a in R4 for b in R4)-W(K*Pn)-gam*F(Pi)
                 + lam*sum(nu[a]*P[a] for a in R4))
        return val, dict(Q=Q, Pi=Pi, PP=PP, nP=sum(nu[a]*P[a] for a in R4))

# ---------- QX17 SIDE: exact derivatives (sympy) of the fields; other formulas of QX17's table ----------
X = sp.symbols("x0:4")
def qx17(Gs, taus, Ps, lams, Lam, mu, gam, K, W, F, x, form=2):
    sub = dict(zip(X, x)); ev = lambda e: mp.mpf(sp.N(e.subs(sub), 50)) if hasattr(e, "subs") else mp.mpf(e)
    M = lambda f: mp.matrix(4, 4, ) if f is None else mp.matrix([[f(a, b) for b in R4] for a in R4])
    G = M(lambda a, b: ev(Gs[a, b])); g = G**-1
    G1 = [M(lambda a, b: ev(sp.diff(Gs[a, b], X[c]))) for c in R4]
    G2 = [[M(lambda a, b: ev(sp.diff(Gs[a, b], X[c], X[d]))) for d in R4] for c in R4]
    g1 = [-g*G1[c]*g for c in R4]
    g2 = [[-g1[d]*G1[c]*g-g*G2[c][d]*g-g*G1[c]*g1[d] for d in R4] for c in R4]
    # curvature: fully lowered Riemann tensor from second derivatives of g_ab, MTW sign, then two contractions
    GL = [[[(g1[b][e, c]+g1[c][e, b]-g1[e][b, c])/2 for c in R4] for b in R4] for e in R4]          # Gamma_{e,bc}
    def Rm(a, b, c, d):
        r = (g2[b][c][a, d]+g2[a][d][b, c]-g2[a][c][b, d]-g2[b][d][a, c])/2
        return r+sum(G[e, f]*(GL[e][b][c]*GL[f][a][d]-GL[e][b][d]*GL[f][a][c]) for e in R4 for f in R4)
    R = sum(G[a, c]*G[b, d]*Rm(a, b, c, d) for a in R4 for b in R4 for c in R4 for d in R4)
    rg = mp.sqrt(-mp.det(g))
    dlnrg = [sum(G[a, b]*g1[c][a, b] for a in R4 for b in R4)/2 for c in R4]
    t1 = [ev(sp.diff(taus, X[a])) for a in R4]; t2 = [[ev(sp.diff(taus, X[a], X[b])) for b in R4] for a in R4]
    Q2 = -sum(G[a, b]*t1[a]*t1[b] for a in R4 for b in R4); Q = mp.sqrt(Q2)
    dl = [-sum(G1[c][a, b]*t1[a]*t1[b]+2*G[a, b]*t1[a]*t2[b][c] for a in R4 for b in R4)/(2*Q2) for c in R4]
    n = [-t/Q for t in t1]; nU = [sum(G[a, b]*n[b] for b in R4) for a in R4]
    A = [-(dl[m]+n[m]*sum(nU[r]*dl[r] for r in R4)) for m in R4]                         # A_m = -h_m^n d_n ln Q
    P = [ev(p) for p in Ps]; PU = [sum(G[a, b]*P[b] for b in R4) for a in R4]
    divP = sum(G1[m][m, b]*P[b]+G[m, b]*ev(sp.diff(Ps[b], X[m])) for m in R4 for b in R4)
    Pi = divP+sum(PU[m]*(dl[m]+dlnrg[m]) for m in R4)                                     # (Q rg)^-1 d(Q rg P^m)
    # QX17's table gives two expressions; they differ by (n.P) n^m d_m ln Q, so they agree only where n.P = 0
    if form == 1: Pi = divP+sum(PU[m]*dlnrg[m] for m in R4)-sum(PU[m]*A[m] for m in R4)     # nabla.P - P.A
    absP = mp.sqrt(sum(PU[a]*P[a] for a in R4))
    brace = ((R-2*Lam+2*mu**2*(Q-1)**2)/(4*K)+sum(PU[m]*A[m] for m in R4)-W(K*absP)-gam*F(Pi)
             + ev(lams)*sum(nU[m]*P[m] for m in R4))
    return rg*brace, R

rnd = random.Random(20261227)
u = lambda s=1.0: sp.Rational(rnd.randint(-1000, 1000), 1000)*sp.Rational(str(s))
def rfun(s): return u(s)+sum(u(s)*X[i] for i in R4)+sum(u(s)*X[i]*X[j] for i in R4 for j in R4 if i <= j)+u(s)*sp.sin(X[0]+u()*X[1]+X[2]*X[3])
def num(e): f = sp.lambdify(X, e, "mpmath"); return lambda x: f(*x)
t0 = time.time(); worst = 0; worst2f = 0; worst2t = 0; worstR = 0; least = {}
eta = sp.diag(-1, 1, 1, 1)
for trial in range(4):
    E = sp.zeros(4)
    for a in R4:
        for b in range(a, 4): E[a, b] = E[b, a] = rfun(0.04)
    Gs = eta+E; taus = X[0]*sp.Rational(6, 5)+rfun(0.05); lams = rfun(0.5)
    Ps = [u(0.05)]+[sp.Rational(1, 2)+rfun(0.1) for _ in range(3)]
    Lam, mu, gam, K = [mp.mpf(rnd.randint(300, 1500))/1000 for _ in range(4)]
    a0 = mp.mpf(4)
    tangent = trial == 3
    if tangent:      # impose n.P = 0 as a field identity
        t = [sp.diff(taus, X[a]) for a in R4]; GU = [sum(Gs[a, b]*t[b] for b in R4) for a in R4]
        c = sum(GU[a]*Ps[a] for a in R4)/sum(GU[a]*t[a] for a in R4); Ps = [Ps[a]-t[a]*c for a in R4]
    if trial == 1: W = lambda p: a0**2/K*(-p/a0-mp.log(1-p/a0)); F = lambda y: max(y, 0)**2/2
    else: W = lambda p: p**2*mp.mpf("0.7")+p**3/3; F = lambda y: y**2/2+y**3/5+y/7
    gn = [[num(Gs[a, b]) for b in R4] for a in R4]; pn = [num(p) for p in Ps]
    L = Lean(lambda x: [[mp.mpf(gn[a][b](x)) for b in R4] for a in R4], num(taus), lambda x: [mp.mpf(q(x)) for q in pn], num(lams))
    for pt in range(2):
        xs = [sp.Rational(rnd.randint(-500, 500), 1000) for _ in R4]; x = [mp.mpf(q.p)/q.q for q in xs]
        eh = L.LEH(Lam, K, x); m, info = L.Ldens(mu, gam, K, W, F, x)
        mbad, _ = L.Ldens(mu, gam, K, W, F, x, sgnA=-1)
        q, R = qx17(Gs, taus, Ps, lams, Lam, mu, gam, K, W, F, xs, form=1)
        q2, _ = qx17(Gs, taus, Ps, lams, Lam, mu, gam, K, W, F, xs, form=2); r2 = abs(eh+m-q2)/abs(q)
        if tangent: worst2t = max(worst2t, r2)
        else: worst2f = max(worst2f, r2)
        rel = abs(eh+m-q)/abs(q); relR = abs(L.Rs(x)-R)/abs(R); relbad = abs(eh+mbad-q)/abs(q)
        worst = max(worst, rel); worstR = max(worstR, relR); least["P.A"] = min(least.get("P.A", 9), relbad)
        # other wrong signs: change one term on the Lean side, by its own size
        S = L.sq(x); parts = {"R": 2*S*L.Rs(x)/(4*K), "Lam": 4*S*Lam/(4*K), "mu": 2*S*mu**2*(info["Q"]-1)**2/(2*K),
          "W": 2*S*W(K*mp.sqrt(info["PP"])), "gamF": 2*S*gam*F(info["Pi"]), "lam n.P": 2*S*num(lams)(x)*info["nP"]}
        for k, v in parts.items(): least.setdefault(k, []).append(abs(v/q)) if isinstance(least.get(k, []), list) else None
        print(f"trial {trial} pt {pt}: L={mp.nstr(q,12)} rel diff {mp.nstr(rel,3)}  R={mp.nstr(R,6)} rel {mp.nstr(relR,3)}"
              f"  Q={mp.nstr(info['Q'],4)} Pi={mp.nstr(info['Pi'],4)} n.P={mp.nstr(info['nP'],3)}  wrong sign of P.A: {mp.nstr(relbad,3)}  other form of Pi: {mp.nstr(r2,3)}", flush=True)
print("WORST rel diff density", mp.nstr(worst, 3), " Ricci scalar", mp.nstr(worstR, 3))
print("second form of Pi: worst rel diff, n.P free", mp.nstr(worst2f, 3), "; n.P = 0", mp.nstr(worst2t, 3))
print("wrong sign of one term, rel change (largest over points):", {k: mp.nstr(max(v) if isinstance(v, list) else v, 3) for k, v in least.items()})

# ---------- Lean's own Ricci on three known spaces ----------
def spher(v, s):   # the statement's gS
    return lambda x: [[mp.mpf(-1), v(x[1]), 0, 0], [v(x[1]), s(x[1]), 0, 0], [0, 0, 1/x[1]**2, 0], [0, 0, 0, 1/(x[1]*mp.sin(x[2]))**2]]
def ein(Gf, Lam, x):
    L = Lean(Gf, None, None, None); r, R, g = L.Ric(x), L.Rs(x), L.low(x)
    return max(abs(r[b][c]-R*g[b][c]/2+Lam*g[b][c]) for b in R4 for c in R4), R
x = [mp.mpf("0.3"), mp.mpf("1.7"), mp.mpf("1.1"), mp.mpf("0.4")]; Lm = mp.mpf("0.3")
f = lambda M: (lambda r: 1-2*M/r-Lm*r*r/3)
for M, E in [(1, 1), (1, 2), (1, mp.mpf("0.5")), (mp.mpf("-0.4"), 2), (0, 1)]:
    e, R = ein(spher(lambda r: mp.sqrt(E*E-f(M)(r)), f(M)), Lm, x)
    print("SdS M,E =", mp.nstr(M, 3), mp.nstr(E, 3), " max|G+Lam g| =", mp.nstr(e, 3), " R/Lam =", mp.nstr(R/Lm, 8))
h = mp.sqrt(Lm)    # Nariai: ds^2 = -dT^2 + (dy - h y dT)^2 + dOmega^2/Lam ; clock T: G^TT = -1, static, free fall
nar = lambda x: [[mp.mpf(-1), -h*x[1], 0, 0], [-h*x[1], 1-(h*x[1])**2, 0, 0], [0, 0, Lm, 0], [0, 0, 0, Lm/mp.sin(x[2])**2]]
e, R = ein(nar, Lm, x); print("NARIAI (constant area radius), clock T with G^TT=-1: max|G+Lam g| =", mp.nstr(e, 3), " R/Lam =", mp.nstr(R/Lm, 8))
print("seconds", round(time.time()-t0, 1))
