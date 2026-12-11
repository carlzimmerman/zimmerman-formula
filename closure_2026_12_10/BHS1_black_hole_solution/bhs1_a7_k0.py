"""BHS1 A7 K0: checks of BHS1/Stationary.lean against independent computations of the same jet density (Ldens of
A6, re-implemented here). The independent eps-derivative is a complex-step derivative Im L(j + i h k)/h with
h = 1e-70 at 150 mpmath digits (error O(h^2), far below the 1e-40 tolerance); symbolic eps-differentiation of the
whole density in sympy was too slow (first run stopped, departure).
 (i)   combined line: d/d eps of Ldens(j + eps k) at 0, all slots at once, against Lean's Dline, on seeded
       random rational jets with P = dP = 0;
 (ii)  chart identity: on the PG Schwarzschild-de Sitter chart (s = +1 and -1) at random points, the d/d eps of
       Ldens(j0(x) + eps kj(delta, x)) against EL_g . delta G + sum_b d_b J_b with J_b = -gam F'(0) sqrt(-g) g^bc
       delta P_c, for explicit polynomial-bump variations of every field (60 digits);
 (iii) quadrature: int D over a coordinate box containing the bump support, W(0) = F(0) = 0, tensor Gauss-Legendre;
       D by complex-step differentiation of a numpy port of Ldens; expected 0 against the scale int |D|.
--mutate: (i) drops the dP (piK) term; (ii) flips the flux sign. Both must fail.
Carl's decision (2026-12-10). Information only."""
import json, random, sys
import numpy as np
import sympy as sp
import mpmath as mp

mp.mp.dps = 150
HCS = mp.mpf('1e-70')

MUT = '--mutate' in sys.argv
random.seed(20261211)
R = lambda: sp.Rational(random.randint(-9, 9), random.randint(5, 13))
eps = sp.Symbol('eps')
rng = range(4)
mu, gam, K, lam0 = sp.Rational(7, 5), sp.Rational(3, 4), sp.Rational(5, 2), sp.Rational(-2, 7)
w0, w2, f0, f1, f2 = sp.Rational(1, 3), sp.Rational(2, 7), sp.Rational(-3, 11), sp.Rational(5, 9), sp.Rational(4, 13)


def make_L(w0, w2, f0, f1, f2, sqrt, det, inv, mu, gam, K):
    """Ldens of A6 (BHS1/Variations.lean), generic in the arithmetic back end."""
    F = lambda x: f0 + f1 * x + f2 * x**2

    def Ldens(G, dG, T1, T2, P, dP, lam):
        g = inv(G); Sg = 1 / sqrt(-det(G))
        dgl = [[[-sum(g[a][d] * dG[c][d][e] * g[e][b] for d in rng for e in rng) for b in rng] for a in rng]
               for c in rng]
        Gm = [[[sum(G[a][d] * (dgl[b][d][c] + dgl[c][d][b] - dgl[d][b][c]) for d in rng) / 2 for c in rng]
               for b in rng] for a in rng]
        Q = sqrt(-sum(G[a][b] * T1[a] * T1[b] for a in rng for b in rng))
        nl = [-T1[a] / Q for a in rng]
        nu = [sum(G[a][b] * nl[b] for b in rng) for a in rng]
        dQ = [-(sum(dG[a][c][d] * T1[c] * T1[d] for c in rng for d in rng) +
                sum(G[c][d] * (T2[a][c] * T1[d] + T1[c] * T2[a][d]) for c in rng for d in rng)) / (2 * Q) for a in rng]
        dnl = [[-T2[a][b] / Q + T1[b] * dQ[a] / Q**2 for b in rng] for a in rng]
        A = [sum(nu[a] * (dnl[a][m] - sum(Gm[c][a][m] * nl[c] for c in rng)) for a in rng) for m in rng]
        Pi = sum(G[b][c] * (dP[b][c] - sum(Gm[d][b][c] * P[d] for d in rng)) for b in rng for c in rng) - \
            sum(G[b][c] * P[b] * A[c] for b in rng for c in rng)
        Pn2 = sum(G[a][b] * P[a] * P[b] for a in rng for b in rng)
        Wt = w0 + w2 * K**2 * Pn2  # W(K|P|) with W = w0 + w2 x^2, written without the kink
        L = Sg * (mu**2 * (Q - 1)**2 / (2 * K) + sum(G[a][b] * P[a] * A[b] for a in rng for b in rng) - Wt
                  - gam * F(Pi) + lam * sum(nu[a] * P[a] for a in rng))
        return L, dict(g=g, Sg=Sg, Gm=Gm, Q=Q, nu=nu, A=A)
    return Ldens


sp_inv = lambda G: (lambda M: [[M[a, b] for b in rng] for a in rng])(sp.Matrix(G).adjugate() / sp.Matrix(G).det())
sp_det = lambda G: sp.Matrix(G).det(method='berkowitz')
LdS = make_L(w0, w2, f0, f1, f2, sp.sqrt, sp_det, sp_inv, mu, gam, K)
mpq = lambda q: mp.mpf(sp.Rational(q).p) / sp.Rational(q).q
LdM = make_L(*(mpq(c) for c in (w0, w2, f0, f1, f2)), mp.sqrt, lambda G: mp.det(mp.matrix(G)),
             lambda G: (lambda M: [[M[a, b] for b in rng] for a in rng])(mp.matrix(G) ** -1), mpq(mu), mpq(gam), mpq(K))
num = lambda x: sp.N(x, 60)


def tomp(e):
    return e if isinstance(e, (mp.mpf, mp.mpc)) else mp.mpf(str(sp.N(e, 160)))


def cstep(j, k):
    """complex-step d/d eps of Ldens(j + eps k) at 0, in mpmath."""
    jm = [[[tomp(j[0][a][b]) for b in rng] for a in rng], [[[tomp(j[1][c][a][b]) for b in rng] for a in rng] for c in rng],
          [tomp(j[2][a]) for a in rng], [[tomp(j[3][a][b]) for b in rng] for a in rng], [tomp(j[4][a]) for a in rng],
          [[tomp(j[5][a][b]) for b in rng] for a in rng], tomp(j[6])]
    km = [[[tomp(k[0][a][b]) for b in rng] for a in rng], [[[tomp(k[1][c][a][b]) for b in rng] for a in rng] for c in rng],
          [tomp(k[2][a]) for a in rng], [[tomp(k[3][a][b]) for b in rng] for a in rng], [tomp(k[4][a]) for a in rng],
          [[tomp(k[5][a][b]) for b in rng] for a in rng], tomp(k[6])]
    return sp.Float(str(mp.im(LdM(*add(jm, km, mp.mpc(0, HCS)))[0]) / HCS), 100)
out, worst = [], sp.Integer(0)


def rec(part, name, lean, sym):
    global worst
    d = abs(num(lean - sym)); worst = max(worst, d)
    out.append(dict(part=part, check=name, lean=str(num(lean))[:30], independent=str(num(sym))[:30],
                    diff=str(sp.N(d, 5))))


def add(j, k, e):
    return [[[j[0][a][b] + e * k[0][a][b] for b in rng] for a in rng],
            [[[j[1][c][a][b] + e * k[1][c][a][b] for b in rng] for a in rng] for c in rng],
            [j[2][a] + e * k[2][a] for a in rng],
            [[j[3][a][b] + e * k[3][a][b] for b in rng] for a in rng],
            [j[4][a] + e * k[4][a] for a in rng],
            [[j[5][a][b] + e * k[5][a][b] for b in rng] for a in rng],
            j[6] + e * k[6]]


# ---------------- (i) combined line on random rational jets ----------------
for trial in range(3):
    G = [[(-1 if a == b == 0 else (1 if a == b else 0)) + R() / 6 for b in rng] for a in rng]
    for a in rng:
        for b in range(a): G[a][b] = G[b][a]
    j = [G, [[[R() for b in rng] for a in rng] for c in rng], [1 + R() / 5] + [R() / 5 for _ in range(3)],
         [[R() for b in rng] for a in rng], [0] * 4, [[0] * 4 for _ in rng], lam0]
    k = [[[R() for b in rng] for a in rng], [[[R() for b in rng] for a in rng] for c in rng], [R() for _ in rng],
         [[R() for b in rng] for a in rng], [R() for _ in rng], [[R() for b in rng] for a in rng], R()]
    sym = cstep(j, k)
    _, aux = LdS(*j)
    g, Sg, Gm, Q, nu, A = aux['g'], aux['Sg'], aux['Gm'], aux['Q'], aux['nu'], aux['A']
    T1, kG, kT1, kP, kdP = j[2], k[0], k[2], k[4], k[5]
    sK = -sum(kG[a][b] * T1[a] * T1[b] + G[a][b] * kT1[a] * T1[b] + G[a][b] * T1[a] * kT1[b] for a in rng for b in rng)
    piK = sum(G[b][c] * (kdP[b][c] - sum(Gm[d][b][c] * kP[d] for d in rng)) for b in rng for c in rng) - \
        sum(G[b][c] * kP[b] * A[c] for b in rng for c in rng)
    Wf, Ff = w0, f0
    lean = (-sp.Rational(1, 2) * Sg * sum(g[n][m] * kG[m][n] for m in rng for n in rng)) * \
        (mu**2 * (Q - 1)**2 / (2 * K) - Wf - gam * Ff) + \
        Sg * (mu**2 * (2 * (Q - 1) * (sK / (2 * Q))) / (2 * K) + sum(G[a][b] * kP[a] * A[b] for a in rng for b in rng)
              - (0 if MUT else gam * f1 * piK) + j[6] * sum(nu[a] * kP[a] for a in rng))
    rec('i', f't{trial} Dline (all slots)', lean, sym)

# ---------------- PG SdS chart and variations (symbolic) ----------------
x = sp.symbols('T r theta phi', real=True)
Mv, Lv = sp.Rational(1), sp.Rational(1, 100)
# box inside US = {0 < r, 0 < f < 1} for M = 1, Lam = 1/100: r in [4, 8], theta in [1/2, 13/5]
box = [(-1, 1), (4, 8), (sp.Rational(1, 2), sp.Rational(13, 5)), (-1, 1)]
bump = sp.Integer(1)
for i, (lo, hi) in enumerate(box):
    t = (2 * x[i] - (lo + hi)) / (hi - lo)
    bump *= (1 - t**2)**4
random.seed(7)
cG = [[R() for b in rng] for a in rng]
cP = [R() for _ in rng]
dG_var = [[cG[a][b] * bump * (1 + x[1] / 10) for b in rng] for a in rng]
dT_var = R() * bump * (1 + x[0] * x[2] / 5)
dP_var = [cP[c] * bump * (1 + x[c] / 7) for c in rng]
dl_var = R() * bump


def chart(s):
    v = s * sp.sqrt(2 * Mv / x[1] + Lv * x[1]**2 / 3)
    gi = sp.Matrix([[-1, v, 0, 0], [v, 1 - v**2, 0, 0], [0, 0, 1 / x[1]**2, 0],
                    [0, 0, 0, 1 / (sp.sin(x[2])**2 * x[1]**2)]])  # gicf of BHS1/Covariant.lean
    sqrtg = x[1]**2 * sp.sin(x[2])
    gm = gi.inv()
    j0 = [[[gi[a, b] for b in rng] for a in rng], [[[sp.diff(gi[a, b], x[c]) for b in rng] for a in rng] for c in rng],
          [1, 0, 0, 0], [[0] * 4 for _ in rng], [0] * 4, [[0] * 4 for _ in rng], 0]
    kj = [dG_var, [[[sp.diff(dG_var[a][b], x[c]) for b in rng] for a in rng] for c in rng],
          [sp.diff(dT_var, x[a]) for a in rng], [[sp.diff(dT_var, x[a], x[b]) for b in rng] for a in rng],
          dP_var, [[sp.diff(dP_var[c], x[b]) for c in rng] for b in rng], dl_var]
    return gi, gm, sqrtg, j0, kj


def at(e, pt):
    return e.subs(dict(zip(x, pt))) if isinstance(e, sp.Basic) else e


def jet_at(jet, pt):
    return [[[num(at(jet[0][a][b], pt)) for b in rng] for a in rng],
            [[[num(at(jet[1][c][a][b], pt)) for b in rng] for a in rng] for c in rng],
            [num(at(jet[2][a], pt)) for a in rng], [[num(at(jet[3][a][b], pt)) for b in rng] for a in rng],
            [num(at(jet[4][a], pt)) for a in rng], [[num(at(jet[5][a][b], pt)) for b in rng] for a in rng],
            num(at(jet[6], pt))]


# ---------------- (ii) pointwise chart identity ----------------
random.seed(11)
for s in (1, -1):
    gi, gm, sqrtg, j0, kj = chart(s)
    fs = (-1 if MUT else 1)
    J = [-fs * gam * f1 * sqrtg * sum(gi[b, c] * dP_var[c] for c in rng) for b in rng]
    divJ = sum(sp.diff(J[b], x[b]) for b in rng)
    ELgdG = sum(sp.Rational(1, 2) * sqrtg * gm[n, m] * (w0 + gam * f0) * dG_var[m][n] for m in rng for n in rng)
    for p in range(3):
        pt = [sp.Rational(random.randint(-8, 8), 10), sp.Rational(random.randint(42, 78), 10),
              sp.Rational(random.randint(6, 25), 10), sp.Rational(random.randint(-8, 8), 10)]
        jj, kk = jet_at(j0, pt), jet_at(kj, pt)
        sym = cstep(jj, kk)
        lean = num(at(ELgdG, pt) + at(divJ, pt))
        rec('ii', f's={s:+d} pt{p} D = ELg.dG + div J', lean, sym)

# ---------------- (iii) quadrature of int D over the box, W(0) = F(0) = 0 ----------------
LdN = make_L(0.0, float(w2), 0.0, float(f1), float(f2), np.sqrt, np.linalg.det, np.linalg.inv,
             float(mu), float(gam), float(K))
quad = {}
nodes = [8, 16, 16, 8]  # T, phi: the integrand is a polynomial of degree <= 12 there (exact); r, theta smooth
for s in (1, -1):
    gi, gm, sqrtg, j0, kj = chart(s)
    fj = sp.lambdify(x, j0[:4], 'numpy')
    fk = sp.lambdify(x, kj, 'numpy')
    gl1 = [np.polynomial.legendre.leggauss(n) for n in nodes]
    tot, totabs = 0.0, 0.0
    for i0, (t0, w_0) in enumerate(zip(*gl1[0])):
        for t1, w_1 in zip(*gl1[1]):
            for t2, w_2 in zip(*gl1[2]):
                for t3, w_3 in zip(*gl1[3]):
                    ts = (t0, t1, t2, t3)
                    pt = [float(box[i][0] + (box[i][1] - box[i][0]) * (ts[i] + 1) / 2) for i in rng]
                    w = w_0 * w_1 * w_2 * w_3 * np.prod([float(box[i][1] - box[i][0]) / 2 for i in rng])
                    G0, dG0, T10, T20 = fj(*pt)
                    jj = [np.array(G0, float), np.array(dG0, float), np.array(T10, float), np.array(T20, float),
                          np.zeros(4), np.zeros((4, 4)), 0.0]
                    kk = fk(*pt)
                    kk = [np.array(kk[0], float), np.array(kk[1], float), np.array(kk[2], float),
                          np.array(kk[3], float), np.array(kk[4], float), np.array(kk[5], float), float(kk[6])]
                    h = 1e-30
                    jc = [jj[i] + 1j * h * kk[i] for i in range(7)]
                    jc = [jc[0].tolist(), jc[1].tolist(), jc[2].tolist(), jc[3].tolist(), jc[4].tolist(),
                          jc[5].tolist(), jc[6]]
                    D = (LdN(*jc)[0]).imag / h
                    tot += w * D; totabs += w * abs(D)
    quad[s] = dict(int_D=tot, int_absD=totabs, ratio=tot / totabs)

ok_quad = all(abs(q['ratio']) < 1e-8 for q in quad.values())
res = dict(mutate=MUT, worst_abs_diff_i_ii=str(sp.N(worst, 5)), n_compared=len(out), checks=out,
           quadrature=quad, nodes=nodes, box=[[str(a), str(b)] for a, b in box], quad_ok=ok_quad,
           K0_PASS=bool((worst < sp.Float('1e-40')) and ok_quad))
for o in out:
    print(f"({o['part']}) {o['check']:34s} lean {o['lean']:>32s}  indep {o['independent']:>32s}  diff {o['diff']}")
for s, q in quad.items():
    print(f"(iii) s={s:+d} int D = {q['int_D']:.3e}  int|D| = {q['int_absD']:.3e}  ratio {q['ratio']:.3e}")
print('worst |diff| (i,ii)', res['worst_abs_diff_i_ii'], ' quad_ok', ok_quad,
      ' K0_PASS' if res['K0_PASS'] else ' K0_FAIL')
json.dump(res, open(sys.argv[0].replace('.py', '_MUTATE.json' if MUT else '.json'), 'w'), indent=1)
