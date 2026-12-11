"""BHS1 A9 K0: independent sympy check of the PG-SdS stealth hole at f = 0 and f < 0 points.

Metric ds^2 = -(1 - v^2) dT^2 + 2 v dT dr + dr^2 + r^2 dOmega^2, v = s sqrt(2M/r + Lam r^2/3), f = 1 - v^2.
At exact points (M, Lam, r, theta) with f = 0 (both horizons) and f < 0 (black-hole interior; beyond the
cosmological horizon), s = +1 and s = -1:
  E = G + Lam g = 0 (all 16 components), Q = sqrt(-g^ab T_a T_b) = 1, n.n = -1 with n_a = -d_aT,
  acceleration A_m = n^a nabla_a n_m = 0, g_TT = -f, n^r = -v;
  the wrong-f mutations (3 Lam/2 in v; an added r/10 in v^2, not a vacuum metric) are nonzero at the same points.
(A first draft used 3M/r in place of 2M/r as the second mutation; that is Schwarzschild-de Sitter with mass 3M/2,
a solution, so it was replaced before this run's result was recorded.)
--mutate plants a false expectation (g_TT < 0 at an f < 0 point) and must exit 1; it writes its own JSON.
"""
import json, os, sys
import sympy as sp

MUT = '--mutate' in sys.argv
T, r, th, ph = sp.symbols('T r theta phi')
X = [T, r, th, ph]
M, Lam, s = sp.symbols('M Lam s')


def geometry(vexpr, Lv):
    g = sp.Matrix([[-(1 - vexpr**2), vexpr, 0, 0], [vexpr, 1, 0, 0], [0, 0, r**2, 0],
                   [0, 0, 0, r**2*sp.sin(th)**2]])
    gi = g.inv()
    Gam = [[[sum(gi[a, d]*(sp.diff(g[d, c], X[b]) + sp.diff(g[d, b], X[c]) - sp.diff(g[b, c], X[d]))
                 for d in range(4))/2 for c in range(4)] for b in range(4)] for a in range(4)]
    Ric = sp.Matrix(4, 4, lambda b, c:
                    sum(sp.diff(Gam[a][b][c], X[a]) - sp.diff(Gam[a][b][a], X[c]) for a in range(4)) +
                    sum(Gam[a][a][e]*Gam[e][b][c] - Gam[a][c][e]*Gam[e][b][a] for a in range(4) for e in range(4)))
    Rs = sum(gi[b, c]*Ric[b, c] for b in range(4) for c in range(4))
    E = Ric - Rs*g/2 + Lv*g
    # clock T: n_a = -d_aT / Q
    dT = [1, 0, 0, 0]
    Q = sp.sqrt(-sum(gi[a, b]*dT[a]*dT[b] for a in range(4) for b in range(4)))
    n_lo = [-dT[a]/Q for a in range(4)]
    n_up = [sum(gi[a, b]*n_lo[b] for b in range(4)) for a in range(4)]
    nn = sum(g[a, b]*n_up[a]*n_up[b] for a in range(4) for b in range(4))
    Acc = [sum(n_up[a]*(sp.diff(n_lo[m], X[a]) - sum(Gam[c][a][m]*n_lo[c] for c in range(4))) for a in range(4))
           for m in range(4)]
    return dict(g=g, E=E, Q=Q, nn=nn, Acc=Acc, n_up=n_up)


R = sp.Rational
# SdS with horizons at r = 5/2 and r = 5: M = 15/14, Lam = 12/175 (exact)
pts = [
    ('Schw horizon f=0', 1, 0, 2),
    ('Schw interior f=-1', 1, 0, 1),
    ('Schw deep interior r=1/10', 1, 0, R(1, 10)),
    ('SdS BH horizon r=5/2', R(15, 14), R(12, 175), R(5, 2)),
    ('SdS cosmological horizon r=5', R(15, 14), R(12, 175), 5),
    ('SdS BH interior r=1', R(15, 14), R(12, 175), 1),
    ('SdS beyond cosmological horizon r=10', R(15, 14), R(12, 175), 10),
    ('SdS static region r=7/2 (control, f>0)', R(15, 14), R(12, 175), R(7, 2)),
]
th0 = R(7, 10)
res = {'points': [], 'mutate_flag': MUT}
allok = True
for sv in (1, -1):
    w = 2*M/r + Lam*r**2/3
    geo = geometry(sv*sp.sqrt(w), Lam)
    geo_mL = geometry(sv*sp.sqrt(2*M/r + R(3, 2)*Lam*r**2/3), Lam)
    geo_mM = geometry(sv*sp.sqrt(2*M/r + Lam*r**2/3 + r/10), Lam)
    for name, Mv, Lv, rv in pts:
        sub = {M: Mv, Lam: Lv, r: rv, th: th0}
        fval = sp.nsimplify(1 - w.subs(sub))
        Ez = [sp.simplify(geo['E'][a, b].subs(sub)) for a in range(4) for b in range(4)]
        E0 = all(e == 0 for e in Ez)
        Q = sp.simplify(geo['Q'].subs(sub))
        nn = sp.simplify(geo['nn'].subs(sub))
        A = [sp.simplify(a.subs(sub)) for a in geo['Acc']]
        gTT = sp.simplify(geo['g'][0, 0].subs(sub))
        nr = sp.simplify(geo['n_up'][1].subs(sub))
        vval = sp.simplify((sv*sp.sqrt(w)).subs(sub))
        mL = max(abs(float(sp.N(geo_mL['E'][a, b].subs(sub)))) for a in range(4) for b in range(4))
        mM = max(abs(float(sp.N(geo_mM['E'][a, b].subs(sub)))) for a in range(4) for b in range(4))
        ok = (E0 and Q == 1 and nn == -1 and all(a == 0 for a in A) and sp.simplify(gTT + fval) == 0
              and sp.simplify(nr + vval) == 0 and mM > 1e-6 and (Lv == 0 or mL > 1e-6))
        gTT_expect_neg = MUT and fval < 0
        if gTT_expect_neg:
            ok = ok and gTT < 0    # planted false expectation
        allok &= ok
        row = dict(s=sv, point=name, M=str(Mv), Lam=str(Lv), r=str(rv), f=str(fval), E_all_zero=E0, Q=str(Q),
                   n_dot_n=str(nn), A=[str(a) for a in A], g_TT=str(gTT), n_r=str(nr),
                   mut_3Lam_over_2_max=mL if Lv != 0 else None, mut_r_over_10_max=mM, ok=bool(ok))
        res['points'].append(row)
        print('s=%+d %-40s f=%-8s E=0:%s Q=%s n.n=%s A=0:%s g_TT=%s n^r=%s |E_mutL|=%s |E_mutM|=%.4g ok=%s' % (
            sv, name, fval, E0, Q, nn, all(a == 0 for a in A), gTT, nr,
            '%.4g' % mL if Lv != 0 else 'n/a', mM, ok))
res['all_ok'] = bool(allok)
print('ALL OK' if allok else 'FAIL')
json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                 'bhs1_a9_k0_MUTATE.json' if MUT else 'bhs1_a9_k0.json'), 'w'), indent=1)
sys.exit(0 if allok else 1)
