"""POST HOC diagnostic of K1 (after the frozen K1 failed): for c123 = 0, which r_u makes the derived reduced
equations vanish on e = 1 - r0/r - r_u (r_u + r0)/r^2, u.chi = -(1 - r0/2r), s.chi = (r0/2 + r_u)/r ?
Not a control: it locates the convention difference. Imports the EL equations from bhs1_k1_aether."""
import sympy as sp, runpy, json, os
ns = runpy.run_path('bhs1_k1_aether.py', run_name='lib')
EL, A, B, psi, r = ns['EL'], ns['A'], ns['B'], ns['psi'], ns['r']
c1, c2, c3, c4 = ns['c1'], ns['c2'], ns['c3'], ns['c4']
ru = sp.Symbol('r_u', positive=True); r0 = 1
out = {}
for c14v in [sp.Rational(3, 4), sp.Rational(5, 9), sp.Rational(1, 3)]:
    c1v, c2v = sp.Rational(1, 5), sp.Rational(1, 7)
    e = 1 - sp.Integer(r0)/r - ru*(ru + r0)/r**2
    schi = (sp.Rational(r0, 2) + ru)/r
    Af, Bf = sp.log(e)/2, -sp.log(e)/2
    psif = sp.asinh(schi/sp.sqrt(e))
    reps = {}
    for k in range(4, 0, -1):
        reps[sp.diff(A, r, k)] = sp.diff(Af, r, k); reps[sp.diff(B, r, k)] = sp.diff(Bf, r, k); reps[sp.diff(psi, r, k)] = sp.diff(psif, r, k)
    v = EL[0].subs({c1: c1v, c2: c2v, c3: -c1v - c2v, c4: c14v - c1v}).subs(reps).subs({A: Af, B: Bf, psi: psif})
    v5 = sp.simplify(v.subs(r, 5))
    sols = sp.nsolve(v5, ru, 0.2) if True else None
    bbm = sp.Rational(1, 2)*((1 - c14v)**sp.Rational(-1, 2) - 1)
    alt = sp.Rational(1, 2)*((1 - c14v/2)**sp.Rational(-1, 2) - 1)
    out[str(c14v)] = {'r_u solving EL_A at r=5': float(sols), 'BBM frozen (1-c14)^-1/2': float(bbm),
                      '(1-c14/2)^-1/2 variant': float(alt)}
    # verify that root zeroes all equations at other radii
    chk = []
    for E in EL:
        w = E.subs({c1: c1v, c2: c2v, c3: -c1v - c2v, c4: c14v - c1v}).subs(reps).subs({A: Af, B: Bf, psi: psif}).subs(ru, sols)
        chk.append([float(sp.N(w.subs(r, rv), 25)) for rv in [3, 7, 13]])
    out[str(c14v)]['EL at root, r=3,7,13'] = chk
    print(c14v, out[str(c14v)])
json.dump(out, open('bhs1_k1_posthoc.json', 'w'), indent=1)
