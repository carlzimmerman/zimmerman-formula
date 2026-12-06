"""OCT1 O2 (T1): can an octonionic / quaternionic norm, alternativity / Moufang identity, the Jordan 1/2 or the
Cayley-Dickson doubling force I1 = a0^2/Lambda = 1/(32 pi)?

Checks:
 (1) every structure constant of the Cayley-Dickson octonions is in {0, +1, -1}; the Jordan product
     x o y = (xy + yx)/2, the real part Re x = (x + conj x)/2, the norm x conj(x), the associator and the Moufang /
     alternativity identities have rational coefficients; dimension ratios (1, 3, 4, 7, 8, 14, 21, 27, 28, 52, 78, 133,
     248) are rational. So octonion algebra supplies pi-weight 0 only.
 (2) KDL1 C5's weight rule: with Lambda = 2 K rho_DE (K = 4 pi G), a relation with an algebraic factor q in the
     action's own units, a0^2 = q K rho_DE or a0^2 = q Lambda, gives kappa^2 = 4 pi q or 8 pi q: kappa = 1/2 needs
     q = 1/(16 pi) or 1/(32 pi), not rational. Unreachable.
 (3) only the G-type relation a0^2 = q G rho_DE (premise A by name: G in place of K) gives kappa^2 = q; over the
     octonion-natural rationals the result is a MENU; members are compared with the ledger's values and the named
     decoys (the ledger file is read, not edited).
--mutate plants a pi into the Jordan factor; check (1) must FAIL (exit 1).
"""
import sys
import re
import pathlib
import sympy as sp
import oct_lib as L

MUT = '--mutate' in sys.argv
C = L.Checks('O2 norms and normalisations' + (' (MUTATE)' if MUT else ''))

E = [L.basis(i) for i in range(8)]
consts = set()
for i in range(8):
    for j in range(8):
        consts |= set(L.omul(E[i], E[j]))
C.check('octonion structure constants in {0, 1, -1}', consts <= {0, 1, -1})

jordan = sp.Rational(1, 2) if not MUT else 1 / (2 * sp.pi)
x, y, z = L.osym('x'), L.osym('y'), L.osym('z')
jor = tuple(jordan * (a + b) for a, b in zip(L.omul(x, y), L.omul(y, x)))
re_x = (x[0] + L.oconj(x)[0]) * sp.Rational(1, 2)
nrm = L.omul(x, L.oconj(x))
ass = L.oassoc(x, y, z)
def coeffs_rational(exprs):
    for e in exprs:
        pol = sp.Poly(sp.expand(e), *(x + y + z))
        if not all(cf.is_rational for cf in pol.coeffs()):
            return False
    return True
C.check('Jordan product, Re, norm, associator: rational coefficients',
        coeffs_rational(jor) and coeffs_rational([re_x]) and coeffs_rational(nrm) and coeffs_rational(ass))
dims = [1, 3, 4, 7, 8, 14, 21, 27, 28, 52, 78, 133, 248]
C.check('dimension ratios rational', all(sp.Rational(a, b).is_rational for a in dims for b in dims))

# (2) action-unit relations
q, kap, G, rho = sp.symbols('q kappa G rho', positive=True)
K = 4 * sp.pi * G
a0 = kap * sp.sqrt(G * rho)
Lam = 2 * K * rho
k2_K = sp.solve(sp.Eq(a0**2, q * K * rho), kap**2)
k2_L = sp.solve(sp.Eq(a0**2, q * Lam), kap**2)
qK = sp.solve(sp.Eq(4 * sp.pi * q, sp.Rational(1, 4)), q)[0]
qL = sp.solve(sp.Eq(8 * sp.pi * q, sp.Rational(1, 4)), q)[0]
print(f'   K-type: kappa^2 = {sp.simplify(sp.sqrt(sp.Symbol("k"))**0 * 4*sp.pi*q)}; 1/2 needs q = {qK}')
print(f'   Lambda-type: kappa^2 = 8 pi q; 1/2 needs q = {qL}')
C.check('K-type and Lambda-type: kappa = 1/2 needs an irrational q (unreachable by rationals)',
        not qK.is_rational and not qL.is_rational)

# (3) G-type menu over octonion-natural rationals
menu = {'1 (norm)': 1, '1/2 (Jordan, Re)': sp.Rational(1, 2), '1/4 (Jordan squared)': sp.Rational(1, 4),
        '1/8 (1/dim O)': sp.Rational(1, 8), '1/7 (1/dim Im O)': sp.Rational(1, 7), '3/7': sp.Rational(3, 7),
        '7/8 (Im O / O)': sp.Rational(7, 8), '3/8 (Im H / O)': sp.Rational(3, 8), '1/2 (H / O)': sp.Rational(1, 2),
        '1/14 (1/dim G2)': sp.Rational(1, 14), '2/7 (rank G2 / dim Im O)': sp.Rational(2, 7)}
ledger = pathlib.Path(__file__).resolve().parents[3] / 'campaign_fresh_gravity/CFG894_kappa_campaign_ledger/KAPPA_ATTEMPTS_LEDGER.md'
nums = set()
if ledger.exists():
    for tok in re.findall(r'(?<![\w.])\d+\.\d+', ledger.read_text()):
        try:
            nums.add(round(float(tok), 3))
        except ValueError:
            pass
decoys = [1 / sp.sqrt(sp.pi), 0.4607, 0.6, 0.6043, sp.sqrt(2 * sp.pi / 3), 2.894, 3.545, 4.342, 5.789]
decoys = [round(float(d), 3) for d in decoys]
hits = 0
others_in_ledger = []
for name, qq in menu.items():
    kv = round(float(sp.sqrt(qq)), 3)
    tag = []
    if kv == 0.5:
        tag.append('TARGET'); hits += 1
    if kv in decoys:
        tag.append('DECOY')
    if kv in nums and kv != 0.5:
        tag.append('in ledger'); others_in_ledger.append((name, kv))
    print(f'   G-type q = {str(qq):5s} {name:26s} kappa = {kv:.3f} {" ".join(tag)}')
C.check('G-type: the target is one member of the menu', hits >= 1 and len(menu) > 1)
C.check('G-type: another menu member is a value already in the kappa ledger', len(others_in_ledger) >= 1)
print('   ledger file found:', ledger.exists(), '; other members in ledger:', others_in_ledger)
C.finish()
