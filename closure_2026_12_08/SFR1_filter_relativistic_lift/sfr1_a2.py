"""SFR1 addendum A2 (criteria SFR1_ADDENDUM_A2_CRITERIA.md): can the clock's charge carry the filter? Information only.
Usage: python3 sfr1_a2.py [--mutate]  (--mutate: the static-law constraint dropped). kappa = 1/2, 5.41, ell FITTED.
"""
import os, sys, json, math
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
MUT = '--mutate' in sys.argv
out = []; res = {'mutate': MUT}
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

k, w, m, a, Ph, ch, rho, FA, FC, FW, F = sp.symbols('k w m a Phi chi rho F_A F_C F_W F', real=True)

def analyse(fa, fc, fw):
    L = -k**2 * Ph**2 + k**2 * (fa * (Ph - a) - fc * ch)**2 + w * fw**2 * k**2 * ch**2
    s = sp.solve([sp.diff(L, Ph), sp.diff(L, ch)], [Ph, ch], dict=True)[0]
    kin = sp.factor(sp.simplify(L.subs(s) / a**2))
    Ls = -k**2 * Ph**2 + k**2 * (fa * Ph - fc * ch)**2 + m * fw**2 * k**2 * ch**2 + 2 * rho * Ph
    s2 = sp.solve([sp.diff(Ls, Ph), sp.diff(Ls, ch)], [Ph, ch], dict=True)[0]
    ratio = sp.factor(sp.simplify(s2[Ph] * k**2 / rho))
    Pi = sp.factor(sp.simplify(sp.diff(k**2 * (fa * (Ph - a) - fc * ch)**2, a).subs(a, 0).subs(s2)))
    return kin, ratio, Pi

kin, ratio, Pi = analyse(FA, FC, FW)
P("Step 1 general (F_A, F_C, F_W): kinetic =", kin, "; Phi/phi_N =", ratio, "; Pi =", Pi)
# Step 2: impose SFA1's law Phi/phi_N = 1 + F^2 m for all m
num, den = sp.fraction(sp.together(ratio - (1 + F**2 * m)))
coeffs = sp.Poly(sp.expand(num), m).coeffs()
P("Step 2 law-matching conditions (coefficients in m, all = 0):", coeffs)
sols = sp.solve(coeffs, [FA, FW], dict=True)
P("        solutions (F_A, F_W):", sols)
kept = []
for s_ in sols:
    fa, fw = s_.get(FA, FA), s_.get(FW, FW)
    if fa == 0 or fw == 0:
        continue
    kk = sp.simplify(kin.subs({FA: fa, FW: fw}))
    pp = sp.simplify(Pi.subs({FA: fa, FW: fw}))
    lim = sp.limit(kk.subs(F, 1 / k**2) / k**2, k, sp.oo)
    kept.append(dict(F_A=str(fa), F_W=str(fw), kinetic=str(kk), Pi=str(pp), kinetic_over_k2_as_F_to_0=str(lim)))
    P(f"        law kept with F_A = {fa}, F_W = {fw}: kinetic = {kk}; Pi = {pp}; kinetic/k^2 as F -> 0: {lim}")
bounded_with_law = any(d['kinetic_over_k2_as_F_to_0'] not in ('0',) for d in kept)
# MUTATE / bounded members without the law: F_C = F_A F_W (kinetic -> F_A^2 ... check) at F_W = F
kb = sp.simplify(kin.subs({FC: FA * FW, FW: F}))
lawb = sp.simplify(ratio.subs({FC: FA * FW, FW: F}))
limb = sp.limit((kb / k**2).subs(F, 0), k, sp.oo)
P("Bounded member (F_C = F_A F_W, F_W = F): kinetic =", kb, "-> kinetic/k^2 at F = 0:", limb, "; its law Phi/phi_N =", lawb,
  "; equals SFA1's 1 + F^2 m:", sp.simplify(lawb - (1 + F**2 * m)) == 0)
# controls
k1 = analyse(1, 1, 1); kr = analyse(1, 1, F)
KI = sp.simplify(k1[0] - k**2 * w) == 0 and sp.simplify(k1[1] - (1 + m)) == 0
KR = sp.simplify(kr[0] - k**2 * w * F**2) == 0 and sp.simplify(kr[1] - (1 + F**2 * m)) == 0
P("KI (all filters 1: GMA1's k^2 w, unfiltered law):", KI, "; KR (F in W: SFR1's k^2 w F^2, SFA1's law):", KR)
P("Covariance: a leaf filter on tau's own leaves acts on tau as identity (D_i tau = 0), so the tilt term's coefficient is"
  " Pi itself, with Pi fixed above.")
if MUT:
    bounded = limb != 0
    word = 'CHARGE FILTER EXISTS, BOUNDED' if bounded else 'NO SUCH ACTION'
else:
    word = ('NOT EVALUABLE' if not (KI and KR) else 'CHARGE FILTER EXISTS, BOUNDED' if bounded_with_law
            else 'CHARGE FILTER CHANGES THE LAW' if limb != 0 else 'NO SUCH ACTION')
P("WORD:", word)
res.update(word=word, kept=kept, KI=bool(KI), KR=bool(KR), bounded_member_kinetic=str(kb), bounded_member_law=str(lawb))

# numbers: bounded growth time at the GA health points (information)
G, MS = 6.6743e-11, 1.98892e30; GM = G * MS; KAU = 1.495978707e14; YR = 3.15576e7
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}; ge = 2.32e-10
nu = lambda y: 0.5 + math.sqrt(0.25 + 1 / y)
Pk = lambda r: 2 * math.pi * math.sqrt(r**3 / GM) / YR / 1e6
nums = []
for tag, ells in (('_A1', {'canonical': 6.978, 'alt': 6.978}), ('_A1b', {'canonical': 6.732, 'alt': 7.105})):
    d = json.load(open(os.path.join(HERE, f'sfr1_departures{tag}.json')))
    for e in d['D3']:
        foot = e['foot']; rmin = e['N128']['rho_min']; rr = e['N128']['r'] * ells[foot] * KAU
        wv = nu(ge / A0[foot]) - 1
        tg = 1 / math.sqrt(abs(rmin) / wv) / YR / 1e6
        nums.append(dict(foot=foot, ell_kAU=ells[foot], rho_min=rmin, r_kAU=rr / KAU, w=wv, t_grow_Myr=tg,
                         P_band_Myr=Pk(rr), P50_Myr=Pk(50 * KAU), P100_Myr=Pk(100 * KAU)))
        P(f"{foot:9s} GA ell {ells[foot]} kAU: band min rho~ {rmin:.3e} s^-2 at {rr / KAU:.1f} kAU; bounded growth time "
          f"{tg:.2f} Myr; orbital period there {Pk(rr):.1f} Myr, at 50 kAU {Pk(50 * KAU):.1f}, 100 kAU {Pk(100 * KAU):.1f} Myr; age 1e4 Myr")
res['numbers'] = nums
tagm = '_MUTATE' if MUT else ''
json.dump(res, open(os.path.join(HERE, f'sfr1_a2{tagm}.json'), 'w'), indent=1, default=str)
open(os.path.join(HERE, f'sfr1_a2{tagm}.out'), 'w').write("\n".join(out) + "\n")
