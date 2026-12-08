"""SFR1 addendum A5: group velocity of form B's G = 0 lobe root and the advective gain exp(Gamma L / v).
Usage: python3 sfr1_a5.py [--mutate]  (--mutate: v / 10). Information only. kappa = 1/2, 5.41, L*, ell FITTED.
"""
import os, sys, json, math
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
MUT = '--mutate' in sys.argv
out = []; res = {'mutate': MUT}
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

# 1. group velocity. 2D suffices for the structure: k = k (cos a, sin a), M = diag(M1, M2), H = K M
k, a, K, mu, rho, M1, M2, Gs = sp.symbols('k a K mu rho M1 M2 G', positive=True)
kv = sp.Matrix([k * sp.cos(a), k * sp.sin(a)])
H = sp.diag(K * M1, K * M2)
def omega2(Gv):
    S = H + Gv * kv * kv.T
    chi = sp.simplify((kv.T * S.inv() * kv)[0] + mu**2 / K)
    return sp.simplify(rho * (k**2 / chi - K))
O0 = omega2(0)
P("Omega^2 (G = 0):", O0)
dk0 = sp.simplify(sp.diff(O0.subs(mu, 0), k))
P("KV: d Omega^2 / dk at G = 0, mu = 0:", dk0, "(must be 0)")
res['KV'] = bool(dk0 == 0)
ser = sp.series(sp.diff(O0, k), k, sp.oo, 5).removeO()
P("d Omega^2/dk at G = 0, large k (mu correction):", sp.simplify(ser))
ang = sp.simplify(sp.diff(O0.subs(mu, 0), a) / k)
P("angular group term (1/k) d Omega^2/da at mu = 0:", ang, "-> v_g ~ Gamma / k")
O1 = omega2(Gs)
dk1 = sp.limit(sp.diff(O1.subs(mu, 0), k) / k, k, sp.oo)
P("KP planted (G > 0): lim (d Omega^2/dk)/k as k -> oo:", sp.simplify(dk1), "(nonzero: a k^2 term, v_g does not fall as 1/k)")
res['KP'] = bool(sp.simplify(dk1) != 0)

# 2./3. gains
KPC = 3.0857e19; YR = 3.15576e7
e1 = json.load(open(os.path.join(HERE, 'sfr1_a4_ext.json')))['E1']
u = json.load(open(os.path.join(HERE, 'sfr1_a4.json')))['cases']
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
muA = lambda x: x / (1 + x)
def find(lst, foot, gal, xe):
    return [c for c in lst if c['foot'] == foot and c['galaxy'] == gal and c['x_e'] == xe][0]
cases = [('cluster member', 'E1', '1e11 Hernquist', 1.0, (500, 1500)),
         ('satellite of 1e12 host, 0.1 a0', 'E1', '1e9 dwarf', 0.1, (100, 400)),
         ('satellite of 1e12 host, 1 a0', 'E1', '1e9 dwarf', 1.0, (100, 400)),
         ('field galaxy 0.1 a0 (dust bound)', 'U', '1e11 Hernquist', 0.1, (300, 600)),
         ('field galaxy 0.1 a0 (rho_d = 0)', 'U0', '1e11 Hernquist', 0.1, (300, 600)),
         ('slow dwarf, 0.1 a0', 'E1', '1e9 dwarf', 0.1, (50, 100)),
         ('slow dwarf, 1 a0', 'E1', '1e9 dwarf', 1.0, (50, 100))]
rows = []
for foot in ('canonical', 'alt'):
    for name, src, gal, xe, (vlo, vhi) in cases:
        if src == 'E1':
            c = find(e1, foot, gal, xe); occ = c.get('band') and c['rho_tau'] < 0
            Gam = c.get('Gamma', 0.0); L = 2 * c['R_t_kpc'] * KPC
        else:
            c = find(u, foot, gal, xe)
            rt = c['Pi_min'] if src == 'U0' else c['rho_tau_min']
            occ = rt < 0
            mu_ = muA(xe); Gam = math.sqrt(-rt * (1 / mu_**2 - 1)) if occ else 0.0
            L = 2 * c['r_L_kpc'] * KPC
        vs = [vlo, vhi]
        if MUT:
            vs = [v / 10 for v in vs]
        ef = [Gam * L / (v * 1e3) for v in vs]
        rows.append(dict(foot=foot, case=name, occupied=bool(occ), Gamma=Gam, L_kpc=L / KPC, v=vs, efolds=ef))
        P(f"{foot:9s} {name:34s}: " + (f"occupied; t_grow {1 / Gam / YR / 1e6:.0f} Myr; L {L / KPC:.0f} kpc; e-folds at v {vs[0]:g} / {vs[1]:g} km/s: "
                                      f"{ef[0]:.2f} / {ef[1]:.2f}" if occ else "no negative band"))
big = sorted({f"{r['case']} ({r['foot']})" for r in rows if r['occupied'] and r['efolds'][0] > 10})
ok = res['KV'] and res['KP']
word = 'NOT EVALUABLE' if not ok else ('GAIN > 10 E-FOLDS IN ' + '; '.join(big) if big else 'ORDER-ONE GAIN IN EVERY OCCUPIED CASE')
P("WORD:", word)
res.update(rows=rows, word=word)
tag = '_MUTATE' if MUT else ''
json.dump(res, open(os.path.join(HERE, f'sfr1_a5{tag}.json'), 'w'), indent=1, default=str)
open(os.path.join(HERE, f'sfr1_a5{tag}.out'), 'w').write("\n".join(out) + "\n")
