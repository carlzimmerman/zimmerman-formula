"""X2_CLICK_TEST (criteria 8c813a642c). The x2 click graded fixed; prints every number it decides on."""
import json, math, os, random, sys
import numpy as np, sympy as sp
H = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(H, '..', '..', 'action'); sys.path.insert(0, A)
import action_engine as E
E.ROWS, E.PVAR = 'xcop', 'comp'
Z, P = sp.symbols('z p', positive=True)
m = P**3 * sp.exp(-4 * P**sp.Rational(-1, 4))
FB = lambda u: u - 2 * sp.sqrt(u) + 2 * sp.log(1 + sp.sqrt(u))
mu = sp.simplify(sp.diff(FB(Z * m) / m, Z))
fm0 = sp.lambdify((Z, P), mu, 'numpy'); fm = lambda z, q, p: fm0(z, p)
def pred(y, qq):
    with np.errstate(all='ignore'): out = np.log10(E.solve_x(fm, y, qq) / y / E.nu_B(y))
    return out if np.all(np.isfinite(out)) else None
D = E.load()
# SPARC real composition (Test B)
mrt = open(os.path.join(A, '..', '..', '..', 'real_research', 'data', 'SPARC_Lelli2016c.mrt')).read().splitlines()
comp = {}
for l in mrt:
    c = l.split()   # parser fix: this copy's byte offsets are shifted; whitespace columns Galaxy T D e_D f_D Inc e_Inc L e_L ... MHI(14th)
    if len(c) >= 18 and c[1].isdigit():
        try: L, MHI = float(c[7]), float(c[13]); comp[c[0]] = math.log10(1.33 * MHI / (0.5 * L)) if MHI > 0 and L > 0 else None
        except ValueError: pass
names = [r['name'] for r in json.load(open(os.path.join(A, '..', 'click', 'data_mmr1.json')))['canonical'] if r['set'] == 'SPARC']
def with_sparc_p(Dv, val):
    out = {}
    for f in Dv:
        d = dict(Dv[f]); q = d['q'].copy(); k = d['fam'] == 'SPARC'
        q[1, k] = val if np.isscalar(val) else val; d['q'] = q; out[f] = d
    return out
sp_p = np.array([comp.get(n) if comp.get(n) is not None else np.nan for n in names])
print(f'SPARC names {len(names)}, rows {int((D["canonical"]["fam"] == "SPARC").sum())}, real p found {int(np.isfinite(sp_p).sum())}; p range {np.nanmin(sp_p):.2f}..{np.nanmax(sp_p):.2f}, median {np.nanmedian(sp_p):.2f}, p<=0: {int((sp_p <= 0).sum())}')
def chi(p, R, e, fam): return E.chi(p, R, e, fam)
def full(Dv, tag):
    for f in E.FOOTINGS:
        d = Dv[f]; p = pred(d['y'], d['q'])
        print(f'  {tag} full {f}: click chi2 {chi(p, d["R"], d["e"], d["fam"]) if p is not None else float("nan"):.3f}  law {chi(np.zeros_like(d["R"]), d["R"], d["e"], d["fam"]):.3f}')
def reseal(Dv, rng):
    ok = True
    for f in E.FOOTINGS:
        d = Dv[f]; fam, grp = d['fam'], d['grp']; sealed = np.zeros(len(fam), bool)
        cl = sorted(set(grp[fam == 'XCOP-P'])); sc = set(rng.sample(cl, 4)); sealed |= np.isin(grp, list(sc))
        si = [i for i in range(len(fam)) if fam[i] == 'SPARC']; sealed[rng.sample(si, len(si) // 3)] = True
        y, q, R, e, fm_ = d['y'][sealed], d['q'][:, sealed], d['R'][sealed], d['e'][sealed], fam[sealed]
        p = pred(y, q)
        if p is None: return False
        w = 1 / (d['e'][~sealed] ** 2 + E.SINT ** 2); Rs, fs = d['R'][~sealed], fam[~sealed]
        bar = chi(np.array([np.sum((w * Rs)[fs == k]) / np.sum(w[fs == k]) for k in fm_]), R, e, fm_)
        c = chi(p, R, e, fm_); law = chi(np.zeros_like(R), R, e, fm_); r = (R - p) / np.sqrt(e ** 2 + E.SINT ** 2)
        zz = [abs(np.mean(r[fm_ == k]) * math.sqrt((fm_ == k).sum())) for k in np.unique(fm_)]
        ok &= c < law and c < bar and max(zz) <= 2
    return ok
def word(frac): return 'ROBUST' if frac >= 0.8 else 'FRAGILE' if frac >= 0.5 else 'FAILS'
words = []
for tag, Dv in [('A (SPARC p = 3)', D), ('B (SPARC real p)', with_sparc_p(D, sp_p))]:
    full(Dv, tag); rng = random.Random(20261215); n = sum(reseal(Dv, rng) for _ in range(200)); words.append(word(n / 200))
    print(f'Test {tag}: {n}/200 reseals pass -> {words[-1]}')
for c in [1, 2, 3, 4, 5]:
    Dc = with_sparc_p(D, float(c)); s = []
    for f in E.FOOTINGS:
        d = Dc[f]; k = d['fam'] == 'SPARC'; p = pred(d['y'][k], d['q'][:, k]); r = (d['R'][k] - p) / np.sqrt(d['e'][k] ** 2 + E.SINT ** 2)
        s.append(f'{np.mean(r) * math.sqrt(k.sum()):+.2f}')
    print(f'  printed: SPARC family z at constant p={c}: canonical/alt {"/".join(s)}')
print('WORD:', 'SURVIVES' if words == ['ROBUST', 'ROBUST'] else f'DOES NOT SURVIVE (A {words[0]}, B {words[1]})')
print('Null-population part of the click rule not re-run (needs a fresh evolution).')
print('kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
