"""After the blind numbers were locked: the main program's own functions, called in memory (nothing of it is changed, nothing is written outside
this folder), to find where the two programs differ. Run: python3 -I -B compare_main.py"""
import importlib.util
import json
import os
import sys
import numpy as np
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))


def load(path, name):
    sp = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(m)
    return m


np.seterr(all='ignore')
A = load(os.path.join(HERE, 'attack_blind.py'), 'attack_blind')
P, S, E = A.P, A.S, A.E
M = load(os.path.join(os.path.dirname(HERE), 'fhs2.py'), 'fhs2_main')
F = M.F
RAW = M.lists()
ch = F.prior()
print('error scale: main %.4f +- %.4f, blind %.4f +- %.4f' % (ch + P.prior()))
RV, PM = M.samples(RAW)
rv, seen = P.rv_stars()
pm = P.pm_stars(seen)
print('main program: %d radial-speed stars %s, %d motion-only; left out as too fast: %s' % (
    len(RV['r']), {k: int(np.sum(RV['name'] == k)) for k in ('BHB', 'KG', 'DR', 'RL')}, len(PM['r']), [(n, round(r, 2), round(d, 2), round(s), round(e, 1)) for n, r, d, s, e in RV['fast']]))
print('blind program: %d radial-speed stars, %d motion-only' % (len(rv['ra']), len(pm['ra'])))
j, sep = S.sphere_match(rv['ra'], rv['dec'], RV['ra'], RV['dec'], 2.0)
print('in the blind list only:', [(str(rv['list'][i]), round(float(rv['ra'][i]), 3), round(float(rv['dec'][i]), 3)) for i in np.where(j < 0)[0]])
k, _ = S.sphere_match(RV['ra'], RV['dec'], rv['ra'], rv['dec'], 2.0)
print('in the main list only:', [(str(RV['name'][i]), round(float(RV['ra'][i]), 3)) for i in np.where(k < 0)[0]])
m = j >= 0
print('common stars: largest difference in radial speed %.3f km/s, in distance %.4f kpc, in radius %.4f kpc; motions present in both %d, in one only %d' % (
    np.max(np.abs(rv['vgsr'][m] - RV['v'][j[m]])), np.max(np.abs(rv['dist'][m] - RV['d'][j[m]])), np.max(np.abs(rv['r'][m] - RV['r'][j[m]])),
    np.sum(rv['haspm'][m] & np.all(np.isfinite(RV['pm'][j[m]]), 1)), np.sum(rv['haspm'][m] != np.all(np.isfinite(RV['pm'][j[m]]), 1))))
a, _ = S.sphere_match(pm['ra'], pm['dec'], PM['ra'], PM['dec'], 2.0)
print('motion-only stars in both %d of %d / %d' % (np.sum(a >= 0), len(pm['ra']), len(PM['r'])))
# the Keck list: Gaia's RRab only (the rule) against every class in the file (line 45 to 48)
t = S.list_rl(0.0, False)
g = S.gaia_rrl()
j1 = S.sphere_match(t['ra'], t['dec'], S.ps1()['ra'], S.ps1()['dec'], 2.0)[0] >= 0
j2 = S.sphere_match(t['ra'], t['dec'], g['ra'][g['cls'] == 'RRab'], g['dec'][g['cls'] == 'RRab'], 2.0)[0] >= 0
j3 = S.sphere_match(t['ra'], t['dec'], g['ra'], g['dec'], 2.0)[0] >= 0
print('classes in the Gaia file:', dict(zip(*np.unique(g['cls'], return_counts=True))), '; Keck stars confirmed: RRab only %d, any class %d of %d' % (np.sum(j1 | j2), np.sum(j1 | j3), len(j1)))


def exact_fast(S_, G_):
    """the same rule with the correlation of the two components kept"""
    vt, C = S_['vt'], S_['Cv']
    sp = np.sqrt((vt ** 2).sum(1))
    es = np.sqrt(np.einsum('ni,nij,nj->n', vt, C, vt)) / sp
    return sp, es


X = M.rv2(RAW, clean=False)
sp, es = exact_fast(X, None)
cut = np.sqrt((X['vt'] ** 2 * np.c_[X['Cv'][:, 0, 0], X['Cv'][:, 1, 1]]).sum(1)) / sp
o = np.argsort(-np.where(np.isfinite(sp), (sp - 533) / es, -99))[:4]
for i in o:
    print('  %s at %.2f %+.2f: %.0f km/s; errors above 533 with the correlation %.2f, as line 55 has it %.2f' % (X['name'][i], X['ra'][i], X['dec'][i], sp[i], (sp[i] - 533) / es[i], (sp[i] - 533) / cut[i]))
fast = np.isfinite(sp) & (sp - 533 > 3 * es)
Y = M.sub(X, ~fast)
PY = M.pm2(RAW, Y)
out = {}
for name in ('B_canonical', 'B_alt', 'H'):
    T = F.table(name)
    r1 = F.one_fit(RV, PM, T, ch, prof=True)
    r2 = F.one_fit(Y, PY, T, ch, prof=True)
    fld = E.load_field(P.FIELD, name)
    q1 = P.solve(P.pick(rv, ~A.fast_giant(rv)), pm, fld, P.prior(), slopes=False)
    q2 = P.solve(rv, pm, fld, P.prior(), slopes=False)
    out[name] = dict(main_as_written=[r1['f'], r1['f_stat'], r1['beta']], main_with_correlation=[r2['f'], r2['f_stat'], r2['beta']], blind_giant_out=[q1['f'], q1['stat'], q1['th'][1]], blind_giant_in=[q2['f'], q2['stat'], q2['th'][1]])
    print('%-11s raw f: main as written %.4f +- %.4f beta %+.3f | blind without the giant %.4f +- %.4f beta %+.3f || main with the correlation kept %.4f +- %.4f beta %+.3f | blind as frozen %.4f +- %.4f beta %+.3f' % (
        (name,) + tuple(out[name]['main_as_written']) + tuple(out[name]['blind_giant_out']) + tuple(out[name]['main_with_correlation']) + tuple(out[name]['blind_giant_in'])), flush=True)
json.dump(out, open(os.path.join(HERE, 'parts', 'compare_main.json'), 'w'), indent=1, default=float)
