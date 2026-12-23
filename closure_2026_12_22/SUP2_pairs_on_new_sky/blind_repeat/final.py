"""The measurement. Q = signal of lone pairs round their midpoint / sum of the signals of their two members,
the members taken from matched lone singles stacked round a point moved by half the pair's distance.

final.py --full      real shapes, all of them; refuses unless the download is finished
final.py --early     real shapes, those on disk now
final.py --turned    every shape turned by a random angle: a dry run that shows nothing of the real pair signal
"""
import json
import os
import resource
import sys
import time
import numpy as np
from common import EDGES, FETCHLOG, HERE, SHAPE, g2sign
from engine import Shapes, Mask, Sample, Result, boot_err, jack_err

mode = [x for x in ('full', 'early', 'turned') if '--' + x in sys.argv]
assert len(mode) == 1, 'say --full, --early or --turned'
mode = mode[0]
real = mode != 'turned'
target = os.path.join(HERE, dict(full='final_real.json', early='final_early.json', turned='final_turned.json')[mode])
assert not (real and os.path.exists(target)), 'this reading was already made'
if mode == 'full':
    assert any('END' in line.split() for line in open(FETCHLOG)), 'the download is not finished'
t0 = time.time()
sign = g2sign()
sh, mask = Shapes(), Mask()
print('reading:', mode)
if not real:
    sh.rotate(77)
    print('DRY RUN: shapes turned at random, no real signal below')
S = Sample(mask)
p, s = S.p, S.s
print('shapes %d, covered cells %d, sign of g2 %+d' % (len(sh.ra), mask.cov.sum(), sign))
print('pairs used %d: median z %.3f, median distance %.0f kpc, mean log masses %.3f and %.3f, quiescent %.2f and %.2f'
      % (S.n, np.median(p['z']), np.median(p['rp']), *p['m'].mean(0), *p['q'].mean(0)))
print('drawn singles minus members: mean log mass %+.4f, mean z %+.4f; different singles used %d'
      % ((s['m'][S.idx].mean(2) - p['m']).mean(), (S.dz.mean(2) - p['zm']).mean(), len(np.unique(S.idx))))
print('patches %d, pairs in a patch %d to %d' % (S.npatch, np.bincount(S.pp, minlength=S.npatch).min(), np.bincount(S.pp).max()))
tb = (sh.rings(p['ra'], p['dec'], p['z']), sh.rings(S.dra, S.ddec, S.dz), sh.rings(S.rra, S.rdec, S.rz),
      sh.rings(S.qra, S.qdec, S.qz))
print('ring sums done, %.0f s' % (time.time() - t0), flush=True)
r = Result(S, *tb, sign)
f, b, j, b2 = r.full, r.bootstrap(1000), r.jackknife(), r.bootstrap2(300)
e = lambda k: (boot_err(b, k), jack_err(j, k))
eP, eS, eX = e('P'), boot_err([dict(D=x['D'].sum(0)) for x in b], 'D'), e('Px')
eSj = jack_err([dict(D=x['D'].sum(0)) for x in j], 'D')
eXS = boot_err([dict(D=x['Dx'].sum(0)) for x in b], 'D')
D, Dx = f['D'].sum(0), f['Dx'].sum(0)
sn = np.sqrt(r.varp)
print('\nexcess surface density, Msun/pc^2. Errors: bootstrap / jackknife')
print('ring kpc     pairs   boot   jack  shape   cross   boot |   sum    boot   jack   cross   boot | boost pair, first, second')
for k in range(5):
    print('%4d-%4d %8.2f %6.2f %6.2f %6.2f %7.2f %6.2f | %6.2f %6.2f %6.2f %7.2f %6.2f | %.3f %.3f %.3f' % (
        EDGES[k], EDGES[k + 1], f['P'][k], eP[0][k], eP[1][k], sn[k], f['Px'][k], eX[0][k], D[k], eS[k], eSj[k], Dx[k], eXS[k],
        f['Bp'][k], f['Bd'][0][k], f['Bd'][1][k]))
w = SHAPE / r.varp
print('weights of the rings (sum 1):', np.round(w * D / (w * D).sum(), 3))
print('amplitude in units of the frozen shape: pairs %.3f +- %.3f / %.3f, sum %.3f +- %.3f / %.3f' % (
    f['Ap'], *e('Ap'), f['Ad'], *e('Ad')))
print('cross amplitude: pairs %+.3f +- %.3f / %.3f, sum %+.3f +- %.3f / %.3f' % (f['Apx'], *e('Apx'), f['Adx'], *e('Adx')))
print('cross chi2 for 5 rings: pairs %.1f, sum %.1f' % (((f['Px'] / eX[0]) ** 2).sum(), ((Dx / eXS) ** 2).sum()))
q = np.array([x['Q'] for x in b])
eq = e('Q')
print('\nQ = %.3f, bootstrap +- %.3f (16 to 84 per cent: %.3f to %.3f), jackknife +- %.3f' % (f['Q'], eq[0], *np.percentile(q, [16, 84]), eq[1]))
print('bootstrap that also counts singles shared by many members: Q +- %.3f, sum amplitude +- %.3f'
      % (boot_err(b2, 'Q'), boot_err(b2, 'Ad')))
print('first (heavier) member alone in the sum: %.3f +- %.3f, second alone %.3f +- %.3f' % (f['Q1'], boot_err(b, 'Q1'), f['Q2'], boot_err(b, 'Q2')))
print('cross shear of pairs over sum: %+.3f +- %.3f' % (f['Qx'], boot_err(b, 'Qx')))
h = np.random.default_rng(31).random(len(s['ra'])) < 0.5
ha, hb = r.half(h), r.half(~h)
print('two halves of the singles: sum amplitude %.3f and %.3f, Q %.3f and %.3f' % (ha['Ad'], hb['Ad'], ha['Q'], hb['Q']))
n = Result(S, *tb, sign, boost=False)
print('without the dilution correction Q = %.3f' % n.full['Q'])
for c in (1, 2):
    o = Result(S, *tb, sign, comp=c)
    ob = o.bootstrap(300)
    alone = o.full['Q'], boot_err(ob, 'Q'), o.full['Ap'], boot_err(ob, 'Ap'), o.full['Ad'], boot_err(ob, 'Ad')
    print('from g%d alone, for information: Q %.3f +- %.3f; pair amplitude %.3f +- %.3f, sum amplitude %.3f +- %.3f' % ((c,) + alone))
    f['Q_g%d' % c], f['Q_g%d_boot' % c] = map(float, alone[:2])
out = dict(reading=mode, real=real, shapes=len(sh.ra), Q_g1_alone=f['Q_g1'], Q_g1_boot=f['Q_g1_boot'], Q_g2_alone=f['Q_g2'],
           Q_g2_boot=f['Q_g2_boot'], pairs=int(S.n), Q=f['Q'], boot=float(eq[0]), jack=float(eq[1]), boot_shared=float(boot_err(b2, 'Q')), Q_no_boost=n.full['Q'],
           pair=f['P'].tolist(), pair_boot=eP[0].tolist(), pair_jack=eP[1].tolist(), sum=D.tolist(), sum_boot=eS.tolist(),
           sum_jack=eSj.tolist(), pair_cross=f['Px'].tolist(), first_alone=f['Q1'], second_alone=f['Q2'])
with open(target, 'w') as g:
    json.dump(out, g, indent=1)
print('%.0f s, largest memory %.1f GB' % (time.time() - t0, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9))
