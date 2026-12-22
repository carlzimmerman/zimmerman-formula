"""Step 9: everything in one place -> second.out"""
import os, json, glob, numpy as np, core as c, real
T = os.path.join(c.HERE, 'tmp'); out = []; pr = lambda s='': (print(s), out.append(s))
pr('LDR2 second program. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.\n')
pr('MAIN, fresh sky, log star mass 10.9 to 11.8, 200 redraws of the hosts')
for f in c.A0:
    O = [json.load(open(os.path.join(T, 'main_%s_%d.json' % (f, i)))) for i in range(4)]; o = O[0]; dr = {k: sum((x['dr'][k] for x in O), []) for k in o['dr']}
    pr(real.line('main', o, dr)); g = {k: np.array(dr[k])[:, 0] for k in dr}
    for i, k in enumerate(('slow', 'middle', 'fast')):
        l, e = o['p'][k][0], g[k].std(); lo, hi = np.exp(np.percentile(g[k], [2.5, 97.5])); pr('   %-6s hosts %d pairs %d mean log M %.3f | held %.2f, need %.2f star masses | ln q %+.3f +- %.3f, distance from 1: %+.1f sigma; 95 per cent of redraws %.2f to %.2f; share of redraws above 1: %.3f | number slope %.2f' % (k, o['n'][i], o['pairs'][i], o['lm'][i], o['held'][i], np.exp(l)*o['held'][i], l, e, l/e, lo, hi, np.mean(g[k] > 0), o['p'][k][3]))
    A, B, d, e, C, W = real.words(o, dr); pr('   matched star mass: q slow %.2f +- %.2f fast %.2f +- %.2f; ln ratio %.2f +- %.2f = %.1f sigma. A %s, B %s -> %s' % (np.exp(o['p']['slow_m'][0]), np.exp(o['p']['slow_m'][0])*g['slow_m'].std(), np.exp(o['p']['fast_m'][0]), np.exp(o['p']['fast_m'][0])*g['fast_m'].std(), d, e, C, A, B, W))
pr('\nROWS (30 redraws each)')
for f in c.A0:
    for p in sorted(glob.glob(os.path.join(T, 'row_%s_*.json' % f))): o = json.load(open(p)); pr(real.line(o['name'], o))
g = np.load(os.path.join(T, 'gal.npz')); W = np.load(os.path.join(T, 'weigh.npz')); S = 10**np.polyval(W['sigc'], np.log10(np.clip(g['vd'], 1, None)) - 2.3)
pr('\nRED CALL in the sky shared with DESI, log M 10.9-11.8, z 0.02-0.14: share that DESI calls quiescent')
for nm, a, b in (('slow', 70, 190), ('middle', 190, 225), ('fast', 225, 450)):
    k = g['hit'] & (g['m'] > 10.9) & (g['m'] < 11.8) & (g['z'] > .02) & (g['z'] < .14) & (S > a) & (S <= b); pr('   %-6s ' % nm + '; '.join('p > %.2f: %.3f (n %d)' % (t, g['dq'][k & (g['pred'] > t)].mean(), (k & (g['pred'] > t)).sum()) for t in (.5, .95, .99)))
for t, n in (('STEP 1', 's1'), ('REDSHIFT ERRORS, COUNTS', 's1b'), ('CENTRAL-SPEED ERRORS', 's1c'), ('W AND SIGMA_RE', 's2'), ('SIGMA_RE SCATTER', 's2b'), ('PAIRS fresh', 's3_fresh'), ('LAW CHECKS', 's4a'), ('PLANTED canonical', 's4b_can'), ('PLANTED alt', 's4b_alt'), ('PLANTED, half unrelated, canonical', 's4c_can'), ('PLANTED, half unrelated, alt', 's4c_alt'), ('PLAIN SPEEDS', 's6'), ('FAKES: mocks at the fitted numbers', 's8_mocks'), ('FAKES: noise', 's8_noise'), ('CELLS of star mass', 's8_cells'), ('BLUE HOSTS', 's8_blue'), ('OLD SKY', 's8_old'), ('COMBINED ROW', 's8_comb'), ('NUMBER SLOPE OUTSIDE', 's8_prof'), ('LAW SPEED', 's8_law')):
    p = os.path.join(T, n + '.out')
    if os.path.exists(p): pr('\n==== ' + t); [pr(x.rstrip()) for x in open(p) if 'Warning' not in x and 'np.linalg' not in x]
open(os.path.join(c.HERE, 'second.out'), 'w').write('\n'.join(out) + '\n')
