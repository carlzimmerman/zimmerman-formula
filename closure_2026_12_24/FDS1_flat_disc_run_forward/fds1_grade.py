"""FDS1: the words, from runs.txt by the frozen rules. python3 -B fds1_grade.py -> fds1_grade.out
Information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, re
import numpy as np
import fds1_run as F
H = os.path.dirname(os.path.abspath(__file__)); O = []; D = F.done(); SEEN = []
CHI = {'canonical': (43.8, 44.6, 46.0, 47.8, 50.0, 52.5, 55.2, 58.0, 61.1, 64.2, 67.4), 'alt': (41.4, 41.6, 42.7, 44.3, 46.5, 49.1, 52.0, 55.1, 58.5, 62.0, 65.5)}; LOW = {'canonical': .29, 'alt': .35}
def say(x=''): print(x); O.append(x)
def rd(l): d = dict(re.findall(r'(\S+)=(\S+)', l)); return {k: ([float(x) for x in v.split(',')] if ',' in v else float(v)) for k, v in d.items()}
def got(tag, f): return [(j, rd(D[F.key(j)])) for s in F.SETS.values() for j in s if j['tag'] == tag and j['foot'] == f and F.key(j) in D]
PF = lambda x: 'PASS' if x else 'FAIL'
chi = lambda f, s: np.interp(np.clip(s, 0, 1), np.linspace(0, 1, 11), CHI[f])
def word(f, R):
    s, a = np.array([r['share'] for r in R]), np.array([r['strength'] for r in R]); need = .75 * len(R)
    if (s >= .7).sum() >= need: return 'IT LIES DOWN'
    if ((s <= LOW[f]) & (a >= .8) & (a <= 1.25)).sum() >= need: return 'THE MILKY WAY COMES BACK'
    return 'HALF WAY'
nm = lambda j: 'supply %g, growth %g' % (j['rat'], j['aa'])
def ref(f):
    import subprocess
    o = subprocess.run([F.E + '/fds1', 'ref=1', F.B.A0[f], 'matter=' + F.E + '/matter.txt'], capture_output=True, text=True).stdout; x = np.array([float(v) for v in [l for l in o.splitlines() if l.startswith('REF flat')][0].split()[2:]])
    m = np.load(F.E + '/mwf1_%s.npy' % f); return max(abs(x[11:] / np.sqrt(np.array([8.122, 20, 50]) * m[:3]) - 1)), max(abs(x[:11] / m[14:25] - 1))
def roundprog(j):
    """the round program for the same growth, run to today: excess over the galaxy law at the same places"""
    n = F.B.shells(j['foot'], j['rat'], j['aa'], j['tg'], j['tau'], t0=14.); return rd(open(n + '.run').read())
for f in F.FT:
    say('== %s ==' % f); ok = []
    a, b = ref(f); ok.append(a <= .01 and b <= .03); say('  %s  1 the flat reference is MWF1\'s field: speeds within %.2f per cent (1), pulls within %.2f (3)' % (PF(ok[-1]), 100 * a, 100 * b))
    for j, r in got('round', f):
        p = roundprog(j); x, y, rm = np.array(r['lm']), np.array(p['lm']), np.array(r['r']); u = (rm >= 3) & (rm < .51 * p['R']); w, d = max(abs(x[u])), max(abs(x[u] - y[u])); g = w <= .1 and d <= .04; frozen = j['rat'] == 20
        if frozen: ok.append(g)
        say('  %s  2 round matter, %s: from the galaxy law at most %.3f dex (0.10), from the round program at most %.3f (0.04)%s' % (PF(g), nm(j), w, d, '' if frozen else '; beside, no vote')); say('           here  ' + ' '.join('%+.3f' % v for v in x)); say('           round ' + ' '.join('%+.3f' % v for v in y) + '   at ' + ' '.join('%.0f' % v for v in rm) + ' kpc')
    for j, r in got('rest', f):
        ok += [r['share'] >= .85, abs(r['stray']) <= .03]; say('  %s  3 the flat state left alone for 2 billion years: share %.3f (0.85 or more)' % (PF(ok[-2]), r['share'])); say('  %s  4 its energy books: off by %.5f (0.03)' % (PF(ok[-1]), r['stray']))
    for j, r in got('nopush', f): ok.append(r['share'] < .5); say('  %s  5 no push, no meetings: share %.3f, strength %.2f (under 0.5)' % (PF(ok[-1]), r['share'], r['strength']))
    for j, r in got('nomeet', f): say('        no meetings, push on: share %.3f, strength %.2f%s' % (r['share'], r['strength'], ': settling has no part in the word' if r['share'] >= .7 else ''))
    V = got('vote', f); full = len(V) == 4 and len(ok) == 5
    for j, r in V:
        say('  %s: share %.3f, strength %.3f (strength held at 1: %.3f), misfit %.2f; calm %.3f; %.1f km/s at the Sun, %.1f at 20 kpc (flat %.1f, %.1f; round %.1f, %.1f); by billion years %s' % (nm(j), r['share'], r['strength'], r['share1'], r['misfit'], r['calm'], r['V8'], r['V20'], r['flatV8'], r['flatV20'], r['roundV8'], r['roundV20'], ' '.join('%.2f' % x for x in r['hist'])))
        say('        calm charge at 8 / 20 kpc: random speeds up and down %.1f / %.1f km/s, in and out %.1f / %.1f; half of it lies within %.2f / %.2f kpc of the plane; unsolved steps %d' % (r['sz8'], r['sz20'], r['sR8'], r['sR20'], r['half8'], r['half20'], r['unsolved']))
    if V:
        w = word(f, [r for _, r in V]); m = np.mean([r['share'] for _, r in V]); T = []
        for t, name in (('grid', 'grid twice as fine'), ('bits', 'twice the bits'), ('third', 'meetings a third'), ('late', 'ordinary matter late')):
            R = got(t, f)
            for j, r in R: say('  row %s, %s: share %.3f, strength %.3f, %.1f km/s at the Sun, unsolved %d; by billion years %s' % (name, nm(j), r['share'], r['strength'], r['V8'], r['unsolved'], ' '.join('%.2f' % x for x in r['hist'])))
            if len(R) == 2 and word(f, [r for _, r in R]) != w: T.append(name)
        for j, r in sorted(got('scan', f), key=lambda x: x[0]['o']['k']): say('  scan, no vote, K %g: share %.3f, strength %.3f; %.1f km/s at the Sun, %.1f at 20 kpc; random speeds at the Sun up and down %.1f, in and out %.1f km/s; by billion years %s' % (j['o']['k'], r['share'], r['strength'], r['V8'], r['V20'], r['sz8'], r['sR8'], ' '.join('%.2f' % x for x in r['hist'])))
        for j, r in got('spin', f): say('  spin, no vote, %g of the bits go round the same way: share %.3f, strength %.3f; %.1f km/s at the Sun, %.1f at 20 kpc; the calm charge turns at %.1f km/s at 8 kpc and %.1f at 20; by billion years %s' % (j['o']['spin'], r['share'], r['strength'], r['V8'], r['V20'], r['vp8'], r['vp20'], ' '.join('%.2f' % x for x in r['hist'])))
        for t, name in (('twin', 'no meetings after 3 billion years, as in the blind program'), ('fine', 'the same at a quarter of the first step'), ('thirdhalf', 'meetings a third, half the step')):
            for j, r in got(t, f): say('  beside, %s, %s: share %.3f, strength %.3f; %.1f km/s at the Sun, %.1f at 20 kpc; random speeds at the Sun %.1f and %.1f km/s; by billion years %s' % (name, nm(j), r['share'], r['strength'], r['V8'], r['V20'], r['sz8'], r['sR8'], ' '.join('%.2f' % x for x in r['hist'])))
        for j, r in got('restk0', f): say('  beside, the flat state at rest, no meetings, step %g: share %.3f, energy off by %.6f of the field, random speeds at the Sun %.1f and %.1f km/s' % (j['o']['dt'], r['share'], r['stray'], r['sz8'], r['sR8']))
        for t in ('step', 'seed'):
            for j, r in got(t, f): say('  beside, %s, %s: share %.3f, strength %.3f' % ({'step': 'half the step', 'seed': 'a second draw'}[t], nm(j), r['share'], r['strength']))
        nrow = sum(len(got(t, f)) for t in ('grid', 'bits', 'third', 'late'))
        say('  WORD %s: %s%s; mean share %.3f, chi-square of the Milky Way there %.1f (round %.1f, flat %.1f)%s' % (f, w if all(ok) else 'NO WORD (reading: %s)' % w, (', FRAGILE: ' + ', '.join(T)) if T else ', no row turns it' if nrow == 8 else ', rows not all in', m, chi(f, m), CHI[f][0], CHI[f][-1], '' if full else '   [NOT ALL IN: %d of 4 growths, %d of 5 checks]' % (len(V), len(ok))))
    say()
say('Termination line: FDS1; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.')
open(H + '/fds1_grade.out', 'w').write('\n'.join(O) + '\n')
