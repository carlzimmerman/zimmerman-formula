"""HOD2: grades the runs by FROZEN_CRITERIA.md. python3 -B -W ignore hod2_grade.py -> hod2_grade.out
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import json, os, re, subprocess, sys
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); sys.path.insert(0, os.path.join(H, '../HOD1_what_could_hold_it_off_the_disc'))
import numpy as np, hod2_run as R, hod1_grade as G
LINES = []
def out(s=''): print(s, flush=True); LINES.append(s)
num, vec, FT = G.num, G.vec, R.FT
def main():
    D = R.done(); ref = G.refs(); Z = json.load(open(H + '/hod2_ref.json')); ok = {}; get = lambda j: D.get(R.key(j)); W = {}
    say = lambda n, v, t: (ok.__setitem__(n, bool(v)), out('  %s  %s  %s' % ('PASS' if v else 'FAIL', n, t)))
    out('After FROZEN_CRITERIA.md. canonical / alt apart. Known answers first.')
    s = float(re.search(r'worst (\S+)', subprocess.run([R.E + '/flat', 'slope=1'], capture_output=True, text=True).stdout).group(1)); say('2 stress against the slope of the energy', s < 1e-5, 'worst %.1e (1e-5)' % s)
    for f in FT:
        a, b = [get(j) for j in R.SETS['known'] if j['tag'] == 'zero' and j['foot'] == f][0], None
        if a: say('1 ' + f + ', no stiffness', abs(num(a, 'share') - 1) < .003 and abs(num(a, 'strength') - 1) < .003, 'share %.4f, strength %.4f (1.000, 1.000)' % (num(a, 'share'), num(a, 'strength')))
        for al, n in ((1, '3'), (30, '4')):
            l = get(R.still(f, al)); q = Z['%s|%s' % (f, '1' if al == 1 else 'stiff')]
            if l: v = (num(l, 'V8'), num(l, 'V20')); say('%s %s, set round, stiffness %d' % (n, f, al), abs(num(l, 'share') - q['share']) < .08 and max(abs(v[0] - q['V'][0]), abs(v[1] - q['V'][1])) < 2, 'share %.3f, strength %.3f, %.1f and %.1f km/s; at rest %.3f, %.3f, %.1f and %.1f' % (num(l, 'share'), num(l, 'strength'), *v, q['share'], q['strength'], *q['V'][:2]))
        l = [get(j) for j in R.SETS['known'] if j['tag'] == 'round' and j['foot'] == f][0]
        if l: x, r = vec(l, 'lm'), vec(l, 'r'); m = (r >= 3) & (r <= r[-1] / 2 + .1); w = x[m][np.abs(x[m]).argmax()]; say('5 ' + f + ', round ordinary matter', abs(w) < .1, 'worst %+.3f dex off the galaxy law (0.10)' % w)
        l = [get(j) for j in R.SETS['known'] if j['tag'] == 'melts' and j['foot'] == f][0]
        if l: say('6 ' + f + ', sabotage: every touch sets afresh', num(l, 'share') > .8, 'share %.3f (0.8 or more)' % num(l, 'share'))
    row = lambda j, l, o: '%-7s supply %d growth %.1f round %g spread %-4g share %.3f strength %.3f misfit %4.1f strain %.3f | %s' % (j['tag'], j['rat'], j['aa'], j['tg'], j['tau'], num(l, 'share'), num(l, 'strength'), num(l, 'misfit'), num(l, 'S'), G.short(o))
    fit = lambda f, l, **k: G.fitr(vec(l, 'cold') / ref[f]['flat'], f, **k)
    for f in FT:
        out('\n== %s ==' % f); V = []
        for j in R.SETS['vote']:
            l = get(j) if j['foot'] == f else None
            if l: o = fit(f, l); V.append((o['word'], o['chi2'])); out('  ' + row(j, l, o))
        if len(V) == 4: n = sum(w != 'FAILS' for w, c in V); c = np.mean([c for w, c in V]); W[f] = 'IT HOLDS IN TIME' if n >= 3 else 'IT GIVES WAY' if c > 60 else 'HALF WAY'; out('  -> %d of 4 STRAINED or better, mean chi-square %.1f: %s' % (n, c, W[f]))
        for j in R.SETS['rows']:
            l = get(j) if j['foot'] == f else None
            if l: out('  row ' + row(j, l, fit(f, l)))
    # addendum A, alt only: finer grid on all four growths, rarer meetings on two more, other random numbers
    A = [j for j in R.SETS['rows'] if j['foot'] == 'alt' and j['tag'] in ('grid', 'third')] + R.SETS['added']; X = {}
    if any(get(j) for j in R.SETS['added']): out('\n== addendum A, alt ==')
    for j in A:
        l = get(j)
        if l: o = fit('alt', l); X.setdefault(j['tag'], []).append((o['word'], o['chi2'])); out('  ' + row(j, l, o) + (', seed %d' % j['o']['seed'] if 'seed' in j['o'] else ''))
    v = X.get('grid', [])
    if len(v) == 4: n = sum(w != 'FAILS' for w, c in v); c = np.mean([c for w, c in v]); out('  -> finer grid: %d of 4 pass, mean chi-square %.1f: %s' % (n, c, 'the word stands' if n >= 3 else 'the word becomes ' + ('IT GIVES WAY' if c > 60 else 'HALF WAY')))
    v = X.get('third', [])
    if len(v) == 3: out('  -> a third of the meetings: %d of 3 fail%s' % (sum(w == 'FAILS' for w, c in v), ': TURNS IT' if sum(w == 'FAILS' for w, c in v) >= 2 else ''))
    # addendum B, alt only: one grid finer again
    B = {}; big = 0.
    if any(get(j) for j in R.SETS['finest']): out('\n== addendum B, alt ==')
    for j in R.SETS['finest']:
        l = get(j)
        if l: o = fit('alt', l); B.setdefault(j['tag'], []).append((o['word'], o['chi2'])); out('  ' + row(j, l, o))
        if l and j['tag'] == 'finest': g = get(R.disc('alt', 'grid', rat=j['rat'], aa=j['aa'], he=.6)); big = max(big, abs(num(l, 'share') - num(g, 'share')))
    v = B.get('finest', [])
    if len(v) == 3: n = sum(w != 'FAILS' for w, c in v); c = np.mean([c for w, c in v]); out('  -> grid 0.4 kpc: %d of 3 pass, mean chi-square %.1f: %s; largest move of a share from 0.6 to 0.4 kpc %.2f: %s' % (n, c, 'the word stands' if n == 3 else 'the word becomes ' + ('IT GIVES WAY' if c > 60 else 'HALF WAY'), big, 'SETTLED' if big <= .1 else 'NOT SETTLED'))
    j = R.SETS['beside'][0]
    if get(j): out('\n== beside, alt, grid 0.3 kpc, no line hangs on it ==\n  ' + row(j, get(j), fit('alt', get(j))))
    # addendum C, canonical only: the page's four growths at 0.4 kpc
    C = []; js = [R.SETS['canon'][0], R.SETS['pair'][1]] + R.SETS['canon'][1:]
    if all(get(j) for j in js):
        out('\n== addendum C, canonical ==')
        for j in js: o = fit('canonical', get(j)); C.append((o['word'], o['chi2'])); out('  ' + row(j, get(j), o))
        n = sum(w != 'FAILS' for w, c in C); c = np.mean([c for w, c in C]); out('  -> grid 0.4 kpc: %d of 4 pass, mean chi-square %.1f: %s' % (n, c, 'the word becomes IT GIVES WAY' if n < 3 and c > 60 else 'HALF WAY stays'))
    # MWF1's own seven rows on the voting runs
    if len(W) == 2:
        N7 = G.np; K, EK = G.K, G.EK; mk = G.mk
        S7 = {'disc 2.64 +- 0.13': dict(pri=mk(0, 2.64, .13)), 'column +- 2.1': dict(pri=mk(1, 33.1, 2.1)), 'bulge 1.56 +- 0.3': dict(pri=mk(2, 1.56e10, .3e10)), 'bulge 0.70 +- 0.1': dict(pri=mk(2, .70e10, .1e10)), "5 per cent added to each pull's error": dict(dK=(K, N7.hypot(EK, .05 * K))), 'Monari alone at the Sun': G.ROWS['Monari alone at the Sun'], 'eps 0': dict(eps=0.)}
        out("\n== MWF1's own rows on the voting runs: chi-square, + ONE MILKY WAY DOES IT, ~ STRAINED, x FAILS; passes of 4 ==")
        for f in FT:
            for n, k in S7.items():
                T = [fit(f, get(j), **k) for j in R.SETS['vote'] if j['foot'] == f]; c = sum(o['word'] != 'FAILS' for o in T); out('  %-9s %-38s %s  %d of 4%s' % (f, n, ' '.join('%5.1f%s' % (o['chi2'], {'O': '+', 'S': '~', 'F': 'x'}[o['word'][0]]) for o in T), c, '' if (c >= 3) == (W[f] == 'IT HOLDS IN TIME') else '  TURNS IT'))
    out('\nknown answers: %d of %d pass' % (sum(ok.values()), len(ok))); open(H + '/hod2_grade.out', 'w').write('\n'.join(LINES) + '\n')
if __name__ == '__main__': main()
