"""HOD1: grades the runs by FROZEN_CRITERIA.md. python3 -B hod1_grade.py -> hod1_grade.out
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import contextlib, io, os, re, sys
import numpy as np
ME = os.path.abspath(__file__); H = os.path.dirname(ME); F = os.path.join(H, '../../closure_2026_12_24/MWF1_milky_way_with_free_ordinary_matter/mwf1.py'); __file__ = F
with contextlib.redirect_stdout(io.StringIO()): exec(open(F).read().split('if __name__ == "__main__":')[0])
__file__ = ME
sys.path.insert(0, H); import hod1_run as R
LINES = []
def out(s=''): print(s, flush=True); LINES.append(s)
def num(l, k): return float(re.search(r'(?:^| )%s=(-?[\d.eE+-]+)' % k, l).group(1))
def vec(l, k): return np.array([float(x) for x in re.search(r'(?:^| )%s=(\S+)' % k, l).group(1).split(',')])
def refs():
    """FDS1's cold pulls of the flat and the round reference at the 14 places, (km/s)^2 / kpc, from the program itself"""
    o = {}
    for f in FT:
        t = R.sh([R.E + '/flat', R.B.A0[f], 'matter=' + R.B.MATTER, 'ref=1']); q = {n: np.array([float(x) for x in re.search(r'REF %s (.*)' % n, t).group(1).split()]) for n in ('ordinary', 'flat', 'round')}
        for n in q: q[n][11:] = q[n][11:] ** 2 / np.array([8.122, 20., 50.])
        o[f] = {n: q[n] - q['ordinary'] for n in ('flat', 'round')}
    return o
_pred = pred
def pred(kind, foot, p, q=None, eps=.003):
    """a kind that is a list of 14 numbers: the run's cold pull over the flat reference's, times the cold part of MWF1's flat field"""
    if not isinstance(kind, np.ndarray): return _pred(kind, foot, p, q, eps)
    n = newton(p); c = exact(p, foot, eps) - n; return np.r_[n[:3] + c[:3] * kind[11:], n[3:14] + c[3:14], n[14:] + c[14:] * kind[:11]]
def fitr(ratio, f, **k):
    """MWF1's fit with a ratio (fit() compares kind with words, so it goes in by a name)"""
    global pred; keep = pred; pred = lambda kind, foot, p, q=None, eps=.003: keep(ratio, foot, p, q, eps)
    try: return fit('run', f, **k)
    finally: pred = keep
def short(o): return '%-20s chi-square %5.1f, worst %.1f; %3.0f %3.0f %3.0f km/s, disc %.2f, column %.1f, bulge %.2f' % (o['word'], o['chi2'], max(np.abs(np.r_[o['dV'], o['t'][:4]])), *o['V'], *o['par'][:2], o['par'][2] / 1e10)
mk = lambda i, c, e: tuple(np.where(np.arange(4) == i, x, y) for x, y in zip((c, e), PRI))
ROWS = {'bulge 0.70 +- 0.1': dict(pri=mk(2, .70e10, .1e10)), 'Monari alone at the Sun': dict(dV=(np.r_[230.8, V3[1:]], np.r_[3.2, E3[1:]]))}
PICK = [('alt', w) for w in ('Y0.1', 'Y0.2', 'Y0.4', 'Y0.8', 'S2', 'S3', 'S4')]
def main():
    D = R.done(); ref = refs(); ok = {}
    out('After FROZEN_CRITERIA.md. canonical / alt apart. Known answers first.')
    for f in FT:
        a, b = fitr(np.ones(14), f)['chi2'], fitr(ref[f]['round'] / ref[f]['flat'], f)['chi2']; w = (67.4, 43.8) if f == 'canonical' else (65.5, 41.4); ok['2 ' + f] = abs(a - w[0]) < .5 and abs(b - w[1]) < 3
        out('  2 %-9s the ratio method: ratio 1 gives %.1f (%.1f), the round reference %.1f (%.1f)  %s' % (f, a, w[0], b, w[1], 'PASS' if ok['2 ' + f] else 'FAIL'))
    for f in FT:
        z = D.get(R.key(R.disc(f, '0', tag='zero', dt=.0005))); n = D.get(R.key(R.disc(f, 'F1e+06', tag='never'))); r = D.get(R.key(R.disc(f, 'Y0.2', tag='rnd', flat=0))); q = D.get(R.key(R.ball(f, 'Y0.2', 0, tag='rnd', aa=1, tg=3, tau=1.5)))
        if z: s, a = num(z, 'share'), num(z, 'strength'); ok['1 ' + f] = abs(s - 1) < .003 and abs(a - 1) < .003; out('  1 %-9s no floor: share %.4f, strength %.4f (1.000, 1.000)  %s' % (f, s, a, 'PASS' if ok['1 ' + f] else 'FAIL'))
        if n: s, a = num(n, 'share'), num(n, 'strength'); w = .23 if f == 'canonical' else .20; ok['5 ' + f] = abs(s - w) < .05 and abs(a - .54) < .05; out('  5 %-9s sabotage, a floor above every speed: share %.3f (%.2f), strength %.3f (0.54)  %s' % (f, s, w, a, 'PASS' if ok['5 ' + f] else 'FAIL'))
        if r and q: x, y, rr = vec(r, 'lm'), vec(q, 'lm'), vec(q, 'r'); m = (rr >= 3) & (rr <= rr[-1] / 2 + .1); d = np.abs(x - y)[m].max(); ok['4 ' + f] = d < .04; out('  4 %-9s round matter, floor Y 0.2, flat program against round: at most %.3f dex apart (0.04)  %s' % (f, d, 'PASS' if ok['4 ' + f] else 'FAIL'))
    base = {(f, m): num(D[R.key(R.ball(f, '0', m))], 'OK') > 0 for f in FT for m in R.MASS if R.key(R.ball(f, '0', m)) in D}
    out('  round galaxies without a floor on the law: ' + ', '.join('%s %g %s' % (f, m, 'yes' if v else 'NO') for (f, m), v in base.items()))
    for f in FT:
        out('\n== %s ==' % f); out('  floor   share strength misfit | Milky Way with ordinary matter free                                                             | round galaxies: worst dex off the law at 1e8, 1e9, 1e10, 1e11 (1e12)')
        for n in R.FORM:
            I, J2 = [], []
            for w in [x for x in R.FL + R.MORE if x[0] == n]:
                l = D.get(R.key(R.disc(f, w))); b = [D.get(R.key(R.ball(f, w, m))) for m in R.MASS]; t = ''
                if l: o = fitr(vec(l, 'cold') / ref[f]['flat'], f); good = o['word'] != 'FAILS'; I.append((w, good)); t = '%6.3f %7.3f %6.1f | %s' % (num(l, 'share'), num(l, 'strength'), num(l, 'misfit'), short(o))
                if all(b): v = [num(x, 'worst') for x in b]; g = all(num(x, 'OK') > 0 or not base.get((f, m), True) for x, m in zip(b[:4], R.MASS)); J2.append((w, g)); t += ' | %s  %s' % (' '.join('%+.2f' % x for x in v[:4]) + ' (%+.2f)' % v[4], 'ON THE LAW' if g else 'off')
                out('  %-7s %s' % (w, t))
            a, b = {w for w, g in I if g}, {w for w, g in J2 if g}; full = len(I) == len(J2) == (5 if n == 'F' else 7)
            if full: out('  -> %s on the first growth: %s' % (n, 'passes both at ' + ', '.join(sorted(a & b)) if a & b else 'HOLDS IT UP, LOSES THE LAW (Milky Way at %s; law at %s)' % (', '.join(sorted(a)), ', '.join(sorted(b)) or 'none') if a else 'DOES NOT HOLD'))
    # the values that pass both on the first growth: all four growths, then the rows
    for f, w in PICK:
        out('\n== %s, %s: the four growths ==' % (f, w)); V = []
        for r, a in R.GROW:
            l = D.get(R.key(R.disc(f, w, r, a)))
            if l: o = fitr(vec(l, 'cold') / ref[f]['flat'], f); V.append(o['word'] != 'FAILS'); out('  supply %d growth %.1f  share %.3f strength %.3f misfit %4.1f | %s' % (r, a, num(l, 'share'), num(l, 'strength'), num(l, 'misfit'), short(o)))
        if len(V) == 4: out('  -> passes %d of 4: %s' % (sum(V), 'HOLDS IT UP' if sum(V) >= 3 else 'not at this value'))
        l = D.get(R.key(R.disc(f, w)))
        for n, k in ROWS.items():
            if l: o = fitr(vec(l, 'cold') / ref[f]['flat'], f, **k); out('  row %-28s | %s' % (n, short(o)))
        for j in R.rows(f, w):
            l = D.get(R.key(j))
            if l: o = fitr(vec(l, 'cold') / ref[f]['flat'], f); out('  row %-28s | %s; share %.3f strength %.3f' % (j['tag'], short(o), num(l, 'share'), num(l, 'strength')))
    out('\nknown answers: %d of %d pass' % (sum(ok.values()), len(ok)))
    open(os.path.join(H, 'hod1_grade.out'), 'w').write('\n'.join(LINES) + '\n')
if __name__ == '__main__': main()
