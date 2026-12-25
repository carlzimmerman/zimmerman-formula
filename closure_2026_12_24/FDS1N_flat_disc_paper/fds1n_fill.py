"""FDS1N: fills the paper's template from the stored runs of FDS1 (inputs/runs.txt there), so that no result is typed by hand, and draws its figure.
  python3 -B fds1n_fill.py          writes flat_galaxy_run_forward_2026.tex and fds1n_share.pdf
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, re, sys
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); L = H + '/../FDS1_flat_disc_run_forward'; T = 'flat_galaxy_run_forward_2026'; FT = ('canonical', 'alt'); A0N = {'canonical': '9.36', 'alt': '11.31'}; LOW = {'canonical': .29, 'alt': .35}
def runs(mutate=False):
    R = []; one = dict(l.rstrip('\n').split('\t') for l in open(L + '/inputs/runs.txt'))
    for k, r in one.items():
        t, f, rat, aa, tg, tau, nc, o = k.split('|'); d = {a: ([float(x) for x in b.split(',')] if ',' in b else float(b)) for a, b in re.findall(r'(\S+)=(\S+)', r)}
        d.update(tag=t, foot=f, rat=float(rat), aa=float(aa), opt=dict((x.split('=')[0], float(x.split('=')[1])) for x in o.split(',') if x)); R.append(d)
    if mutate:
        for d in R:
            if d['tag'] == 'vote' and d['foot'] == 'alt' and d['rat'] == 60 and d['aa'] == 1: d['share'] -= .02; d['V20'] += 1
    return R
def pick(R, tag, f=None): return [d for d in R if d['tag'] == tag and (f is None or d['foot'] == f)]
def rng(x, n): a, b = '%.*f' % (n, min(x)), '%.*f' % (n, max(x)); return a if a == b else a + ' to ' + b
def grade(): return open(L + '/fds1_grade.out').read()
def out(name): return open(L + '/' + name).read()
def values(R):
    V = pick(R, 'vote'); g = grade(); v = {}; s = np.array([d['share'] for d in V]); hist = np.array([d['hist'] for d in V])  # hist: the share in each billion years, ending at 4, 5, ... 13, 13.8
    v['NVOTE'] = {8: 'eight'}[len(V)]; v['WORSTPCT'] = '%.1f' % (np.ceil(1000 * max(abs(s - 1))) / 10)
    rows = []
    for f in FT:
        for i, d in enumerate(sorted(pick(R, 'vote', f), key=lambda d: (d['rat'], d['aa']))): rows.append('%s & %g, %s & %.3f & %.3f & %.1f & %.1f\\\\' % ('$%s\\times10^{-11}$' % A0N[f] if i == 0 else '', d['rat'], 'slow' if d['aa'] == .5 else 'fast', d['share'], d['strength'], d['V8'], d['V20']))
        if f == 'canonical': rows.append('\\midrule')
    v['TABLE'] = '\n'.join(rows)
    c, a = pick(R, 'vote', 'canonical')[0], pick(R, 'vote', 'alt')[0]
    v['FLATV'] = '%.1f and %.1f (%.1f and %.1f for the larger $a_0$)' % (c['flatV8'], c['flatV20'], a['flatV8'], a['flatV20']); v['ROUNDV'] = '%.1f and %.1f (%.1f and %.1f)' % (c['roundV8'], c['roundV20'], a['roundV8'], a['roundV20'])
    ref = [l.split() for l in out('fds1_refs.out').splitlines() if l.startswith('REF ') and l.split()[1] != 'grid']; q = []
    for i in range(len(ref)):
        if ref[i][1] == 'flat': fl, ro = np.array(ref[i][2:13], float), np.array(ref[i + 1][2:13], float); q += list(100 * (fl / ro - 1))
    od = np.array(ref[0][2:13], float); cx = [(np.array(ref[i][2:13], float) - od)[7] / (np.array(ref[i + 1][2:13], float) - od)[7] for i in range(len(ref)) if ref[i][1] == 'flat']; v['DOWNX'] = '%.1f' % min(cx)  # at 7.9 kpc
    v['HALF'] = '%.1f' % (np.floor(10 * min(d['half8'] for d in V)) / 10)
    v['DOWNLO'], v['DOWNHI'] = '%.0f' % min(q), '%.0f' % max(q)
    v['SFOUR'] = rng(hist[:, 0], 2); k = next(i for i in range(hist.shape[1]) if (hist[:, i:] > .99).all()); v['TNINE'] = ('three', 'four', 'five', 'six', 'seven', 'eight', 'nine')[k]
    m = max(max(d['sz8'], d['sR8']) for d in V); v['COLDTXT'] = 'under %.0f\\kms\\ up and down and in and out' % np.ceil(m + 1e-9)
    n = [tuple(map(float, x)) for x in re.findall(r'speeds within ([\d.]+) per cent \(1\), pulls within ([\d.]+)', g)]; v['KA1V'], v['KA1P'] = '%.2f' % max(x[0] for x in n), '%.2f' % max(x[1] for x in n)
    n = [tuple(map(float, x)) for x in re.findall(r'galaxy law at most ([\d.]+) dex \(0\.10\), from the round program at most ([\d.]+)', g)]; need4 = len(n) == 4; v['KA2A'], v['KA2B'], v['KA2C'], v['KA2D'] = ['%.3f' % max(x[i] for x in n[j::2]) for j in (0, 1) for i in (0, 1)] if need4 else ['CHECK'] * 4  # supply 20 votes, supply 60 beside
    lim = {(int(a), b): c for a, b, c in re.findall(r'shared error +(\d+) per cent, (\w+) *: within 4 of the best up to a share of ([\d.]+)', out('fds1_limit.out'))}; v['LIMFIVE'], v['LIMTEN'] = ['%s and %s' % (lim[k, 'canonical'], lim[k, 'alt']) for k in (5, 10)]
    v['KA3'] = rng([d['share'] for d in pick(R, 'rest')], 2); e = max(abs(d['stray']) for d in pick(R, 'rest')); v['KA4'] = 'one part in %s' % ('100,000' if e <= 1.01e-5 else '10,000' if e <= 1.01e-4 else '1,000')
    v['SAB'] = ' and '.join('%.2f' % d['share'] for f in FT for d in pick(R, 'nopush', f)); v['NOMEET'] = ' and '.join('%.2f' % d['share'] for f in FT for d in pick(R, 'nomeet', f))
    return v
def fill(R, texts):
    s = open(H + '/' + T + '.tmpl.tex').read(); v = values(R); v.update(texts(R, v))
    for k, x in v.items(): s = s.replace('@@%s@@' % k, x)
    left = re.findall(r'@@\w+@@', s)
    return s, left, v
def figure(R):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family': 'sans-serif', 'font.size': 8.5, 'axes.edgecolor': '#c2c2c2', 'axes.labelcolor': '#666666', 'xtick.color': '#666666', 'ytick.color': '#666666', 'text.color': '#191919', 'pdf.fonttype': 42})
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw=dict(width_ratios=(1.25, 1), wspace=.3)); t = np.r_[np.arange(4, 14) - .5, 13.4]
    S = [(d['opt']['k'], d) for d in pick(R, 'scan', 'canonical')] + [(500., d) for d in pick(R, 'vote', 'canonical') if d['rat'] == 20 and d['aa'] == 1]; S.sort(key=lambda x: x[0]); col = ('#84b9f3', '#519ced', '#257de0', '#1b64be', '#0f4a96', '#0e3d7e')
    ends = []
    for (k, d), c in zip(S, col): a.plot(t, d['hist'], color=c, lw=1.8, solid_capstyle='round'); ends.append([d['hist'][-1], '%g' % k])
    ends.sort(); y = [e[0] for e in ends]
    for _ in range(200):
        for i in range(1, len(y)):
            if y[i] - y[i - 1] < .068: m = (y[i] + y[i - 1]) / 2; y[i - 1], y[i] = m - .0345, m + .0345
    for (h, k), yy in zip(ends, y): a.text(13.75, yy, k, va='center', fontsize=8)
    a.text(13.75, max(y) + .09, 'K, cm$^2$/g', fontsize=7.5, color='#666666', ha='left'); a.axhline(.29, color='#666666', lw=1, ls=(0, (4, 3))); a.text(3.2, .03, 'dashed: the most the Milky Way allows', fontsize=7.5, color='#666666', va='bottom'); a.set(xlim=(3, 13.6), ylim=(0, 1.2), xlabel='billion years after the start of the universe', ylabel='share of the flat shape')
    q = sorted([(d['opt']['k'], d['share'], d['strength']) for d in pick(R, 'scan', 'canonical')] + [(d['opt']['k'], d['share'], d['strength']) for d in pick(R, 'third', 'canonical') if d['rat'] == 20] + [(500., d['share'], d['strength']) for d in pick(R, 'vote', 'canonical') if d['rat'] == 20 and d['aa'] == 1]); x = np.array([max(z[0], .3) for z in q])
    for i, m, c, n in ((1, 'o', '#257de0', 'share of the flat shape'), (2, 's', '#f47230', 'strength')): b.plot(x, [z[i] for z in q], color=c, lw=1.8, marker=m, ms=5.5, mec='white', mew=1, label=n, clip_on=False)
    b.axhline(.29, color='#666666', lw=1, ls=(0, (4, 3)))
    b.set_xscale('log'); b.set(xlim=(.24, 620), ylim=(0, 1.2), xlabel='rate of meetings K, cm$^2$/g', ylabel='today'); b.set_xticks([.3, 1, 5, 15, 50, 500]); b.set_xticklabels(['0', '1', '5', '15', '50', '500']); b.minorticks_off(); b.legend(frameon=False, loc='lower right', fontsize=8, handlelength=1.6, bbox_to_anchor=(1.02, 0))
    for q in (a, b): q.grid(axis='y', color='#e7e7e7', lw=.6); q.set_axisbelow(True); [q.spines[z].set_visible(False) for z in ('top', 'right')]; q.tick_params(length=0); q.set_yticks([0, .2, .4, .6, .8, 1])
    fig.savefig(H + '/fds1n_share.pdf', bbox_inches='tight', metadata={'CreationDate': None}); fig.savefig(os.environ.get('FDS1N_PNG', os.devnull) if 'FDS1N_PNG' in os.environ else os.devnull, format='png', dpi=170, bbox_inches='tight'); plt.close(fig)
if __name__ == '__main__':
    from fds1n_texts import texts
    R = runs(); s, left, v = fill(R, texts); open(H + '/' + T + '.tex', 'w').write(s); figure(R); print('filled', len(v), 'places; left open:', left)
