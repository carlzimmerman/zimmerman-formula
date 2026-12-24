"""PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
PA23 known answers and the sabotage. python3 known.py -> known.out"""
import os, re, subprocess, numpy as np
from multiprocessing.pool import ThreadPool
HERE = os.path.dirname(os.path.abspath(__file__)); X = os.path.join(HERE, '..', '..', '_external_data'); GAL = os.path.join(X, 'pa23', 'gal5')
def gal(a): return subprocess.run(['nice', '-n', '10', GAL] + a.split(), capture_output=True, text=True).stdout.strip()
H = ['rat=%d aa=%g tg=%g tau=%g' % (q, a, g, t) for q in (20, 60) for a in (.5, 1) for g, t in ((1.5, .3), (3, 1.5), (6, 2.5))]
def F(w, form, s, b2):
    u = w / 200.
    if form == 1: return np.maximum(u, .1) ** (1 - s)
    b = b2 / u ** 2; g = lambda b: b * b / (1 + 1.5 * b ** 1.65); return u * g(b) / g(b2)
def paper(sg, w0, form, s, b2, soft, q=.15):
    w = np.linspace(.01, 14 * sg, 200001); p = w * w * np.exp(-w * w / 4 / sg ** 2); p /= p.sum()
    if form == 3: B = np.minimum((w / w0) ** s, 10); return (p * (1 + B)).sum(), (p * B).sum(), (p * (1 + B) * w * w).sum() * q * (2 - q) / 4
    f = F(w, form, s, b2)
    P = np.where(w >= w0, 1 - (w0 / w) ** 2 if soft else 1., 0.); return (p * f).sum(), (p * f * P).sum(), (p * f * w * w).sum() * q * (2 - q) / 4
def ka1():
    want = [l.split('|')[4] for l in open(os.path.join(X, 'gwp14b', 'gal_vote.txt')) if l.startswith('vote|canonical|1e10|3|')][0].strip()
    got = gal('mb=1e10 n=6000 a0=9.3603e-11 k=500 q=.15 wb=900 law=2 ' + H[3]); g = lambda t: re.search(r' lm=(\S+)', t).group(1)
    return g(want) == g(got), 'GWP14 rule put back, 1e10 Msun, history 3, all eleven radii to the last digit: ' + g(got)[:60]
def ka2(c):
    form, s, soft, w0 = c; o = gal(f'test=9 n=3000 cm=2e13 k=500 sg=150 law=3 iso=1 form={form} s={s} b2=5 soft={soft} wb={w0} trials=1500'); a, b, w, off, nn = map(float, re.search(r'all (\S+) fast (\S+) warm (\S+) off (\S+) n (\d+)', o).groups())
    A, B, W = paper(150., w0, form, s, 5., soft); r = a / A, (b / B if B > 1e-6 else 1.), w / W
    return all(abs(x - 1) < .02 for x in r) and off == 0, f'gas at rest, form {form} s {s:.2f} soft {soft} w0 {w0:.0f}: rate, breaking, warmth over the sums on paper {r[0]:.4f} {r[1]:.4f} {r[2]:.4f}; steps whose books are off {off:.0f}; {nn:.0f} meetings'
def ka3(a):
    o = gal('test=6 mb=1e10 n=4000 rb=200 cm=1e12 k=500 eps=.5 tend=4 law=3 iso=1 soft=1 ' + a); s = float(re.search(r'stray (\S+)', o).group(1)); bad = 'bad=1' in a
    return (s > .01) if bad else (s < .01), ('SABOTAGE refused if stray > 0.01, ' if bad else 'lone ball with bounce, ') + a + ': ' + o[:210]
J = [(ka1, ())] + [(ka2, (c,)) for c in ((1, 1., 1, 300.), (1, 2 / 3, 1, 300.), (1, 4 / 3, 0, 300.), (2, 1., 1, 300.), (1, 0., 0, 1e9), (3, 7., 1, 400.))] + [(ka3, (a,)) for a in ('form=1 s=1 wb=1e27', 'form=1 s=1 wb=150', 'form=2 b2=5 wb=150', 'form=3 s=7 wb=200 iso=0', 'form=3 s=7 wb=200 iso=0 bl=0 fs=0', 'form=1 s=1 wb=1e27 bad=1')]
if __name__ == '__main__':
    with ThreadPool(6) as p: Z = p.map(lambda j: j[0](*j[1]), J)
    with open(os.path.join(HERE, 'known.out'), 'w') as g:
        g.write("PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.\n")
        for ok, t in Z: s = ('PASS  ' if ok else 'FAIL  ') + t; print(s); g.write(s + '\n')
