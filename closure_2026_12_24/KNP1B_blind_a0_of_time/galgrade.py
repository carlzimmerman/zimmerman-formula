"""KNP1B counts and words, by ADDENDUM_A. python3 -B galgrade.py -> galaxies.out. With SET: prints, for each footing, the p to run next"""
import os, re, sys
E = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '_external_data', 'knp1b')
ROW = [('ctl', 'a0 fixed (control)'), ('p1', 'p = 1'), ('rate', 'a0 fixed, rate as 1/H'), ('p05', 'p = 1/2'), ('p025', 'p = 1/4'), ('p075', 'p = 3/4')]
def read(tag, f):
    fn = os.path.join(E, f'gal_{tag}.txt'); R = {}
    for l in open(fn) if os.path.exists(fn) else []:
        t, g, m, i, o = l.rstrip('\n').split('|')
        if g == f and m == '3e11': R[int(i)] = dict(re.findall(r'(\S+?)=(\S+)', o)) if o.startswith('RUN') else None
    return R
def held(R): return sum(bool(d) and d['OK'] == '1' for d in R.values())
def holds(s, r, f): R = read(s + '_' + r, f); assert len(R) == 4, (s, r, f); return held(R) >= 3
if __name__ == '__main__':
    if len(sys.argv) > 1:
        for f in ('canonical', 'alt'): print(f, 'p075 .75' if holds(sys.argv[1], 'p05', f) else 'p025 .25')
        sys.exit()
    out = open('galaxies.out', 'w')
    def say(x): print(x); out.write(x + '\n')
    say('3e11 Msun. Per history 3 6 9 10: worst miss (dex, log10 of pull over the law of today\'s a0, and at which kpc) | miss at R/2 | miss at R | share of charge set free inside R, last 1 Gyr | breakings')
    for s, n in (('A', 'SET A, GWP14B\'s vote settings'), ('B', 'SET B, two shells that both still spread may meet')):
        for f in ('canonical', 'alt'):
            say(f'\n{n}, {f}')
            for r, w in ROW:
                R = read(s + '_' + r, f)
                if not R: continue
                g = lambda k: ' '.join(f"{float(R[i][k]):+.3f}" if R[i] else 'STOP' for i in sorted(R))
                say(f"{w:22s} {held(R)} of {len(R)} {'HOLDS' if held(R) >= 3 else 'FAILS'} | " + ' '.join(f"{float(d['worst']):+.3f}@{float(d['at']):.0f}" if d else 'STOP' for _, d in sorted(R.items())) + f" | {g('half')} | {g('edge')} | " + ' '.join(f"{1 - float(d['calm']):.3f}" for _, d in sorted(R.items()) if d) + ' | ' + ' '.join(d['brk'] for _, d in sorted(R.items()) if d))
            h = lambda r: holds(s, r, f); word = 'a0 MAY FOLLOW H' if h('p1') else 'a0 MAY FALL, BUT SLOWER THAN H' if h('p05') else 'a0 MUST STAND STILL'
            say(f'word by the letter: {word}' + ('' if h('ctl') else '; BUT THE CONTROL ROW FAILS TOO'))
    say('\nseed 2 beside seed 1, set A, history 9: worst miss, miss at R')
    for f in ('canonical', 'alt'):
        for r, w in ROW[:4]:
            a, b = read('A_' + r, f), read('S_' + r, f)
            if 9 in b: say(f"{f:9s} {w:22s} {a[9]['worst']} {b[9]['worst']} | {a[9]['edge']} {b[9]['edge']}")
