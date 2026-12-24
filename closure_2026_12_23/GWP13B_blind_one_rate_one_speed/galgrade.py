"""GWP13B galaxies: counts. python3 galgrade.py -> galaxies.out"""
import glob, os, re, statistics as st
E = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '_external_data', 'gwp13b'); R = {}; NINE = (0, 1, 2, 3, 4, 5, 7, 8, 10)
for fn in sorted(glob.glob(E + '/gal_*.txt')):
    for s in open(fn):
        t, f, m, i, o = s.rstrip('\n').split('|'); R.setdefault((t, f, float(m)), {})[int(i)] = dict(re.findall(r'(\S+?)=(\S+)', o)) if o.startswith('RUN') else None
def held(v): return sum(bool(d) and d['OK'] == '1' for d in v.values()), sum(bool(v.get(i)) and v[i]['OK'] == '1' for i in NINE)
if __name__ == '__main__':
    out = open('galaxies.out', 'w')
    def say(x): print(x); out.write(x + '\n')
    say('tag footing mass | on the law of 12, of the nine unused | HOLDS or not | worst miss (dex, log10 pull over law) and where | worst miss by history | miss at R/2 by history | miss at R by history | free share inside R, last 1 Gyr: median, largest | free share of all that has turned: median, largest | meetings soft, breaking, of these on a free charge (median) | largest share of meetings between unequal shells | smallest calm share inside R at 1..13 Gyr')
    for k in sorted(R, key=lambda k: (k[0] != 'vote', k)):
        v = R[k]; g = [d for d in v.values() if d]; a, b = held(v); w = max(g, key=lambda d: abs(float(d['worst']))); fi = [1 - float(d['calm']) for d in g]; fh = [float(d['freehalo']) for d in g]; h = [d['hist'].split(',') for d in g]
        say(f"{k[0]:6s} {k[1]:9s} {k[2]:.0e} | {a} of {len(v)}, {b} of 9 | {'-' if len(v) < 12 else 'HOLDS' if a >= 10 and b >= 7 else 'does not hold'} | {float(w['worst']):+.3f} at {w['at']} kpc (R {w['R']}) | " + ' '.join(f"{float(v[i]['worst']):+.3f}" if v[i] else 'STOP' for i in sorted(v)) + ' | ' + ' '.join(f"{float(v[i]['half']):+.3f}" for i in sorted(v) if v[i]) + ' | ' + ' '.join(f"{float(v[i]['edge']):+.3f}" for i in sorted(v) if v[i]) +
            f" | {st.median(fi):.3f}, {max(fi):.3f} | {st.median(fh):.3f}, {max(fh):.3f} | {st.median(int(d['soft']) for d in g):.0f}, {st.median(int(d['brk']) for d in g):.0f}, {st.median(int(d['bfree']) for d in g):.0f} | {max(float(d['uneq']) for d in g):.3f} | " + ' '.join(f'{min(float(x[i]) for x in h):.2f}' for i in range(len(h[0]))))
