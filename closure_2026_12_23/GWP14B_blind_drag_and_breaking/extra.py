"""GWP14B, written after the voting clusters were read; no vote. Seeds 2 and 3, steps and places half as wide, and choice 1 of PLAN.md turned round (shells that both still spread meet too: 'both0').
python3 extra.py PROCS run | python3 extra.py 1 read -> extra.out"""
import os, sys
from multiprocessing import Pool
import grid, groups, score
X = {'both0': dict(both0=1), 'seed2': dict(seed=2), 'seed3': dict(seed=3), 'half': dict(wid=.025, eta=.025, dtmax=.01)}
grid.VARS.update(X); groups.V.update(X)
def job(c): (grid.one if c[0] == 'c' else groups.one)(c[1])
if __name__ == '__main__':
    if sys.argv[2] == 'run':
        os.nice(10); T = [('c', (k, f, e, v)) for v in X for e in (grid.EE if v != 'half' else (.4, .25, .6)) for f in grid.A0 for k in grid.KIND] + [('g', (v, s, f, e)) for v in X for e in (.4, .25) for f in grid.A0 for s in (1, 2)]
        with Pool(int(sys.argv[1])) as p:
            for _ in p.imap_unordered(job, T, 1): pass
    else:
        out = open('extra.out', 'w')
        for v in X:
            for f in grid.A0:
                c = score.hist(v, f); s = f"{f} {v}: clusters {score.word14(v, f, c)}; by GWP13's rule {score.word13(c)} | " + ' '.join(f'{e}: C100 {a[0]:+.2f} C300 {b[0]:+.2f};' for e, (a, b) in c.items())
                for e in (.4, .25): a, b = (groups.miss(v, i, f, e)[0] for i in (1, 2)); s += f" | groups {e}: {a:+.3f}, {b:+.3f} {'AGREE' if min(a, b) <= .1 and max(a, b) >= -.1 else 'MISS'}"
                print(s); out.write(s + '\n')
