"""How many model galaxies of 1e10 to 10^11.5 Msun (seven masses) lose their one steady pull? Lost: mean from z = 0.5 on more than 10 per cent off the law's, or swinging by 0.3 or more, at 30 or at 100 kpc (H1's own marks, asked of every mass at both radii), or the run stops. After the first runs, no vote. python3 -W ignore steady.py > steady.out"""
import pathlib, sys
H = pathlib.Path(__file__).resolve().parent; sys.argv = ['x']; g = {'__name__': 'grade', '__file__': str(H / 'grade_weigh.py')}; exec(compile((H / 'grade_weigh.py').read_text(), 'grade_weigh', 'exec'), g)
for n, s in (('main', 'as graded'), ('nopush', 'as graded, without the push'), ('main_share', 'as graded, momentum shared'), ('mixed', 'inner half compact, outer half wide'), ('mixed_share', 'the same, momentum shared'), ('middling', 'middling'), ('compact', 'compact'), ('compact_shells', 'compact, more shells'), ('compact_share', 'compact, momentum shared'), ('compact_nopush', 'compact, without the push'), ('compact_off', "compact, the kick's clock without this switch")):
    o, bad, tot = [], 0, 0
    for p in ('one', 'two'):
        for f in g['A0']:
            l = []
            for x in (10., 10.25, 10.5, 10.75, 11., 11.25, 11.5):
                a = g['get'](p, n, f, x)
                if a == 'none': break
                tot += 1
                if a is None: l.append(f'10^{x:g} stops'); continue
                m = a['m']; w = [f'{r} kpc {m[i]:.2f} +- {m[i + 1]:.2f}' for r, i in ((30, 0), (100, 2)) if abs(m[i] - 1) > .1 or m[i + 1] >= .3]
                if w: l.append(f'10^{x:g} ' + ', '.join(w))
            else: bad += len(l); o.append(f'   program {p}, {f}: {len(l)} of 7' + (': ' + '; '.join(l) if l else ''))
    print(f'== {s}: {bad} of {tot} lost'); print('\n'.join(o))
