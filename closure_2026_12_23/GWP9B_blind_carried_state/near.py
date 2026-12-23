"""GWP9B, second setting NEAR (0.577 v* canonical, 0.5 v* alt). No program changed: this driver sets another switch speed and another folder, then uses grid.py, groups.py, galrun.py, score.py, galgrade.py as they stand.
python3 -B near.py check | clusters PROCS | groups PROCS | gal PROCS | grade"""
import os, sys, textwrap
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import model
if sys.argv[1:2] != ['check']:
    X = {'canonical': .577, 'alt': .5}; model.EXT = os.path.join(model.EXT, 'near'); model.SET['own'] = lambda f: X[f] * model.VSTAR[f]; model.SET['near'] = model.SET['own']
import grid
def text(fn, *ch):
    t = open(os.path.join(HERE, fn)).read()
    for a, b in ch: assert a in t, a; t = t.replace(a, b)
    return t
G9 = ("'gwp9b')", "'gwp9b', 'near')")
if __name__ == '__main__':
    os.nice(5); w = sys.argv[1]; n = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    if w == 'check':      # OWN through this driver must give the stored run back
        import numpy as np
        o = grid.cluster('CLASH', 'canonical', 2., .35, .25, sc=model.SET['own']('canonical'), **grid.RES['f']); d = np.load(grid.name('f', 'CLASH', 'canonical', .25, 'own')); print('check: largest relative gap to the stored OWN run', float(np.abs(o[0] / d['K'] - 1).max()))
    if w == 'clusters':
        T = [('f', k, f, e, 'own') for e in (.4, .25, .6) for f in model.A0 for k in model.KIND] + [('f', k, f, .4, 'seed2') for f in model.A0 for k in model.KIND]
        with grid.Pool(n) as p: list(p.imap_unordered(grid.one, T, 1))
    if w == 'groups':
        import groups as g
        T = [(v, b, s, f, e) for e in (.4, .25, .6) for v in ('vote', 'nopush') for f in model.A0 for b in range(3) for s in (0., 1.)]
        with g.Pool(n) as p: list(p.imap_unordered(g.one, T, 1))
    if w == 'gal':
        t = text('galrun.py', G9)
        for a in (['NEAR', str(n), 'near', '2', '1e11,3e11,1e10,1e9'], ['NEARseed2', str(n), 'near', '2', '3e11', 'seed=2']): sys.argv = ['galrun.py'] + a; exec(compile(t, 'galrun.py', 'exec'), {'__file__': os.path.join(HERE, 'galrun.py'), '__name__': 'x'})
    if w == 'grade':
        os.chdir(HERE); head = 'NEAR: s_c = ' + ', '.join(f'{f} {model.SET["own"](f):.1f} km/s today' for f in model.A0) + '. In this file "own" means NEAR.\n'
        def run(t, fn, d): exec(compile(t, fn, 'exec'), d); s = open(fn).read(); open(fn, 'w').write(head + s)
        run(text('galgrade.py', G9, ("'galaxies.out'", "'galaxies_NEAR.out'")) + '\nout.close()\n', 'galaxies_NEAR.out', {'__file__': os.path.join(HERE, 'galgrade.py')})
        run(text('score.py', ("'clusters.out'", "'clusters_NEAR.out'")), 'clusters_NEAR.out', {'__file__': os.path.join(HERE, 'score.py'), '__name__': '__main__'})
        import groups as g
        t = text('groups.py', ("'groups.out'", "'groups_NEAR.out'"), ('for e in (.4, .25):', 'for e in (.4, .25, .6):')); run(textwrap.dedent(t[t.index("    out = open("):]) + '\nout.close()\n', 'groups_NEAR.out', g.__dict__)
