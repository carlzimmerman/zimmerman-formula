"""The local action with a reach of 100 kpc (LINE_100.md). The programs of the page before as they stand, only their settings changed.
python3 run100.py clusters <one|two> <canonical|alt> <row> <x> | bunch <one|two> <canonical|alt> <reach> | holes <block> <reach> | grade"""
import pathlib, sys
H = pathlib.Path(__file__).resolve().parent; UP = H.parent; todo = sys.argv[1:]
NEW = {'c_l1': (1., 100., 14.25), 'c_l10': (10., 100., 14.25), 'c_14': (5., 100., 14.), 'c_14.5': (5., 100., 14.5), 'c_13.5': (5., 100., 13.5), 'c_70': (5., 70., 14.25), 'o_13.5': (5., 200., 13.5)}
sys.path.insert(0, str(UP))
def go(name, swaps, argv):
    p = UP / name; t = p.read_text()
    for a, b in swaps: assert t.count(a) == 1, (name, t.count(a), a); t = t.replace(a, b)
    sys.argv = [str(p)] + argv; exec(compile(t, str(p), 'exec'), dict(__name__='__main__', __file__=str(p)))
if todo[0] == 'clusters': go('clusters_local.py', [("ROWS = {", "ROWS = {" + ', '.join(f"'{k}': {v}" for k, v in NEW.items()) + ", ")], todo[1:])
if todo[0] == 'bunch': go('bunch_local.py', [('(5., 200.)', f'(5., {float(todo[3])})')], todo[1:3])
if todo[0] == 'holes':      # potential of all matter with a reach: a point of matter, and the round halo by the solver of surfaces.py
    r = float(todo[2]); print(f'# reach {r:g} kpc, block {todo[1]}', flush=True)
    go('holes.py', [("U = U - G * m * (1 - np.exp(-d / 5)) / d;", f"U = U - G * m * (np.exp(-d / {r}) - np.exp(-d / 5)) / d / (1 - (5 / {r})**2);"),
        ("U = U + np.where(r < R, G * M / R * (np.log(np.maximum(r, 5) / R) - 1), -G * M / np.maximum(r, 1));", f"a_ = np.geomspace(.3, 2e4, 6000); W_ = SF.round_(a_, M * np.minimum(a_ / R, 1), 5., {r})[0]; U = U + np.interp(np.log(np.maximum(r, .3)), np.log(a_), W_);"),
        ("G = 4.49850e-6;", f"sys.path.insert(0, {str(UP)!r}); import surfaces as SF; G = SF.G;")], [todo[1]])
if todo[0] == 'grade':
    import re, numpy as np
    src = (UP / 'grade_local.py').read_text(); s = dict(__name__='gl', __file__=str(UP / 'grade_local.py')); exec(compile(src, 'grade_local', 'exec'), s); cl = s['g']['clusters']; BAD = s['BAD']
    old = (UP / 'virgo' / 'reach_bunch.out').read_text(); new = (H / 'bunch.out').read_text() if (H / 'bunch.out').exists() else ''; txt = {}
    for part in (old + new).split('# reach ')[1:]: k = float(part.split()[0]); txt[k] = txt.get(k, '') + part
    txt[200.] = (UP / 'bunch_local.out').read_text()
    def num(k, f): I = re.search(rf'\[{f}\] I: worst ([\d.]+) per cent (\w+)', txt.get(k, '')); N = [re.search(rf'\[{f}\] N, program {p}[^:]*: (?:whole )?(-?[\d.]+) (\w+)', txt.get(k, '')) for p in ('one', 'two')]; return (I[1], I[2]) if I else ('-', 'NOT RUN'), [(n[1], n[2]) if n else ('-', 'NOT RUN') for n in N]
    h = (H / 'holes.out').read_text() if (H / 'holes.out').exists() else ''; v = [float(x) for l in h.split('\n') if l and l[0] != '#' and not l.startswith('control') for x in re.findall(r'(0\.\d+)\(', l)]; m = 100 * np.mean(v) if v else np.nan; q = 'PASS' if m <= 2 else 'STRAINED' if m <= 10 else 'FAIL'; print(f'Q {q}: {m:.3f} per cent on average over {len(v)} cases, {sum(x > 0 for x in v)} with any, worst {100 * max(v or [0]):.1f}')
    R = {'reach100': 100., 'c_l1': 100., 'c_l10': 100., 'c_14': 100., 'c_14.5': 100., 'c_13.5': 100., 'c_70': 70., 'main': 200., 'o_13.5': 200.}
    for f in ('canonical', 'alt'):
        first = None; chg = []
        for r, k in R.items():
            o = [cl(p, f, r) for p in ('one', 'two')]
            if None in o: print(f'   {f} {r}: not all there'); continue
            I, N = num(k, f); L = [dict(I=I[1], N=n[1], Q=q, **c[0]) for n, c in zip(N, o)]; F = [z for z in L[0] if L[0][z] in BAD and L[1][z] in BAD]; O = [z for z in L[0] if (L[0][z] in BAD) != (L[1][z] in BAD)]; w = 'NO: ' + ', '.join(F) if F else 'YES, STRAINED' if O or I[1] != 'PASS' or q != 'PASS' else 'YES, AT A PRICE'
            beside = r in ('main', 'o_13.5'); first = first or w; chg += [r] if not beside and w[:7] + w[7:12] != first[:7] + first[7:12] else []; print(f'== {f} {r}' + (' (no vote)' if beside else '') + f': {w}' + (f'; one program only at {", ".join(O)}' if O else '') + f' | I {I[0]} N {N[0][0]} {N[1][0]}')
            for p, l, c in zip(('one', 'two'), L, o): print(f'      {p}: ' + ' '.join(f'{a} {b}' for a, b in l.items()) + ' | ' + str(c[1])[:230])
        print(f'   [{f}] {first}' + (', FRAGILE: ' + ', '.join(chg) if chg else ', no row changes it'))
