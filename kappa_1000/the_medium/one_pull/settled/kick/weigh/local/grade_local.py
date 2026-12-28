"""Letters and word of LINE_LOCAL.md. python3 -W ignore grade_local.py > grade_local.out
Z1, Z2, Z3, P by ../smooth/grade_smooth.py's own function on this folder's stored runs; N, I, Q from the outputs beside this file."""
import pathlib, re, sys
import numpy as np
H = pathlib.Path(__file__).resolve().parent; p = H.parent / 'smooth' / 'grade_smooth.py'; t = p.read_text(); a = "ns_{prog}_{f}_gal_smooth_main_{r}_{x:g}.npz"; assert t.count(a) == 1; g = {'__name__': 'gs', '__file__': str(p)}
b = "P = float(np.mean([z[x]['depth'] for x in X4[1:]]))"; assert t.count(b) == 1; t = t.replace(b, "P = float(np.mean([z[x]['depth'].mean() for x in X4[1:]]))")      # some cases have fewer distances
exec(compile(t.replace(a, "loc_{prog}_{f}_{r}_{x:g}.npz"), str(p), 'exec'), g); BAD, OK = g['BAD'], g['OK']; rd = lambda n: (H / n).read_text() if (H / n).exists() else ''
def N(prog, f): m = re.search(rf'\[{f}\] N, program {prog}[^:]*: (?:whole )?(-?[\d.]+) (\w+)', rd('bunch_local.out')); return (float(m[1]), m[2]) if m else (None, None)
def I(f): m = re.search(rf'\[{f}\] I: worst ([\d.]+) per cent (\w+)', rd('bunch_local.out')); return m[2] if m else None
def Q(): v = [float(x) for l in rd('holes.out').split('\n') if l and not l.startswith('control') for x in re.findall(r'(0\.\d+)\(', l)]; m = 100 * np.mean(v); return ('PASS' if m <= 2 else 'STRAINED' if m <= 10 else 'FAIL'), f'{m:.3f} per cent on average over {len(v)} cases, {sum(x > 0 for x in v)} of them with any, worst {100 * max(v):.1f}'
if __name__ == '__main__':
    q, tell = Q(); print('Q ' + q + ': ' + tell)
    def row(f, r):
        o = [g['clusters'](p, f, r) for p in ('one', 'two')]
        if None in o: return None
        L = [dict(I=I(f), N=N(p, f)[1], Q=q, **c[0]) for p, c in zip(('one', 'two'), o)]; F = [k for k in L[0] if L[0][k] in BAD and L[1][k] in BAD]; O = [k for k in L[0] if (L[0][k] in BAD) != (L[1][k] in BAD)]; w = 'NO: ' + ', '.join(F) if F else 'YES, STRAINED' if O or L[0]['I'] != 'PASS' or q != 'PASS' else 'YES, AT A PRICE'; return w, L, o, O
    for f in ('canonical', 'alt'):
        m = row(f, 'main'); print(f'== {f}: ' + (m[0] if m else 'not all there yet')); chg = []
        for r in ('main', 'reach100', 'reach400', 'l1', 'l10', '14', '14.5', 'no_reach'):
            x = row(f, r)
            if not x: print(f'   {r}: not all there yet'); continue
            vote = r not in ('main', 'no_reach'); chg += [r] if vote and m and x[0] != m[0] else []; print(f'   {r}{"" if r != "no_reach" else " (no vote)"}: {x[0]}' + (f'; one program only at {", ".join(x[3])}' if x[3] else ''))
            for p, L, c in zip(('one', 'two'), x[1], x[2]): print(f'      {p}: ' + ' '.join(f'{k} {v}' for k, v in L.items()) + ' | ' + (f'bunching {N(p, f)[0]} | ' if r == 'main' else '') + c[1])
        print(f'   [{f}] ' + (m[0] if m else '') + (', FRAGILE: ' + ', '.join(chg) if chg else ', no row changes it'))
