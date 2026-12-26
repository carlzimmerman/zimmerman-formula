"""Where the resting zone ends and what matter lies outside it: runs ../two.c (unchanged but for one more printed line) over ordinary mass, share, footing and gathering time. python3 runs.py main|early|late|fine (fine: 480 clock shells in place of 140, after the reading)  ->  runs_<name>.npz. LINE_LIGHT.md"""
import math, os, pathlib, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np
H = pathlib.Path(__file__).resolve().parent; ACC = 3.0857e19 / 3.15576e16**2; A0 = {'canonical': 9.3603e-11 / ACC, 'alt': 1.1312e-10 / ACC}
s = (H.parent / 'two.c').read_text(); a = 'if(zs[i]==0||zs[i]==.2){printf("P %g",zs[i]);'; assert s.count(a) == 1
s = s.replace(a, 'if(zs[i]==0||zs[i]==.2){printf("D %g %.6g",zs[i],e>8?r[e-2]:0.);for(int q=0;q<nc;q++)printf(" %.6g:%.6g:%.6g:%.6g:%.2f",r[q],gb[q],gc[q],X[q],S[q+1]);printf("\\n");printf("P %g",zs[i]);')
T = pathlib.Path(tempfile.mkdtemp()); (T / 'two.c').write_text(s); subprocess.run(['cc', '-O2', '-o', str(T / 'two'), str(T / 'two.c'), '-lm'], check=True)
zg = lambda lm: float(np.interp(lm, [9, 10, 11, 12], [2.5, 2., 2., 1.5]))
FINE = 'fine' in sys.argv
def go(j):
    f, lm, share, zc = j; o = subprocess.run([str(T / 'two'), repr(A0[f]), repr(10**lm), str(share), '10', '.1', 'two', str(zc), '120', '500', '480' if FINE else '140', '.004', '.3', '150'], capture_output=True, text=True).stdout.split('\n'); d = {}
    for l in o:
        w = l.split()
        if w and w[0] == 'D': d[float(w[1])] = float(w[2]), np.array([[float(x) for x in y.split(':')] for y in w[3:]])
    return d.get(.2), d.get(0.), next((l for l in o if l.startswith('END')), '')
if __name__ == '__main__':
    n = sys.argv[1]; step = .125 if n == 'main' else .25; LM = np.arange(9., 12.001, step); J = [(f, float(m), s_, zg(m) if n in ('main', 'fine') else {'early': 4., 'late': 1.}[n]) for f in A0 for s_ in (5.41, 29.) for m in LM]
    with ThreadPoolExecutor(12) as ex: R = list(ex.map(go, J))
    out = dict(lm=LM); bad = []
    for j, r in zip(J, R):
        if r[1] is None: bad.append((*j, r[2])); continue
        for z, q in (('02', r[0]), ('0', r[1])): out[f'{j[0]} {j[2]:g} {j[1]:.3f} {z}'] = np.column_stack([q[1], np.full(len(q[1]), q[0])])
    np.savez_compressed(H.parents[3] / '_external_data' / 'one_pull_light' / f'runs_{n}.npz', **out)
    print(n, len(J), 'runs; no answer:', bad)
    for f in A0:
        for s_ in (5.41, 29.): print(f'  {f}, cold {s_:g}: resting zone ends at z = 0.2, kpc, for log mass ' + ', '.join(f'{m:.2f}: {out[f"{f} {s_:g} {m:.3f} 02"][0, 5]:.0f}' for m in LM[::1 if step > .2 else 2] if f'{f} {s_:g} {m:.3f} 02' in out))
