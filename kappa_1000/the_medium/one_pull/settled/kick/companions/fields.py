"""The pull round a lone galaxy over time, from ../kick.c with the smallest kick that works (150 km/s, price on), both footings, share 5.41, eleven masses. python3 fields.py [v_k [footing]] -> _external_data/kick_companions/field_<footing>_<log mass>[_vk].txt
../kick.c is unchanged but for one more line of print (its tracked times also give r, g_N, X, q of every clock shell)"""
import pathlib, sys
import numpy as np
HC = pathlib.Path(__file__).resolve().parent; mine = list(sys.argv); sys.argv = ['x']; t = (HC.parent / 'runs_kick.py').read_text(); __file__ = str(HC.parent / 'runs_kick.py'); exec(compile(t[:t.index("if __name__ == '__main__':\n    {'scan'")], __file__, 'exec')); sys.argv = mine      # not av: the text run above has an av of its own and would set mine aside (it did once: 200 and 300 ran as 150)
O = HC.parents[5] / '_external_data' / 'kick_companions'; O.mkdir(exist_ok=True); V = float(mine[1]) if len(mine) > 1 else 150.; TAG = '' if V == 150 else f'_{V:g}'
s = (HC.parent / 'kick.c').read_text(); a = 'if(track>0&&t>=tn){tn+=track;'; assert s.count(a) == 1; s = s.replace(a, a + 'printf("F %.5g",t);for(int i=0;i<nc;i++)printf(" %.5g:%.5g:%.5g:%.3f",r[i],gb[i]+gc[i],X[i],Q[i]);printf("\\n");'); (T / 'dump.c').write_text(s); subprocess.run(['cc', '-O2', '-o', str(T / 'dump'), str(T / 'dump.c'), '-lm'], check=True)
def one(j):
    f, x = j; M = 10**x; h = .004 * min(1, 300 / V * (M / 1e10)**(1 / 3))
    for low in ('1e-6', '1e-3'):
        o = subprocess.run([str(T / 'dump'), repr(A0[f]), repr(M), '5.41', '10', '.1', 'two', str(zg(x)), '120', '500', '140', str(h), '.3', '150', 'both', '200', '.05', repr(V), '1', low], capture_output=True, text=True).stdout
        if '\nEND' not in o: break
    (O / f'field_{f}_{x:.2f}{TAG}.txt').write_text('\n'.join(l for l in o.split('\n') if l[:2] == 'F ')); e = [l for l in o.split('\n') if l.startswith('E 0 ')]; m = [l for l in o.split('\n') if l.startswith('MEAN')]; return f, x, low, 'END' if '\nEND' in o else 'to today', e, m[0][:40] if m else ''
if __name__ == '__main__':
    with ThreadPoolExecutor(8) as ex: [print(*q, flush=True) for q in ex.map(one, [(f, x) for x in np.arange(9., 11.51, .25) for f in (mine[2:] or A0)])]
