"""How fast cold dark energy falls back into a galaxy once its law goes off. ../kick.c with one change: from redshift 0.5 on the law is off for good (nothing pays, q goes to 0). python3 refill.py <canonical|alt> -> _external_data/kick_zones/refill_<footing>.npz : cold mass inside r at times after the loss"""
import pathlib, sys
import numpy as np
HC = pathlib.Path(__file__).resolve().parent; mine = sys.argv[1:]; sys.argv = ['x']; p = HC.parent / 'runs_kick.py'; t = p.read_text(); __file__ = str(p); exec(compile(t[:t.index("if __name__ == '__main__':\n    {'scan'")], str(p), 'exec'))
OUT = HC.parents[5] / '_external_data' / 'kick_zones'; f = mine[0]; LM = (9.5, 10., 10.5, 11., 11.5, 12.); r = np.geomspace(1, 3000, 240)
s = (HC.parent / 'kick.c').read_text()
def put(a, b):
    global s
    assert s.count(a) == 1, (s.count(a), a); s = s.replace(a, b)
put('int up=S[i+1]>.5&&(price?', 'int up=t<tof(.5)&&S[i+1]>.5&&(price?'); a = 'if(track>0&&t>=tn){tn+=track;'
put(a, a + 'if(t>tof(.5)-.06){printf("F %.5g",t-tof(.5));for(int i=0;i<ncold;i++)if(i%4==0)printf(" %.5g:%.5g",cr[i+1],cm[i+1]);printf("\\n");}'); (T / 'refill.c').write_text(s); subprocess.run(['cc', '-O2', '-o', str(T / 'refill'), str(T / 'refill.c'), '-lm'], check=True)
def job(x):
    M = 10**x; h = .004 * min(1, (M / 1e10)**(1 / 3)); o = subprocess.run([str(T / 'refill'), repr(A0[f]), repr(M), '5.41', '10', '.1', 'two', str(zg(x)), '120', '500', '140', str(h), '.3', '150', 'both', '200', '.1', '300.', '1', '1e-3'], capture_output=True, text=True).stdout.split('\n'); T_, C = [], []
    for l in o:
        if l[:2] == 'F ': w = l.split(); q = np.array([[float(y) for y in z.split(':')] for z in w[2:]]); T_.append(float(w[1])); C.append(np.interp(r, np.concatenate([[0], q[:, 0]]), np.concatenate([[0], q[:, 1]])))
    return x, np.array(T_), np.array(C), [l for l in o if l.startswith('END')]
with ThreadPoolExecutor(6) as ex:
    o = dict(r=r)
    for x, tt, C, e in ex.map(job, LM):
        o[f'{x:g} t'] = tt; o[f'{x:g} c'] = C; q = lambda t, R: np.mean([np.interp(R, r, c) for u, c in zip(tt, C) if abs(u - t) < .16]) / 10**x
        print(f'{f} 10^{x:g}: cold mass over 10^{x:g} inside 10 / 30 / 100 kpc, billion years after the law goes off: ' + '; '.join(f'{t:g}: ' + ' / '.join(f'{q(t, R):.2f}' for R in (10, 30, 100)) for t in (0, .5, 1, 1.5, 2, 3, 4)), *e, flush=True)
np.savez_compressed(OUT / f'refill_{f}.npz', **o)
