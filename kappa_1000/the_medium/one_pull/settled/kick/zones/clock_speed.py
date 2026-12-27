"""Does the clock stand still in a cluster? ../kick.c, unchanged but for one more printed line: radius, speed and rest switch of every clock shell. python3 clock_speed.py [log mass ...] -> clock_speed.out"""
import pathlib, sys
import numpy as np
HC = pathlib.Path(__file__).resolve().parent; mine = sys.argv[1:]; sys.argv = ['x']; p = HC.parent / 'runs_kick.py'; t = p.read_text(); __file__ = str(p); exec(compile(t[:t.index("if __name__ == '__main__':\n    {'scan'")], str(p), 'exec'))
s = (HC.parent / 'kick.c').read_text(); a = 'if(track>0&&t>=tn){tn+=track;'; assert s.count(a) == 1; s = s.replace(a, a + 'printf("F %.5g",t);for(int i=0;i<nc;i++)printf(" %.5g:%.5g:%.3f",r[i],v[i],S[i+1]);printf("\\n");'); (T / 'speed.c').write_text(s); subprocess.run(['cc', '-O2', '-o', str(T / 'speed'), str(T / 'speed.c'), '-lm'], check=True)
def one(x):
    M = 10**x; z = float(np.interp(x, [12, 13, 14.5, 15.5], [1.5, 1., .5, .3])); h = .004
    for low in ('1e-6', '1e-3'):
        o = subprocess.run([str(T / 'speed'), repr(A0['canonical']), repr(M), '5.41', '10', '.1', 'two', str(z), '120', '500', '140', str(h), '.3', '150', 'both', '200', '.5', '300.', '1', low], capture_output=True, text=True).stdout
        if '\nEND' not in o: break
    L = [(float(l.split()[1]), np.array([[float(y) for y in q.split(':')] for q in l.split()[2:]])) for l in o.split('\n') if l[:2] == 'F ']; out = []
    for tt, q in L[-12::2]:
        r, v, S = q.T; rest = S > .5; e = r[rest][-1] if rest.any() else 0; k = rest & (r > 100); out.append(f'   {tt:5.1f} Gyr: rests out to {e:6.0f} kpc; largest speed of a resting clock shell beyond 100 kpc {np.abs(v[k]).max() * .977792 if k.any() else float("nan"):7.1f} km/s, middle {np.median(np.abs(v[k])) * .977792 if k.any() else float("nan"):6.2f}; the outward speed of even stretching at the edge would be {67.4 * e / 1000:5.0f}')
    return f'== 10^{x:g} Msun of ordinary matter, canonical, kick 300 (program: {"stops" if chr(10) + "END" in o else "to today"})\n' + '\n'.join(out)
with ThreadPoolExecutor(3) as ex: [print(q, flush=True) for q in ex.map(one, [float(y) for y in mine] or [14., 14.25, 14.5])]
