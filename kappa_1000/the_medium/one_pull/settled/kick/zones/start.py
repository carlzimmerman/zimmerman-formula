"""Where every shell of cold matter round a lone galaxy is at redshift 0.5, how fast it moves in or out and how much it turns: ../kick.c with one line added that prints them. Law on (v_k 300) and law never on (v_k 0).
python3 start.py <canonical|alt> -> _external_data/kick_zones/start_<footing>.npz : per mass and v_k radius, speed, turning (L), has it turned back, its own turning when it does, mass; the zone's edge"""
import pathlib, sys
import numpy as np
HC = pathlib.Path(__file__).resolve().parent; mine = sys.argv[1:]; sys.argv = ['x']; p = HC.parent / 'runs_kick.py'; t = p.read_text(); __file__ = str(p); exec(compile(t[:t.index("if __name__ == '__main__':\n    {'scan'")], str(p), 'exec'))
OUT = HC.parents[5] / '_external_data' / 'kick_zones'; f = mine[0]; LM = (10., 10.5, 11., 11.5); s = (HC.parent / 'kick.c').read_text(); a = 'if(zs[i]==0||zs[i]==.2){printf("D %g'; assert s.count(a) == 1
s = s.replace(a, 'if(zs[i]==.5)for(int k=0;k<ncold;k++)printf("C %.6g %.6g %.6g %d %.6g %.6g\\n",Rc[k],Vc[k],Lc[k],back[k],spin[k],dm[k]);' + a); (T / 'start.c').write_text(s); subprocess.run(['cc', '-O2', '-o', str(T / 'start'), str(T / 'start.c'), '-lm'], check=True)
def job(k):
    x, v = k; M = 10**x; h = .004 * min(1, 300 / max(v, 1) * (M / 1e10)**(1 / 3)); o = subprocess.run([str(T / 'start'), repr(A0[f]), repr(M), '5.41', '10', '.1', 'two', str(zg(x)), '120', '500', '140', str(h), '.3', '150', 'both', '200', '0', str(v), '1', '1e-3'], capture_output=True, text=True).stdout.split('\n')
    return k, np.array([[float(y) for y in l.split()[1:]] for l in o if l[:2] == 'C ']), [float(l.split()[2]) for l in o if l.startswith('E 0.5')], [l for l in o if l.startswith('END')]
with ThreadPoolExecutor(8) as ex:
    o = {}
    for (x, v), c, e, end in ex.map(job, [(x, v) for x in LM for v in (300., 0.)]):
        o[f'{x:g} {v:g}'] = c; o[f'{x:g} {v:g} edge'] = e[0]; m = lambda r: c[c[:, 0] < r, 5].sum() / 10**x; print(f'{f} 10^{x:g} v_k {v:g}: zone out to {e[0]:.0f} kpc at z = 0.5; {len(c)} shells; cold mass over 10^{x:g} inside 10, 30, 100, 300, 1000, 2000 kpc ' + ', '.join(f'{m(r):.2f}' for r in (10, 30, 100, 300, 1000, 2000)), *end, flush=True)
np.savez_compressed(OUT / f'start_{f}.npz', **o)
