"""Known answer (b) of LINE_BACK.md looked at more closely: the kick's program with the law on, cold mass inside 10, 30 and 100 kpc and the zone's edge at every tenth of a billion years after redshift 0.5, instead of one moment. python3 stay_on.py <canonical|alt>"""
import pathlib, sys
import numpy as np
HC = pathlib.Path(__file__).resolve().parent; mine = sys.argv[1:]; sys.argv = ['x']; p = HC.parent / 'runs_kick.py'; t = p.read_text(); __file__ = str(p); exec(compile(t[:t.index("if __name__ == '__main__':\n    {'scan'")], str(p), 'exec'))
f = mine[0]; LM = (10., 10.5, 11., 11.5); s = (HC.parent / 'kick.c').read_text(); a = 'if(track>0&&t>=tn){tn+=track;'; assert s.count(a) == 1
s = s.replace(a, a + 'if(t>tof(.5)-.06)printf("F %.5g %.5g %.5g %.5g %.5g\\n",t-tof(.5),itp(10,cr,cm,ncold+1),itp(30,cr,cm,ncold+1),itp(100,cr,cm,ncold+1),ej?r[ej-1]:0.);'); (T / 'on.c').write_text(s); subprocess.run(['cc', '-O2', '-o', str(T / 'on'), str(T / 'on.c'), '-lm'], check=True)
def job(x):
    M = 10**x; h = .004 * min(1, (M / 1e10)**(1 / 3)); o = subprocess.run([str(T / 'on'), repr(A0[f]), repr(M), '5.41', '10', '.1', 'two', str(zg(x)), '120', '500', '140', str(h), '.3', '150', 'both', '200', '.1', '300.', '1', '1e-3'], capture_output=True, text=True).stdout.split('\n'); return x, np.array([[float(y) for y in l.split()[1:]] for l in o if l[:2] == 'F '])
with ThreadPoolExecutor(4) as ex:
    for x, q in ex.map(job, LM):
        q[:, 1:4] /= 10**x; k = (q[:, 0] > 1.7) & (q[:, 0] < 2.7); print(f'{f} 10^{x:g}, law on, mean of 1.7 to 2.7 billion years after redshift 0.5: cold mass over ordinary inside 10, 30, 100 kpc ' + ', '.join(f'{q[k, i].mean():.2f} (least {q[k, i].min():.2f}, most {q[k, i].max():.2f})' for i in (1, 2, 3)) + f'; zone out to {q[0, 4]:.0f} kpc at the start, {q[k, 4].mean():.0f} then', flush=True)
