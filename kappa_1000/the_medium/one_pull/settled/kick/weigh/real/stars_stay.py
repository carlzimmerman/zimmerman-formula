"""Does a galaxy keep its stars? LINE_REAL.md does not ask: one pull is reckoned with the matter that is there. After the graded runs, no vote. Kept: today at least 0.7 of the named mass inside 30 kpc (measured: over nine tenths up to 10^11.5 Msun, 0.9 at 1e12).
python3 -W ignore stars_stay.py > stars_stay.out      every stored row | steps <footing> <log mass> <steps for matter> <largest time step, billion years>: program one again with finer steps"""
import pathlib, sys
import numpy as np
HR = pathlib.Path(__file__).resolve().parent; mine = sys.argv[1:]; W = HR.parents[6] / '_external_data' / 'one_pull_settled_weigh'
if mine[:1] == ['steps']:
    f, x, sub_, hm = mine[1], float(mine[2]), int(mine[3]), float(mine[4])
    sys.argv = ['x']; p = HR / 'runs_real.py'; __file__ = str(p); t = p.read_text(); exec(compile(t[:t.index("if __name__ == '__main__':")], str(p), 'exec')); M = 10**x; o = None
    for low in ('1e-6', '1e-3'):
        o = subprocess.run([str(T / 'weigh'), repr(A0[f]), repr(M), '5.41', '10', '.1', 'two', str(zg(x)), '240', '2000', '140', repr(hm * min(1, (M / 1e10)**(1 / 3))), '.3', '900', 'both', '200', '0', '300.0', '1', low, '12.5', '13.28', repr(1 / 3), '1', str(sub_), '.5', '1', '1', '1', '1'], capture_output=True, text=True).stdout.split('\n')
        if not any(l.startswith('END') for l in o): break
    s = [np.array([[float(v) for v in y.split(':')] for y in l.split()[1:]]) for l in o if l.startswith('SEAT')][0]; m = next((l for l in o if l.startswith(('MEAN', 'END'))), ''); print(f'{f} 10^{x:g}, {sub_} steps for matter, steps up to {hm} billion years, floor {low}: inside 30 kpc today {np.interp(30, s[:, 2], s[:, 0]) / M:.2f} of the named mass; {m[:90]}', flush=True); sys.exit()
R = ['main', 'nopush', 'off', 'wide', 'small', 'near', 'far', 'carry', 'narrow', 'broad', 'before', 'v250', 'v350', 'early', 'late', 'fine', 'steps', 'narrow_steps']; SEVEN = (10., 10.25, 10.5, 10.75, 11., 11.25, 11.5)
for n in R:
    for prog in ('one', 'two'):
        p = W / (f'more_real_{n}.npz' if prog == 'one' else f'two_real_{n}.npz')
        if not p.exists(): continue
        z = np.load(p); g = 4.49850e-6 if prog == 'one' else 4.30091e-6
        for f in ('canonical', 'alt'):
            lost, other, asked = [], [], 0
            for x in np.arange(9., 12.01, .25):
                k = f'{f} 5.41 {x:.3f} 0' if prog == 'one' else f'{f} {x:.2f} 0'
                if k not in z: continue
                q = z[k]; m = np.interp(30, q[:, 0], q[:, 1] * q[:, 0]**2 / g) / 10**x; asked += x in SEVEN
                if m < .7: (lost if x in SEVEN else other).append(f'10^{x:g} {m:.2f}')
            print(f'{n:7s} program {prog}, {f}: {len(lost)} of the {asked} that ran lose their stars' + (': ' + ', '.join(lost) if lost else '') + (' | beside the seven: ' + ', '.join(other) if other else ''))
