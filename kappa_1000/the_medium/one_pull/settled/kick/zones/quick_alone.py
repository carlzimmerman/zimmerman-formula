"""Does a quicker switch leave lone galaxies and clusters as they were? (LINE_SWITCH.md, beside, no vote). ../kick.c with only tau changed: 20 million years as written, 2, 0.2. python3 quick_alone.py <canonical|alt>
Lone lumps, kick 300, cold share 5.41, price on. Told: where the law ends at z = 0.2; the pull over the law's at 30 and 100 kpc, mean since z = 0.5; for clusters the share of 10 to 1000 kpc with the law on"""
import pathlib, sys
import numpy as np
HC = pathlib.Path(__file__).resolve().parent; mine = sys.argv[1:]; sys.argv = ['x']; p = HC.parent / 'runs_kick.py'; t = p.read_text(); __file__ = str(p); exec(compile(t[:t.index("if __name__ == '__main__':\n    {'scan'")], str(p), 'exec'))
f = mine[0]; src = (HC.parent / 'kick.c').read_text(); assert src.count('tau=.02;') == 1; T = pathlib.Path(tempfile.mkdtemp()); LM = (10., 10.5, 11., 11.5, 14., 14.5)
for tau in ('.02', '.002', '.0002'):
    (T / 'q.c').write_text(src.replace('tau=.02;', f'tau={tau};')); subprocess.run(['cc', '-O2', '-o', str(T / 'kick'), str(T / 'q.c'), '-lm'], check=True); J = {x: (f, 10**x, 5.41, zg(x) if x < 13 else zg(12.), 200, 140, 0, 300., 1) for x in LM}; R = many(list(J.values())); print(f'{f}, switch answers in {float(tau) * 1000:g} million years: ' + '; '.join(f'10^{x:g} ' + (f'STOPS ({R[j]["END"]})' if .2 not in R[j]['D'] or not R[j]['MEAN'] else f'law out to {R[j]["D"][.2][0]:.0f} kpc, pull {R[j]["MEAN"][0]:.3f} {R[j]["MEAN"][2]:.3f}') for x, j in J.items()), flush=True)
