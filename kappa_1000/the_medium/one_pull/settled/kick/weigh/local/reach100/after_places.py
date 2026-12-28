"""After the grading, no vote: light clusters (10^13.5 Msun of ordinary matter) with the galaxies at the same share of the cluster's edge as in the main cluster.
python3 after_places.py <one|two> <canonical|alt> <x>     places 2000 to 1000 kpc times 10^(-0.75/3)"""
import pathlib, sys
UP = pathlib.Path(__file__).resolve().parent.parent; p, f, x = sys.argv[1:4]; k = 10**(-.25)
t = (UP / 'clusters_local.py').read_text()
for a, b in (("ROWS = {", "ROWS = {'a_13.5': (5., 100., 13.5), "), ("    p, f, r, x = ME[0]", f"    C.DS = C.DS * {k!r}\n    p, f, r, x = ME[0]")): assert t.count(a) == 1, a; t = t.replace(a, b)
sys.path.insert(0, str(UP)); sys.argv = ['x', p, f, 'a_13.5', x]; g = dict(__name__='__main__', __file__=str(UP / 'clusters_local.py')); exec(compile(t, 'clusters_local', 'exec'), g)
import numpy as np
o = g['o']; n = np.atleast_2d(np.array(o['each'])); print(f'# places {" ".join(f"{D:.0f}" for D in g["C"].DS)} kpc | {p} {f} 10^{x} | 0.44 x worst share {.44 * o["n"][0]:.4f} | places kept {len(n)}', flush=True)
