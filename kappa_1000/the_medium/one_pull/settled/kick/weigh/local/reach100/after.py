"""After the grading, no vote: cases of the holes check again with cells half as wide (168^3).
python3 after.py <block> holes   the cases that had a hole on the coarse cells | first   the first of every five"""
import pathlib, re, sys
H = pathlib.Path(__file__).resolve().parent; UP = H.parent; b, which = sys.argv[1:3]; r = 100.
part = (H / 'holes.out').read_text().split(f'# reach 100 kpc, block {b}\n')[1].split('# reach')[0]
v = [float(x) for l in part.split('\n') if l and not l.startswith('control') for x in re.findall(r'(0\.\d+)\(', l)]; assert len(v) == 80
want = {i for i, x in enumerate(v) if (x > 0 if which == 'holes' else i % 5 == 0)}
class Case:
    n = -1
    def __call__(s, skip):
        if skip == 'control': return True
        s.n += 1; return s.n not in want
sys.path.insert(0, str(UP)); t = (UP / 'holes.py').read_text(); run = (H / 'run100.py').read_text()
import surfaces as SF
for a, c in (("N = 168 if fine else 84;", "N = 168;"), ("skip=False):", "skip='control'):"), ("    if skip: return", "    if case(skip): return"),
    ("U = U - G * m * (1 - np.exp(-d / 5)) / d;", f"U = U - G * m * (np.exp(-d / {r}) - np.exp(-d / 5)) / d / (1 - (5 / {r})**2);"),
    ("U = U + np.where(r < R, G * M / R * (np.log(np.maximum(r, 5) / R) - 1), -G * M / np.maximum(r, 1));", f"a_ = np.geomspace(.3, 2e4, 6000); W_ = SF.round_(a_, M * np.minimum(a_ / R, 1), 5., {r})[0]; U = U + np.interp(np.log(np.maximum(r, .3)), np.log(a_), W_);"),
    ("G = 4.49850e-6;", "G = SF.G;")): assert t.count(a) == 1, a; t = t.replace(a, c)
print(f'# block {b}, {which}: {len(want)} cases', flush=True); sys.argv = ['x', b]
exec(compile(t, 'holes', 'exec'), dict(__name__='__main__', __file__=str(UP / 'holes.py'), case=Case(), SF=SF))
